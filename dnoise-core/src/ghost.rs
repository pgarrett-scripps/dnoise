//! **Experimental** ghost filter: a halo learned from the run as a short list of
//! fixed distances.
//!
//! A bright ion leaves weak copies of itself ("ghosts") at a few fixed TOF-index
//! distances, mostly on the high side. The distances belong to the instrument. A
//! ghost sits at its parent's mobility position and is a small fraction of the
//! parent's intensity in each scan.
//!
//! **Learning** ([`GhostLearner`]) uses frame pairs: a frame `A` and a frame `B`
//! about 30 s later in which the parent is gone. For every distance it counts the
//! points around the parent in `A` and at the same place in `B`, by their intensity
//! relative to the parent's in the same scan. A distance is a ghost when `A` holds
//! significantly more points than `B` there and more than its neighbouring
//! distances do. This is decided per band of the parent's m/z ([`MZ_EDGES`]).
//!
//! **Application** ([`GhostProfile::apply`]) takes each parent and each of its
//! ghosts. The points at that distance along the parent's scans form streaks. A
//! streak is removed when its summed intensity is no more than the learned share of
//! the parent's over the same scans, its centre lies within [`CENTRE_TOL`] scans of
//! the parent's, and it does not run on past the parent. Isotope positions of the
//! parent are never touched.

use crate::convert::{ConvertableDomain, Tof2MzConverter};
use crate::frame::FlatFrame;
use crate::halo_learned::ISOTOPE_SPACING;

/// Lower m/z edges of the parent bands.
pub const MZ_EDGES: [f64; 4] = [0.0, 500.0, 650.0, 850.0];
/// Fewer learned parents than this: no usable profile.
pub const MIN_PARENTS: u64 = 500;
/// Lowest intensity of a parent.
pub const PARENT_INTENSITY: u32 = 1000;
/// Largest distance between the centres of a ghost streak and its parent, scans.
pub const CENTRE_TOL: f64 = 3.0;

/// The rules under tuning. Not part of the interface.
#[doc(hidden)]
#[derive(Debug, Clone, Copy)]
pub struct Tuning {
    /// Scans either side of the apex a parent can extend.
    pub reach: i64,
    /// See [`CENTRE_TOL`].
    pub centre: f64,
    /// Keep a streak that runs on past the parent.
    pub past: bool,
    /// Protect isotope positions point by point, not ghost by ghost.
    pub iso_points: bool,
    /// Factor on the learned ratio.
    pub ratio: f64,
    /// Share of the excess below the ratio.
    pub share: f64,
    /// Least excess points per parent.
    pub min_yield: f64,
    /// Least distance between the peaks of two ghosts.
    pub apart: usize,
}

impl Default for Tuning {
    fn default() -> Self {
        Self {
            reach: 60,
            centre: CENTRE_TOL,
            past: true,
            iso_points: true,
            ratio: 1.0,
            share: RATIO_SHARE,
            min_yield: MIN_YIELD,
            apart: 1,
        }
    }
}

const BANDS: usize = MZ_EDGES.len();
const D: i64 = 300; // largest distance
const OWN: i64 = 4; // nearer than this is the parent's own peak
const ND: usize = 2 * D as usize + 1;
const LEARN_SCANS: i64 = 2; // around the apex
const GAP: i64 = 2; // empty scans bridged in a streak
const APEX_SCANS: i64 = 2;
const APEX_TOF: i64 = 3;
const ISO_TOL: i64 = 4;
const ABSENT: f64 = 0.1; // of the parent, in B
const X_BINS: usize = 44; // quarter octaves from 2^-12 to 2^-1
const Z_MIN: f64 = 6.0;
const STAND_OUT: f64 = 2.0; // times the median excess of nearby distances
const MIN_YIELD: f64 = 0.03; // excess points per parent
const RATIO_SHARE: f64 = 0.99; // of the excess lies below the ratio

/// Relative-intensity bin, `None` at half the parent or more.
fn x_bin(x: f64) -> Option<usize> {
    (x < 0.5).then(|| ((x.log2() + 12.0) * 4.0).floor().max(0.0) as usize)
}

fn band(mz: f64) -> usize {
    MZ_EDGES.iter().rposition(|&e| mz >= e).unwrap_or(0)
}

/// Points of one frame by scan, then TOF.
struct ByScan {
    start: Vec<usize>,
    scan: Vec<u32>,
    tof: Vec<u32>,
    int: Vec<u32>,
    idx: Vec<usize>,
}

impl ByScan {
    fn new(f: &FlatFrame, keep: Option<&[bool]>) -> Self {
        let mut idx: Vec<usize> = (0..f.len())
            .filter(|&k| keep.is_none_or(|m| m[k]))
            .collect();
        idx.sort_unstable_by_key(|&k| (f.scan[k], f.tof[k]));
        let scan: Vec<u32> = idx.iter().map(|&k| f.scan[k]).collect();
        let n = scan.last().map_or(0, |&s| s as usize + 1).max(f.num_scans);
        let mut start = vec![0; n + 1];
        for &s in &scan {
            start[s as usize + 1] += 1;
        }
        for k in 1..=n {
            start[k] += start[k - 1];
        }
        Self {
            start,
            tof: idx.iter().map(|&k| f.tof[k]).collect(),
            int: idx.iter().map(|&k| f.intensity[k]).collect(),
            scan,
            idx,
        }
    }

    /// Points of `scan` with a TOF index in `lo..=hi`.
    fn range(&self, scan: i64, lo: i64, hi: i64) -> std::ops::Range<usize> {
        if scan < 0 || scan as usize + 1 >= self.start.len() || hi < 0 {
            return 0..0;
        }
        let (a, b) = (self.start[scan as usize], self.start[scan as usize + 1]);
        let at = |t: i64| a + self.tof[a..b].partition_point(|&x| i64::from(x) < t);
        let from = at(lo);
        from..at(hi + 1).max(from)
    }

    fn max(&self, scan: i64, lo: i64, hi: i64) -> u32 {
        self.range(scan, lo, hi)
            .map(|j| self.int[j])
            .max()
            .unwrap_or(0)
    }

    fn box_max(&self, scan: i64, tof: i64) -> u32 {
        (scan - APEX_SCANS..=scan + APEX_SCANS)
            .map(|s| self.max(s, tof - APEX_TOF, tof + APEX_TOF))
            .max()
            .unwrap_or(0)
    }

    /// Local maxima bright enough to be a parent: (scan, TOF, intensity).
    fn parents(&self) -> impl Iterator<Item = (i64, i64, u32)> + '_ {
        (0..self.tof.len()).filter_map(|j| {
            let (s, t, i) = (i64::from(self.scan[j]), i64::from(self.tof[j]), self.int[j]);
            (i >= PARENT_INTENSITY && self.box_max(s, t) <= i).then_some((s, t, i))
        })
    }
}

/// Mark the distances from TOF index `t` at which an isotope of it can lie.
fn isotopes(t: i64, mz: f64, tof2mz: &Tof2MzConverter, mask: &mut [bool]) {
    mask.fill(false);
    for z in 1..=6 {
        for k in [-2.0, -1.0, 1.0, 2.0, 3.0] {
            let at = mz + k * ISOTOPE_SPACING / f64::from(z);
            if at <= 0.0 {
                continue;
            }
            let d = tof2mz.invert(at).round() as i64 - t;
            for e in (d - ISO_TOL).max(-D)..=(d + ISO_TOL).min(D) {
                mask[(e + D) as usize] = true;
            }
        }
    }
}

/// One learned ghost.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Ghost {
    /// Parent band, an index into [`MZ_EDGES`].
    pub band: usize,
    /// Distance from the parent in TOF indices, first and last.
    pub from: i32,
    /// See `from`.
    pub to: i32,
    /// Largest intensity relative to the parent's in the same scan.
    pub ratio: f64,
    /// Extra points per parent it was learned from.
    pub per_parent: f64,
}

/// Counts points around parents, one frame pair at a time. Pairs can be split over
/// several learners and [merged](Self::merge) in any order.
#[derive(Debug, Clone)]
pub struct GhostLearner {
    tof2mz: Tof2MzConverter,
    present: Vec<u32>,
    absent: Vec<u32>,
    parents: [u64; BANDS],
}

impl GhostLearner {
    /// `tof2mz` is the run's TOF -> m/z map.
    pub fn new(tof2mz: Tof2MzConverter) -> Self {
        Self {
            tof2mz,
            present: vec![0; BANDS * ND * X_BINS],
            absent: vec![0; BANDS * ND * X_BINS],
            parents: [0; BANDS],
        }
    }

    /// Learn from raw MS1 frame `a` and raw MS1 frame `b` about 30 s after it.
    pub fn add_pair(&mut self, a: &FlatFrame, b: &FlatFrame) {
        let (a, b) = (ByScan::new(a, None), ByScan::new(b, None));
        let mut iso = vec![false; ND];
        for (s, t, i) in a.parents() {
            if f64::from(b.box_max(s, t)) >= ABSENT * f64::from(i) {
                continue;
            }
            let mz = self.tof2mz.convert(t as u32);
            let g = band(mz);
            self.parents[g] += 1;
            isotopes(t, mz, &self.tof2mz, &mut iso);
            for v in s - LEARN_SCANS..=s + LEARN_SCANS {
                let parent = f64::from(a.max(v, t - APEX_TOF, t + APEX_TOF));
                if parent == 0.0 {
                    continue;
                }
                for (f, hist) in [(&a, &mut self.present), (&b, &mut self.absent)] {
                    for j in f.range(v, t - D, t + D) {
                        let d = i64::from(f.tof[j]) - t;
                        if d.abs() < OWN || iso[(d + D) as usize] {
                            continue;
                        }
                        if let Some(x) = x_bin(f64::from(f.int[j]) / parent) {
                            hist[(g * ND + (d + D) as usize) * X_BINS + x] += 1;
                        }
                    }
                }
            }
        }
    }

    /// Add what `other` counted.
    pub fn merge(&mut self, other: &Self) {
        for (a, b) in [
            (&mut self.present, &other.present),
            (&mut self.absent, &other.absent),
        ] {
            a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
        }
        for (x, y) in self.parents.iter_mut().zip(other.parents) {
            *x += y;
        }
    }

    /// The ghosts found in everything added so far.
    pub fn finish(self) -> GhostProfile {
        self.finish_with(Tuning::default())
    }

    #[doc(hidden)]
    pub fn finish_with(&self, tuning: Tuning) -> GhostProfile {
        let mut ghosts = Vec::new();
        for g in 0..BANDS {
            self.ghosts_of(g, &tuning, &mut ghosts);
        }
        GhostProfile {
            ghosts,
            parents: self.parents.iter().sum(),
            tof2mz: self.tof2mz,
            tuning,
        }
    }

    fn ghosts_of(&self, g: usize, tuning: &Tuning, out: &mut Vec<Ghost>) {
        if self.parents[g] == 0 {
            return;
        }
        let cell =
            |h: &[u32], d: i64, x: usize| f64::from(h[(g * ND + (d + D) as usize) * X_BINS + x]);
        let total = |h: &[u32], d: i64| (0..X_BINS).map(|x| cell(h, d, x)).sum::<f64>();
        let on: Vec<f64> = (-D..=D).map(|d| total(&self.present, d)).collect();
        let off: Vec<f64> = (-D..=D).map(|d| total(&self.absent, d)).collect();
        // Excess and count over a distance and its two neighbours.
        let three = |f: &dyn Fn(usize) -> f64, k: usize| {
            (k.saturating_sub(1)..=(k + 1).min(ND - 1))
                .map(f)
                .sum::<f64>()
        };
        let excess: Vec<f64> = (0..ND).map(|k| three(&|j| on[j] - off[j], k)).collect();
        let count: Vec<f64> = (0..ND).map(|k| three(&|j| on[j] + off[j], k)).collect();
        let nearby = |k: usize| {
            let mut v: Vec<f64> = (0..ND)
                .filter(|&j| (5..=15).contains(&j.abs_diff(k)) && count[j] > 0.0)
                .map(|j| excess[j])
                .collect();
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2).copied().unwrap_or(0.0).max(0.0)
        };
        let mut order: Vec<usize> = (0..ND)
            .filter(|&k| {
                excess[k] > Z_MIN * count[k].sqrt()
                    && excess[k] >= tuning.min_yield * self.parents[g] as f64
                    && excess[k] >= STAND_OUT * nearby(k)
            })
            .collect();
        // The highest first; of equal sums the one centred on its own points.
        let own = |k: usize| on[k] - off[k];
        order.sort_by(|&a, &b| (excess[b].total_cmp(&excess[a])).then(own(b).total_cmp(&own(a))));
        let mut taken = vec![false; ND];
        let mut peaks: Vec<usize> = Vec::new();
        for k in order {
            if taken[k] || peaks.iter().any(|p| p.abs_diff(k) < tuning.apart) {
                continue;
            }
            peaks.push(k);
            // As wide as the excess stays above a third of its peak.
            let (mut lo, mut hi) = (k, k);
            let part = |j: usize| own(j) >= excess[k] / 9.0;
            while lo > 0 && k - lo < 3 && !taken[lo - 1] && part(lo - 1) {
                lo -= 1;
            }
            while hi + 1 < ND && hi - k < 3 && !taken[hi + 1] && part(hi + 1) {
                hi += 1;
            }
            taken[lo..=hi].fill(true);
            let (from, to) = (lo as i64 - D, hi as i64 - D);
            let extra: Vec<f64> = (0..X_BINS)
                .map(|x| {
                    (from..=to)
                        .map(|d| cell(&self.present, d, x) - cell(&self.absent, d, x))
                        .sum()
                })
                .collect();
            let (mut sum, mut best) = (0.0, 0.0f64);
            for e in &extra {
                sum += e;
                best = best.max(sum);
            }
            let mut sum = 0.0;
            let last = extra.iter().position(|e| {
                sum += e;
                sum >= tuning.share * best
            });
            let Some(last) = last.filter(|_| best > 0.0) else {
                continue;
            };
            out.push(Ghost {
                band: g,
                from: from as i32,
                to: to as i32,
                ratio: 2f64.powf((last + 1) as f64 / 4.0 - 12.0),
                per_parent: best / self.parents[g] as f64,
            });
        }
    }
}

/// The ghosts of a run.
#[derive(Debug, Clone)]
pub struct GhostProfile {
    /// The learned ghosts, by band.
    pub ghosts: Vec<Ghost>,
    parents: u64,
    tof2mz: Tof2MzConverter,
    tuning: Tuning,
}

impl GhostProfile {
    /// Parents it was learned from.
    pub fn parents(&self) -> u64 {
        self.parents
    }

    /// Whether that is enough ([`MIN_PARENTS`]) to use it.
    pub fn is_usable(&self) -> bool {
        self.parents >= MIN_PARENTS
    }

    /// Clear `keep` for the ghosts among the points of `frame` it still holds.
    /// Decisions use the points kept on entry.
    pub fn apply(&self, frame: &FlatFrame, keep: &mut [bool]) {
        let f = ByScan::new(frame, Some(keep));
        let mut iso = vec![false; ND];
        let tuning = &self.tuning;
        let reach = tuning.reach;
        let mut profile = vec![0u32; 2 * reach as usize + 1];
        let mut points: Vec<usize> = Vec::new();
        for (s, t, _) in f.parents() {
            let mz = self.tof2mz.convert(t as u32);
            let g = band(mz);
            if !self.ghosts.iter().any(|x| x.band == g) {
                continue;
            }
            isotopes(t, mz, &self.tof2mz, &mut iso);
            // The parent's intensity per scan, as far as its streak runs.
            profile.fill(0);
            let (mut first, mut last) = (s, s);
            for (end, step) in [(&mut first, -1), (&mut last, 1)] {
                let mut v = s;
                while (v - *end).abs() <= GAP + 1 && (v - s).abs() <= reach {
                    let p = f.max(v, t - APEX_TOF, t + APEX_TOF);
                    if p > 0 {
                        profile[(v - s + reach) as usize] = p;
                        *end = v;
                    }
                    v += step;
                }
            }
            let parent = |v: i64| f64::from(profile[(v - s + reach) as usize]);
            let centre = weighted_centre((first..=last).map(|v| (v, parent(v))));
            for x in self.ghosts.iter().filter(|x| x.band == g) {
                let (from, to) = (i64::from(x.from), i64::from(x.to));
                if !tuning.iso_points && (from..=to).any(|d| iso[(d + D) as usize]) {
                    continue;
                }
                points.clear();
                for v in first - GAP - 1..=last + GAP + 1 {
                    points.extend(
                        f.range(v, t + from, t + to)
                            .filter(|&j| !iso[(i64::from(f.tof[j]) - t + D) as usize]),
                    );
                }
                for streak in points.chunk_by(|&a, &b| f.scan[b] - f.scan[a] <= GAP as u32 + 1) {
                    let scan = |j: usize| i64::from(f.scan[j]);
                    let (a, b) = (scan(streak[0]), scan(streak[streak.len() - 1]));
                    let own: f64 = streak.iter().map(|&j| f64::from(f.int[j])).sum();
                    let allowed: f64 = (a.max(first)..=b.min(last))
                        .map(|v| {
                            // A scan the ghost occupies counts, with the parent's
                            // intensity interpolated by its neighbours if missing.
                            let here = parent(v);
                            let p = if here > 0.0 {
                                here
                            } else {
                                let near = |w: i64| {
                                    if (first..=last).contains(&w) {
                                        parent(w)
                                    } else {
                                        0.0
                                    }
                                };
                                near(v - 1).max(near(v + 1))
                            };
                            let occupied = streak.iter().any(|&j| scan(j) == v);
                            if occupied { p } else { 0.0 }
                        })
                        .sum::<f64>()
                        * x.ratio
                        * tuning.ratio;
                    let middle =
                        weighted_centre(streak.iter().map(|&j| (scan(j), f64::from(f.int[j]))));
                    if (!tuning.past || a >= first - 1 && b <= last + 1)
                        && own <= allowed
                        && (middle - centre).abs() <= tuning.centre
                    {
                        for &j in streak {
                            keep[f.idx[j]] = false;
                        }
                    }
                }
            }
        }
    }
}

fn weighted_centre(points: impl Iterator<Item = (i64, f64)>) -> f64 {
    let (mut sum, mut weight) = (0.0, 0.0);
    for (v, w) in points {
        sum += v as f64 * w;
        weight += w;
    }
    sum / weight
}

#[cfg(test)]
mod tests {
    use super::*;

    type Point = (u32, u32, u32);

    fn conv() -> Tof2MzConverter {
        Tof2MzConverter::from_boundaries(100.0, 1700.0, 400_000)
    }

    fn frame(points: &[(u32, u32, u32)]) -> FlatFrame {
        FlatFrame {
            frame_id: 1,
            num_scans: 200,
            scan: points.iter().map(|p| p.0).collect(),
            tof: points.iter().map(|p| p.1).collect(),
            intensity: points.iter().map(|p| p.2).collect(),
        }
    }

    /// Scans `s0..s0 + shape.len()` at `tof`, `scale` times the shape.
    fn streak(p: &mut Vec<Point>, s0: u32, tof: u32, scale: f64) {
        for (k, h) in [1.0, 3.0, 8.0, 10.0, 8.0, 3.0, 1.0].iter().enumerate() {
            p.push((s0 + k as u32, tof, (h * scale) as u32));
        }
    }

    /// 600 parents, each with a 1% ghost at +83, over a scatter that stays.
    fn learned() -> GhostProfile {
        let mut l = GhostLearner::new(conv());
        for n in 0..10u32 {
            let (mut a, mut b) = (Vec::new(), Vec::new());
            for k in 0..60 {
                let t = 150_000 + 1000 * k + 7 * n;
                streak(&mut a, 50, t, 5000.0);
                streak(&mut a, 50, t + 83, 50.0);
                for p in [&mut a, &mut b] {
                    p.push((52, t + 110 + (k * 13) % 90, 80));
                }
            }
            let mut part = GhostLearner::new(conv());
            part.add_pair(&frame(&a), &frame(&b));
            l.merge(&part);
        }
        l.finish()
    }

    #[test]
    fn learns_one_distance_and_its_ratio() {
        let p = learned();
        assert_eq!(p.parents(), 600);
        assert!(p.is_usable());
        assert!(!p.ghosts.is_empty());
        for g in &p.ghosts {
            assert_eq!((g.from, g.to), (83, 83), "{g:?}");
            assert!((0.01..0.012).contains(&g.ratio), "{g:?}");
        }
    }

    #[test]
    fn removes_a_ghost_and_keeps_what_does_not_follow_the_parent() {
        let p = learned();
        let t = 160_000;
        let kept = |extra: &dyn Fn(&mut Vec<Point>)| {
            let mut pts = Vec::new();
            streak(&mut pts, 50, t, 5000.0);
            extra(&mut pts);
            let mut keep = vec![true; pts.len()];
            p.apply(&frame(&pts), &mut keep);
            assert!(keep[..7].iter().all(|&k| k), "the parent stays");
            keep[7..].iter().filter(|&&k| k).count()
        };
        assert_eq!(kept(&|p| streak(p, 50, t + 83, 50.0)), 0, "ghost");
        assert_eq!(kept(&|p| streak(p, 50, t + 83, 500.0)), 7, "too bright");
        assert_eq!(
            kept(&|p| streak(p, 50, t + 70, 50.0)),
            7,
            "another distance"
        );
        assert_eq!(kept(&|p| streak(p, 54, t + 83, 5.0)), 7, "another mobility");
        let long = |p: &mut Vec<Point>| p.extend((45..62).map(|s| (s, t + 83, 20)));
        assert_eq!(kept(&long), 17, "runs on past the parent");
    }

    #[test]
    fn isotope_positions_are_protected() {
        let mut p = learned();
        let t = 160_000i64;
        let mz = conv().convert(t as u32);
        let d = (conv().invert(mz + ISOTOPE_SPACING / 2.0).round() as i64 - t) as i32;
        for g in &mut p.ghosts {
            (g.from, g.to) = (d, d);
        }
        let mut pts = Vec::new();
        streak(&mut pts, 50, t as u32, 5000.0);
        streak(&mut pts, 50, (t + i64::from(d)) as u32, 50.0);
        let mut keep = vec![true; pts.len()];
        p.apply(&frame(&pts), &mut keep);
        assert!(keep.iter().all(|&k| k));
    }
}
