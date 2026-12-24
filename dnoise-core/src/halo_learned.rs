//! **Experimental** learned halo filter, off by default
//! ([`crate::Stages::halo_learned`]). It takes the place of the box halo on MS1.
//!
//! The box halo ([`crate::halo`]) drops a point below a fixed `peak_fraction` of
//! the brightest off-column point within a fixed `+-scan x +-TOF` box. That box
//! covers a different m/z span on each instrument. This filter learns, per run,
//! how bright the halo is at each offset from a parent ion and removes a point
//! only when it is no brighter than that.
//!
//! **Profile.** For a parent (a local maximum of `+-2 scans x +-3 TOF` with an
//! intensity of at least 1000) and an offset `(dscan, dtof)` from it, the profile
//! holds a ratio `r`. A point at that offset is halo when its intensity is at most
//! `r x parent`. `r` depends on `|dscan|`, a `dtof` bin and the parent's intensity
//! bin, and is 0 (keep everything) where the run shows no halo.
//!
//! **Learning** ([`HaloLearner`]) uses frame pairs ([`select_pairs`]): a frame `A`
//! and a frame `B` about 30 s later in which the parent ion is absent. Around each
//! absent parent, the relative intensity `x = I / I_parent` of every weak
//! neighbour in `A` (ion present) and in the same box of `B` (ion absent,
//! background matched) is histogrammed per cell in log2 bins. Below the halo
//! ceiling `A` holds more points than `B`, above it the two agree. `r` is the upper
//! edge of the bin where the cumulative excess of `A` over `B` peaks, kept when
//! that excess is significant. Isotope positions of the parent are left out. The
//! ratios are then smoothed over neighbouring offsets.
//!
//! **Application** runs where the box halo runs. A point at an isotope position of
//! a parent is never removed by that parent. A run that gives fewer than
//! [`MIN_PARENTS`] parents has no usable profile, and the box halo runs instead.

use crate::convert::{ConvertableDomain, Tof2MzConverter};
use crate::frame::FlatFrame;
use crate::windows::FrameMeta;

/// Mass difference between the 13C and 12C isotopologues (Da).
pub const ISOTOPE_SPACING: f64 = 1.003_36;
/// Fewer learned parents than this: the box halo runs instead.
pub const MIN_PARENTS: u64 = 2000;
/// Frame pairs to learn from.
const PAIRS: usize = 40;
/// Every n-th MS1 frame is left out of learning, as when the filter was
/// evaluated, so that a run's profile is the one that was tested.
const SKIP_EVERY: usize = 5;

/// Cell layout and parent definition, shared by learning and application.
#[derive(Debug, Clone)]
struct Geometry {
    /// Largest `|dscan|` from a parent.
    ds_max: u32,
    /// Largest `|dtof|` from a parent.
    dt_max: u32,
    /// Width of a `dtof` bin.
    dt_bin: u32,
    /// Offsets with `|dtof|` below this are the parent's own peak, never halo.
    halo_lo: u32,
    /// Apex test half-widths: a parent is the maximum of `±apex_sw` scans by
    /// `±apex_tw` TOF indices.
    apex_sw: u32,
    /// See `apex_sw`.
    apex_tw: u32,
    /// Lower edges of the parent intensity bins; the first is the minimum parent.
    parent_edges: Vec<u32>,
    /// Relative-intensity histogram: bins per octave.
    x_bins_per_octave: u32,
    /// Lowest relative intensity binned, as log2.
    x_min_log2: i32,
    /// Relative intensities at or above `2^x_max_log2` are never halo.
    x_max_log2: i32,
}

impl Default for Geometry {
    fn default() -> Self {
        Self {
            ds_max: 4,
            dt_max: 300,
            dt_bin: 4,
            halo_lo: 4,
            apex_sw: 2,
            apex_tw: 3,
            parent_edges: vec![1000, 3000, 10_000],
            x_bins_per_octave: 4,
            x_min_log2: -12,
            x_max_log2: -1,
        }
    }
}

impl Geometry {
    fn n_ds(&self) -> usize {
        self.ds_max as usize + 1
    }
    fn n_dt(&self) -> usize {
        (2 * self.dt_max / self.dt_bin) as usize + 1
    }
    fn n_x(&self) -> usize {
        ((self.x_max_log2 - self.x_min_log2) as u32 * self.x_bins_per_octave) as usize
    }
    fn n_cells(&self) -> usize {
        self.parent_edges.len() * self.n_ds() * self.n_dt()
    }
    fn kbin(&self, intensity: u32) -> Option<usize> {
        self.parent_edges.iter().rposition(|&e| intensity >= e)
    }
    fn cell(&self, k: usize, ds: u32, dtof: i64) -> usize {
        let dt = ((dtof + i64::from(self.dt_max)) / i64::from(self.dt_bin)) as usize;
        (k * self.n_ds() + ds as usize) * self.n_dt() + dt
    }
    fn xbin(&self, x: f64) -> Option<usize> {
        if x >= 2f64.powi(self.x_max_log2) {
            return None;
        }
        let b =
            ((x.log2() - f64::from(self.x_min_log2)) * f64::from(self.x_bins_per_octave)).floor();
        Some(b.max(0.0) as usize)
    }
    fn x_upper(&self, b: usize) -> f64 {
        2f64.powf(f64::from(self.x_min_log2) + (b + 1) as f64 / f64::from(self.x_bins_per_octave))
    }
}

/// Learning knobs.
#[derive(Debug, Clone)]
struct LearnParams {
    /// Cell layout.
    geometry: Geometry,
    /// The parent is absent from `B` when `B`'s maximum in the apex box is
    /// below this fraction of the parent.
    absent_fraction: f64,
    /// Significance of a cell's cumulative excess.
    z_min: f64,
    /// Isotope positions masked while learning, `± iso_tol` TOF indices.
    iso_tol: u32,
}

impl Default for LearnParams {
    fn default() -> Self {
        Self {
            geometry: Geometry::default(),
            absent_fraction: 0.1,
            z_min: 3.0,
            iso_tol: 6,
        }
    }
}

/// `(A, B)` frames to learn from, as indices into the run's frame metadata: `A`
/// spread evenly over the middle half of the MS1 frames, `B` the first MS1 frame
/// at least 30 s after it.
pub fn select_pairs(meta: &[FrameMeta]) -> Vec<(usize, usize)> {
    let ms1: Vec<usize> = (0..meta.len()).filter(|&i| meta[i].is_ms1()).collect();
    let usable = |k: usize| k % SKIP_EVERY != 0;
    let (lo, hi) = (ms1.len() / 4, 3 * ms1.len() / 4);
    let cand: Vec<usize> = (lo..hi).filter(|&k| usable(k)).collect();
    let n = PAIRS.min(cand.len());
    let mut out = Vec::new();
    for j in 0..n {
        let a = cand[j * cand.len() / n];
        let t = meta[ms1[a]].rt + 30.0;
        if let Some(b) = (a + 1..ms1.len()).find(|&b| usable(b) && meta[ms1[b]].rt >= t) {
            out.push((ms1[a], ms1[b]));
        }
    }
    out
}

/// A learned halo profile: one ratio per `(parent bin, |dscan|, dtof bin)`.
#[derive(Debug, Clone)]
pub struct HaloProfile {
    geometry: Geometry,
    /// `r` per cell; `0` keeps every point there.
    ratio: Vec<f32>,
    parents: u64,
    tof2mz: Tof2MzConverter,
    /// Half-width of the isotope positions a parent never removes.
    iso_tol: u32,
}

impl HaloProfile {
    /// Absent parents the profile was learned from.
    pub fn parents(&self) -> u64 {
        self.parents
    }

    /// Whether that is enough ([`MIN_PARENTS`]) to use it.
    pub fn is_usable(&self) -> bool {
        self.parents >= MIN_PARENTS
    }
}

/// Points of one frame sorted by `(scan, tof)`, with per-scan blocks.
struct Sorted {
    scan: Vec<u32>,
    tof: Vec<u32>,
    int: Vec<u32>,
    idx: Vec<usize>,
    block: Vec<(usize, usize)>,
}

impl Sorted {
    fn new(frame: &FlatFrame, keep: Option<&[bool]>) -> Self {
        let mut idx: Vec<usize> = (0..frame.len())
            .filter(|&k| keep.is_none_or(|m| m[k]))
            .collect();
        idx.sort_unstable_by_key(|&k| (frame.scan[k], frame.tof[k]));
        let scan: Vec<u32> = idx.iter().map(|&k| frame.scan[k]).collect();
        let tof = idx.iter().map(|&k| frame.tof[k]).collect();
        let int = idx.iter().map(|&k| frame.intensity[k]).collect();
        let max_scan = scan
            .last()
            .map_or(0, |&s| s as usize + 1)
            .max(frame.num_scans);
        let mut block = vec![(0, 0); max_scan];
        let mut j = 0;
        while j < scan.len() {
            let s = scan[j] as usize;
            let start = j;
            while j < scan.len() && scan[j] as usize == s {
                j += 1;
            }
            block[s] = (start, j);
        }
        Self {
            scan,
            tof,
            int,
            idx,
            block,
        }
    }

    fn len(&self) -> usize {
        self.scan.len()
    }

    /// Call `f(j, |dscan|, dtof)` for every point within `±ds` scans and
    /// `±dt` TOF of `(s, t)`.
    fn near(&self, s: u32, t: u32, ds: u32, dt: u32, mut f: impl FnMut(usize, u32, i64)) {
        let lo_s = s.saturating_sub(ds) as usize;
        let hi_s = ((s + ds) as usize).min(self.block.len().saturating_sub(1));
        if self.block.is_empty() {
            return;
        }
        let (lo_t, hi_t) = (t.saturating_sub(dt), t.saturating_add(dt));
        for v in lo_s..=hi_s {
            let (a, b) = self.block[v];
            let start = a + self.tof[a..b].partition_point(|&x| x < lo_t);
            for j in start..b {
                if self.tof[j] > hi_t {
                    break;
                }
                f(
                    j,
                    (v as i64 - s as i64).unsigned_abs() as u32,
                    self.tof[j] as i64 - t as i64,
                );
            }
        }
    }

    fn box_max(&self, s: u32, t: u32, sw: u32, tw: u32) -> u32 {
        let mut m = 0;
        self.near(s, t, sw, tw, |j, _, _| m = m.max(self.int[j]));
        m
    }

    fn is_apex(&self, j: usize, g: &Geometry) -> bool {
        self.int[j] >= self.box_max(self.scan[j], self.tof[j], g.apex_sw, g.apex_tw)
    }
}

/// Mark `dtof + dt_max` positions within `± tol` of a parent's isotopes.
fn isotope_mask(t: u32, tof2mz: &Tof2MzConverter, tol: u32, g: &Geometry, mask: &mut [bool]) {
    mask.fill(false);
    let mz = tof2mz.convert(t);
    for z in 1..=6u32 {
        for k in 1..=3u32 {
            let o =
                tof2mz.invert(mz + f64::from(k) * ISOTOPE_SPACING / f64::from(z)) - f64::from(t);
            let o = o.round() as i64;
            for d in (o - i64::from(tol))..=(o + i64::from(tol)) {
                if d.unsigned_abs() <= u64::from(g.dt_max) {
                    mask[(d + i64::from(g.dt_max)) as usize] = true;
                }
            }
        }
    }
}

/// Collects the histograms a profile is made of, one frame pair at a time. Pairs
/// can be split over several learners and [`merged`](Self::merge) in any order.
#[derive(Debug, Clone)]
pub struct HaloLearner {
    params: LearnParams,
    tof2mz: Tof2MzConverter,
    on: Vec<u64>,
    off: Vec<u64>,
    parents: u64,
}

impl HaloLearner {
    /// `tof2mz` is the run's TOF -> m/z map.
    pub fn new(tof2mz: Tof2MzConverter) -> Self {
        Self::with(tof2mz, LearnParams::default())
    }

    fn with(tof2mz: Tof2MzConverter, params: LearnParams) -> Self {
        let n = params.geometry.n_cells() * params.geometry.n_x();
        Self {
            params,
            tof2mz,
            on: vec![0; n],
            off: vec![0; n],
            parents: 0,
        }
    }

    /// Learn from raw MS1 frame `a` and raw MS1 frame `b` about 30 s after it.
    pub fn add_pair(&mut self, a: &FlatFrame, b: &FlatFrame) {
        let p = &self.params;
        let g = &p.geometry;
        let nx = g.n_x();
        let mut iso = vec![false; 2 * g.dt_max as usize + 1];
        let (sa, sb) = (Sorted::new(a, None), Sorted::new(b, None));
        for c in 0..sa.len() {
            let (s, t, i) = (sa.scan[c], sa.tof[c], sa.int[c]);
            let Some(k) = g.kbin(i) else { continue };
            if !sa.is_apex(c, g) {
                continue;
            }
            // Still there 30 s later: no background to compare with.
            if f64::from(sb.box_max(s, t, g.apex_sw, g.apex_tw)) >= p.absent_fraction * f64::from(i)
            {
                continue;
            }
            self.parents += 1;
            isotope_mask(t, &self.tof2mz, p.iso_tol, g, &mut iso);
            for (sorted, hist) in [(&sa, &mut self.on), (&sb, &mut self.off)] {
                sorted.near(s, t, g.ds_max, g.dt_max, |j, ds, dt| {
                    if dt.unsigned_abs() < u64::from(g.halo_lo)
                        || iso[(dt + i64::from(g.dt_max)) as usize]
                    {
                        return;
                    }
                    if let Some(xb) = g.xbin(f64::from(sorted.int[j]) / f64::from(i)) {
                        hist[g.cell(k, ds, dt) * nx + xb] += 1;
                    }
                });
            }
        }
    }

    /// Add what `other` learned.
    pub fn merge(&mut self, other: &Self) {
        for (a, b) in [(&mut self.on, &other.on), (&mut self.off, &other.off)] {
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
        self.parents += other.parents;
    }

    /// The profile of everything added so far.
    pub fn finish(self) -> HaloProfile {
        let g = &self.params.geometry;
        let (nc, nx) = (g.n_cells(), g.n_x());
        let mut raw = vec![0f64; nc];
        let mut weight = vec![0f64; nc];
        for cell in 0..nc {
            let (mut c, mut v, mut best, mut best_v, mut at) = (0i64, 0u64, 0i64, 0u64, None);
            for xb in 0..nx {
                let (o, f) = (self.on[cell * nx + xb], self.off[cell * nx + xb]);
                c += o as i64 - f as i64;
                v += o + f;
                if c > best {
                    (best, best_v, at) = (c, v, Some(xb));
                }
            }
            if let Some(xb) = at {
                if (best as f64) > self.params.z_min * (best_v as f64).sqrt() {
                    raw[cell] = g.x_upper(xb).log2();
                    weight[cell] = best as f64;
                }
            }
        }
        HaloProfile {
            ratio: smooth(g, &raw, &weight),
            parents: self.parents,
            tof2mz: self.tof2mz,
            iso_tol: self.params.iso_tol,
            geometry: self.params.geometry,
        }
    }
}

/// Excess-weighted mean of `log2 r` over the `3 × 3` (|dscan|, dtof bin)
/// neighbourhood; a cell needs two significant cells in its neighbourhood.
fn smooth(g: &Geometry, raw: &[f64], weight: &[f64]) -> Vec<f32> {
    let (nds, ndt) = (g.n_ds() as i64, g.n_dt() as i64);
    let mut out = vec![0f32; raw.len()];
    for k in 0..g.parent_edges.len() as i64 {
        for ds in 0..nds {
            for dt in 0..ndt {
                let (mut sw, mut swr, mut n) = (0.0, 0.0, 0);
                for a in -1..=1 {
                    for b in -1..=1 {
                        let (u, v) = (ds + a, dt + b);
                        if u < 0 || u >= nds || v < 0 || v >= ndt {
                            continue;
                        }
                        let c = ((k * nds + u) * ndt + v) as usize;
                        if weight[c] > 0.0 {
                            sw += weight[c];
                            swr += weight[c] * raw[c];
                            n += 1;
                        }
                    }
                }
                if n >= 2 {
                    out[((k * nds + ds) * ndt + dt) as usize] = 2f64.powf(swr / sw) as f32;
                }
            }
        }
    }
    out
}

/// Remove learned halo from the points of `frame` that `keep` still holds,
/// clearing their `keep` slots. Decisions use the points kept on entry.
pub(crate) fn apply(frame: &FlatFrame, profile: &HaloProfile, keep: &mut [bool]) {
    let g = &profile.geometry;
    let sorted = Sorted::new(frame, Some(keep));
    let mut remove = vec![false; sorted.len()];
    let mut mask = vec![false; 2 * g.dt_max as usize + 1];
    for c in 0..sorted.len() {
        let (s, t, i) = (sorted.scan[c], sorted.tof[c], sorted.int[c]);
        let Some(k) = g.kbin(i) else { continue };
        if !sorted.is_apex(c, g) {
            continue;
        }
        isotope_mask(t, &profile.tof2mz, profile.iso_tol, g, &mut mask);
        sorted.near(s, t, g.ds_max, g.dt_max, |j, ds, dt| {
            if dt.unsigned_abs() < u64::from(g.halo_lo) || mask[(dt + i64::from(g.dt_max)) as usize]
            {
                return;
            }
            let r = profile.ratio[g.cell(k, ds, dt)];
            if r > 0.0 && f64::from(sorted.int[j]) <= f64::from(r) * f64::from(i) {
                remove[j] = true;
            }
        });
    }
    for (j, &r) in remove.iter().enumerate() {
        if r {
            keep[sorted.idx[j]] = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame(points: &[(u32, u32, u32)]) -> FlatFrame {
        FlatFrame {
            frame_id: 1,
            num_scans: 100,
            scan: points.iter().map(|p| p.0).collect(),
            tof: points.iter().map(|p| p.1).collect(),
            intensity: points.iter().map(|p| p.2).collect(),
        }
    }

    /// A parent with a weak halo point 20 TOF to the right in `A`, absent in
    /// `B`, learns a nonzero ratio there; the same point is then removed while
    /// a bright point at the same offset is kept.
    #[test]
    fn learns_and_removes_a_halo_offset() {
        let conv = Tof2MzConverter::from_boundaries(100.0, 1700.0, 400_000);
        let g = Geometry {
            parent_edges: vec![1000],
            ..Geometry::default()
        };
        let p = LearnParams {
            geometry: g,
            z_min: 1.0,
            iso_tol: 0,
            ..LearnParams::default()
        };
        // Many parents, each with halo at +20 TOF and +-1 scan, in A only.
        let mut a = Vec::new();
        for n in 0..60u32 {
            let t = 10_000 + n * 1000;
            a.push((50, t, 100_000));
            for ds in [49, 50, 51] {
                a.push((ds, t + 20, 200));
            }
        }
        let mut learner = HaloLearner::with(conv, p.clone());
        let mut other = learner.clone();
        // Split over two learners, as the run does over threads.
        let (first, second) = a.split_at(a.len() / 2);
        learner.add_pair(&frame(first), &frame(&[]));
        other.add_pair(&frame(second), &frame(&[]));
        learner.merge(&other);
        let prof = learner.finish();
        assert_eq!(prof.parents(), 60);
        assert!(!prof.is_usable());
        let g = &prof.geometry;
        assert!(prof.ratio[g.cell(0, 0, 20)] > 0.0);
        let f = frame(&[(50, 5000, 100_000), (50, 5020, 200), (50, 5020 + 1, 50_000)]);
        let mut keep = vec![true; 3];
        apply(&f, &prof, &mut keep);
        assert_eq!(keep, vec![true, false, true]);
    }

    #[test]
    fn pairs_are_thirty_seconds_apart_in_the_middle_of_the_run() {
        let meta: Vec<FrameMeta> = (0..400)
            .map(|i| FrameMeta {
                id: i + 1,
                num_scans: 100,
                num_peaks: 1,
                ms_ms_type: if i % 2 == 0 { 0 } else { 9 },
                rt: i as f64 * 0.5,
            })
            .collect();
        let pairs = select_pairs(&meta);
        assert_eq!(pairs.len(), PAIRS);
        for (a, b) in pairs {
            assert!(meta[a].is_ms1() && meta[b].is_ms1());
            assert!((30.0..33.0).contains(&(meta[b].rt - meta[a].rt)));
            assert!((100..300).contains(&a));
        }
        assert!(select_pairs(&meta[..20]).is_empty());
        assert!(select_pairs(&[]).is_empty());
    }
}
