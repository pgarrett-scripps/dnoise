//! Label-free choice of the streak-filter length and gap (opt-in auto mode).
//!
//! For each setting on a small grid of `min_feature_length` x `max_internal_gap`,
//! the estimator asks how much of the MS1 signal the setting keeps that is
//! *repeated in time*. A point counts as supported when a point that survives a
//! loose support filter (length 3, gap 4) sits within 3 scans and 2 TOF indices
//! of it in the previous or next MS1 frame. The same test against MS1 frames
//! about 40 s away (where the same peptide is mostly gone) measures how often
//! support happens by chance. Support minus chance support, weighted by
//! intensity, is the estimate of real signal; each setting's estimate is the
//! share of the whole frame's estimate that it keeps, in percent.
//!
//! The rule picks the setting that keeps the fewest points while keeping at
//! least `limit` percent of the estimated real signal. No identification or
//! search result is used. Sampled frames are spaced evenly over the run.
//!
//! This module is pure (no I/O). The `dnoise` crate reads frames and calls it.

use crate::filter::filter_once;
use crate::frame::FlatFrame;
use crate::params::FilterParams;

/// `min_feature_length` values on the grid.
pub const AUTO_LENGTHS: [usize; 8] = [2, 3, 4, 5, 6, 8, 10, 12];
/// `max_internal_gap` values on the grid.
pub const AUTO_GAPS: [usize; 2] = [2, 4];
/// Length of the loose support filter applied to neighbour frames.
pub const SUPPORT_LENGTH: usize = 3;
/// Gap of the loose support filter applied to neighbour frames.
pub const SUPPORT_GAP: usize = 4;
/// Scan radius of the support match.
pub const SUPPORT_SCAN_RADIUS: u32 = 3;
/// TOF-index radius of the support match.
pub const SUPPORT_TOF_RADIUS: u32 = 2;
/// Distance in seconds of the chance-support control frames.
pub const FAR_SECONDS: f64 = 40.0;
/// Minimum distance in MS1 frames of the control frames.
pub const MIN_FAR_FRAMES: usize = 3;
/// Number of MS1 frames sampled per run.
pub const SAMPLE_FRAMES: usize = 40;
/// Fewer usable MS1 frames than this: fall back to the default setting.
pub const MIN_SAMPLE_FRAMES: usize = 10;
/// Default `limit`: percent of estimated real signal a setting must keep.
pub const DEFAULT_LIMIT: f64 = 90.0;

/// The grid in a fixed order: gap-major, then length (`(length, gap)` pairs).
pub fn grid() -> Vec<(usize, usize)> {
    AUTO_GAPS
        .iter()
        .flat_map(|&g| AUTO_LENGTHS.iter().map(move |&l| (l, g)))
        .collect()
}

/// MS1 frames to sample, as positions in the run's MS1 frame list.
#[derive(Debug, Clone, PartialEq)]
pub struct Sampling {
    /// Positions (into the MS1 list) of the sampled frames, ascending.
    pub positions: Vec<usize>,
    /// Offset in MS1 frames of the chance-support control frames.
    pub far: usize,
}

/// Choose up to [`SAMPLE_FRAMES`] MS1 frames spaced evenly over the run.
///
/// `times` are the MS1 frame retention times in seconds, in acquisition order.
/// A sampled frame `k` needs `k - far` and `k + far + 1` inside the run. Returns
/// `None` when fewer than [`MIN_SAMPLE_FRAMES`] frames qualify (short run).
pub fn sample_ms1(times: &[f64]) -> Option<Sampling> {
    let n = times.len();
    if n < 3 {
        return None;
    }
    let mut d: Vec<f64> = times.windows(2).map(|w| w[1] - w[0]).collect();
    d.sort_by(|a, b| a.total_cmp(b));
    let m = d.len();
    let cycle = if m % 2 == 1 {
        d[m / 2]
    } else {
        0.5 * (d[m / 2 - 1] + d[m / 2])
    };
    if !(cycle.is_finite() && cycle > 0.0) {
        return None;
    }
    let far = MIN_FAR_FRAMES.max((FAR_SECONDS / cycle).round() as usize);
    // Same bounds as the pilot: far < k < n - far - 1.
    if n < 2 * far + 2 {
        return None;
    }
    let candidates: Vec<usize> = (far + 1..n - far - 1).collect();
    if candidates.len() < MIN_SAMPLE_FRAMES {
        return None;
    }
    let c = candidates.len();
    let positions = if c <= SAMPLE_FRAMES {
        candidates
    } else {
        (0..SAMPLE_FRAMES)
            .map(|i| candidates[((2 * i + 1) * c) / (2 * SAMPLE_FRAMES)])
            .collect()
    };
    Some(Sampling { positions, far })
}

/// Support filter parameters: the run's own filter with length 3 and gap 4.
pub fn support_params(base: &FilterParams) -> FilterParams {
    FilterParams {
        min_feature_length: SUPPORT_LENGTH,
        max_internal_gap: SUPPORT_GAP,
        ..*base
    }
}

/// The frame's points ordered by (TOF, scan). Keep decisions do not depend on
/// point order; the filter sorts by TOF on every call, and a sorted input makes
/// those sorts linear.
fn sorted_by_tof(f: &FlatFrame) -> FlatFrame {
    let mut o: Vec<usize> = (0..f.len()).collect();
    o.sort_unstable_by_key(|&i| (f.tof[i], f.scan[i]));
    subset(f, &o)
}

fn key(scan: u32, tof: u32) -> u64 {
    ((scan as u64) << 32) | tof as u64
}

/// Sorted, de-duplicated `(scan, tof)` keys of the points in `frames` that
/// survive the support filter.
pub fn support_keys(frames: &[&FlatFrame], base: &FilterParams) -> Vec<u64> {
    let p = support_params(base);
    let mut keys = Vec::new();
    for f in frames {
        let f = &sorted_by_tof(f);
        let keep = crate::filter::filter_iterated(f, &p);
        keys.extend(
            (0..f.len())
                .filter(|&i| keep[i])
                .map(|i| key(f.scan[i], f.tof[i])),
        );
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// Per point: is any key within [`SUPPORT_SCAN_RADIUS`] scans and
/// [`SUPPORT_TOF_RADIUS`] TOF indices?
pub fn near(frame: &FlatFrame, keys: &[u64]) -> Vec<bool> {
    let ds = SUPPORT_SCAN_RADIUS;
    let dt = SUPPORT_TOF_RADIUS;
    (0..frame.len())
        .map(|i| {
            let (s, t) = (frame.scan[i], frame.tof[i]);
            (s.saturating_sub(ds)..=s.saturating_add(ds)).any(|sa| {
                let lo = key(sa, t.saturating_sub(dt));
                let hi = key(sa, t.saturating_add(dt));
                let j = keys.partition_point(|&k| k < lo);
                j < keys.len() && keys[j] <= hi
            })
        })
        .collect()
}

/// Per point: occupied-scan count and summed window intensity of the
/// gap-closed run covering it in one pass of the filter, before any length or
/// intensity acceptance (0, 0 when the point is in no run). One pass of
/// [`filter_once`] keeps exactly the points with `count >= min_feature_length`
/// and `total >= min_feature_intensity`; `min_feature_length` is not read.
pub fn span_stats(frame: &FlatFrame, p: &FilterParams) -> (Vec<u32>, Vec<u64>) {
    let n = frame.len();
    let mut count = vec![0u32; n];
    let mut total = vec![0u64; n];
    if n == 0 {
        return (count, total);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by_key(|&i| frame.tof[i]);
    let sorted_tof: Vec<u32> = order.iter().map(|&i| frame.tof[i]).collect();
    let w = p.mz_half_width;
    let mut profile = vec![0u64; frame.num_scans];
    let mut touched: Vec<usize> = Vec::new();
    let mut occupied: Vec<usize> = Vec::new();
    let mut spans: Vec<(usize, usize, u32, u64)> = Vec::new();
    let mut k = 0;
    while k < n {
        let c = sorted_tof[k];
        let block_lo = k;
        let mut block_hi = k + 1;
        while block_hi < n && sorted_tof[block_hi] == c {
            block_hi += 1;
        }
        let w_lo = sorted_tof.partition_point(|&t| t < c.saturating_sub(w));
        let w_hi = sorted_tof.partition_point(|&t| t <= c.saturating_add(w));
        for &idx in &order[w_lo..w_hi] {
            let s = frame.scan[idx] as usize;
            if profile[s] == 0 {
                touched.push(s);
            }
            profile[s] += frame.intensity[idx] as u64;
        }
        occupied.clear();
        occupied.extend(
            touched
                .iter()
                .copied()
                .filter(|&s| profile[s] > 0 && profile[s] >= p.min_window_intensity),
        );
        occupied.sort_unstable();
        spans.clear();
        if !occupied.is_empty() {
            let close = |a: usize, b: usize, spans: &mut Vec<(usize, usize, u32, u64)>| {
                let occ = profile[a..=b]
                    .iter()
                    .filter(|&&v| v > 0 && v >= p.min_window_intensity)
                    .count() as u32;
                let tot: u64 = profile[a..=b].iter().sum();
                spans.push((a, b, occ, tot));
            };
            let mut start = occupied[0];
            let mut prev = occupied[0];
            for &s in &occupied[1..] {
                if s - prev > p.max_internal_gap + 1 {
                    close(start, prev, &mut spans);
                    start = s;
                }
                prev = s;
            }
            close(start, prev, &mut spans);
        }
        for &idx in &order[block_lo..block_hi] {
            let s = frame.scan[idx] as usize;
            let i = spans.partition_point(|&(_, e, _, _)| e < s);
            if i < spans.len() && s >= spans[i].0 {
                count[idx] = spans[i].2;
                total[idx] = spans[i].3;
            }
        }
        for &s in &touched {
            profile[s] = 0;
        }
        touched.clear();
        k = block_hi;
    }
    (count, total)
}

fn subset(frame: &FlatFrame, idx: &[usize]) -> FlatFrame {
    FlatFrame {
        frame_id: frame.frame_id,
        num_scans: frame.num_scans,
        scan: idx.iter().map(|&i| frame.scan[i]).collect(),
        tof: idx.iter().map(|&i| frame.tof[i]).collect(),
        intensity: idx.iter().map(|&i| frame.intensity[i]).collect(),
    }
}

/// Keep masks for every `(length, gap)` in [`grid`], each equal to
/// [`crate::filter::filter_iterated`] with `base`'s other parameters. The first
/// pass is shared by all lengths of one gap.
pub fn grid_keep_masks(frame: &FlatFrame, base: &FilterParams) -> Vec<Vec<bool>> {
    let n = frame.len();
    let mut out = Vec::with_capacity(AUTO_GAPS.len() * AUTO_LENGTHS.len());
    for &g in &AUTO_GAPS {
        let pg = FilterParams {
            max_internal_gap: g,
            ..*base
        };
        let (count, total) = if base.num_iterations > 0 {
            span_stats(frame, &pg)
        } else {
            (Vec::new(), Vec::new())
        };
        for &l in &AUTO_LENGTHS {
            if n == 0 || base.num_iterations == 0 {
                out.push(vec![true; n]);
                continue;
            }
            let p = FilterParams {
                min_feature_length: l,
                ..pg
            };
            let mut keep: Vec<bool> = (0..n)
                .map(|i| {
                    count[i] > 0 && count[i] as usize >= l && total[i] >= p.min_feature_intensity
                })
                .collect();
            for _ in 1..p.num_iterations {
                let active: Vec<usize> = (0..n).filter(|&i| keep[i]).collect();
                if active.is_empty() {
                    break;
                }
                let mask = filter_once(&subset(frame, &active), &p);
                let mut next = vec![false; n];
                for (j, &orig) in active.iter().enumerate() {
                    next[orig] = mask[j];
                }
                let any = next.iter().any(|&b| b);
                keep = next;
                if !any {
                    break;
                }
            }
            out.push(keep);
        }
    }
    out
}

/// Running sums over the sampled frames of one run.
#[derive(Debug, Clone, PartialEq)]
pub struct Tally {
    /// Points seen in the sampled frames.
    pub points: u64,
    /// Points kept per grid setting.
    pub kept: Vec<u64>,
    /// Intensity-weighted support minus chance support kept per grid setting.
    pub score: Vec<f64>,
    /// The same over every point of the sampled frames.
    pub score_all: f64,
}

impl Default for Tally {
    fn default() -> Self {
        let g = AUTO_GAPS.len() * AUTO_LENGTHS.len();
        Self {
            points: 0,
            kept: vec![0; g],
            score: vec![0.0; g],
            score_all: 0.0,
        }
    }
}

impl Tally {
    /// Add one sampled frame. `near_keys` come from the previous and next MS1
    /// frames, `far_keys` from the frames [`Sampling::far`] MS1 frames away,
    /// both via [`support_keys`].
    pub fn add_frame(
        &mut self,
        frame: &FlatFrame,
        near_keys: &[u64],
        far_keys: &[u64],
        base: &FilterParams,
    ) {
        let frame = &sorted_by_tof(frame);
        let sup = near(frame, near_keys);
        let ctl = near(frame, far_keys);
        let e: Vec<f64> = (0..frame.len())
            .map(|i| (sup[i] as i32 - ctl[i] as i32) as f64 * frame.intensity[i] as f64)
            .collect();
        self.points += frame.len() as u64;
        self.score_all += e.iter().sum::<f64>();
        for (j, m) in grid_keep_masks(frame, base).iter().enumerate() {
            self.kept[j] += m.iter().filter(|&&b| b).count() as u64;
            self.score[j] += (0..frame.len())
                .filter(|&i| m[i])
                .map(|i| e[i])
                .sum::<f64>();
        }
    }

    /// Combine two tallies (frames processed in parallel).
    pub fn merge(mut self, other: &Tally) -> Tally {
        self.points += other.points;
        self.score_all += other.score_all;
        for j in 0..self.kept.len() {
            self.kept[j] += other.kept[j];
            self.score[j] += other.score[j];
        }
        self
    }

    /// Per-setting results in [`grid`] order, or `None` when the frames hold no
    /// points or no net repeated signal (the estimate is undefined).
    pub fn estimates(&self) -> Option<Vec<SettingEstimate>> {
        if self.points == 0 || self.score_all.is_nan() || self.score_all <= 0.0 {
            return None;
        }
        Some(
            grid()
                .into_iter()
                .enumerate()
                .map(|(j, (l, g))| SettingEstimate {
                    min_feature_length: l,
                    max_internal_gap: g,
                    kept_pct: 100.0 * self.kept[j] as f64 / self.points as f64,
                    estimate: 100.0 * self.score[j] / self.score_all,
                })
                .collect(),
        )
    }
}

/// One grid setting's result on one run.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct SettingEstimate {
    /// Grid `min_feature_length`.
    pub min_feature_length: usize,
    /// Grid `max_internal_gap`.
    pub max_internal_gap: usize,
    /// Percent of sampled MS1 points the setting keeps.
    pub kept_pct: f64,
    /// Percent of the estimated real MS1 signal the setting keeps.
    pub estimate: f64,
}

/// The chosen setting.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct AutoChoice {
    /// Chosen `min_feature_length`.
    pub min_feature_length: usize,
    /// Chosen `max_internal_gap`.
    pub max_internal_gap: usize,
    /// True when the setting meets `limit` in every run; false when no setting
    /// did and the one with the highest worst-run estimate was taken.
    pub met_limit: bool,
}

/// One setting for all runs: among settings whose estimate is `>= limit` in
/// every run, the fewest mean kept points; if none, the highest worst-run
/// estimate. Every run must list the grid in the same order. `None` for no runs.
pub fn choose(runs: &[Vec<SettingEstimate>], limit: f64) -> Option<AutoChoice> {
    let first = runs.first()?;
    let n = runs.len() as f64;
    let rows: Vec<(usize, usize, f64, f64)> = (0..first.len())
        .map(|j| {
            let worst = runs
                .iter()
                .map(|r| r[j].estimate)
                .fold(f64::INFINITY, f64::min);
            let mean_kept = runs.iter().map(|r| r[j].kept_pct).sum::<f64>() / n;
            (
                first[j].min_feature_length,
                first[j].max_internal_gap,
                worst,
                mean_kept,
            )
        })
        .collect();
    // Ties keep the earlier grid entry (strict comparisons).
    let mut best: Option<(usize, f64)> = None;
    for (j, r) in rows.iter().enumerate() {
        if r.2 >= limit && best.is_none_or(|(_, k)| r.3 < k) {
            best = Some((j, r.3));
        }
    }
    let (j, met) = match best {
        Some((j, _)) => (j, true),
        None => {
            let mut b = 0;
            for (j, r) in rows.iter().enumerate() {
                if r.2 > rows[b].2 {
                    b = j;
                }
            }
            (b, false)
        }
    };
    Some(AutoChoice {
        min_feature_length: rows[j].0,
        max_internal_gap: rows[j].1,
        met_limit: met,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filter::filter_iterated;

    fn lcg(seed: &mut u64) -> u32 {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*seed >> 33) as u32
    }

    /// Random frame: background points plus vertical streaks of varied length.
    fn frame(seed: u64, n_bg: usize, n_streaks: usize) -> FlatFrame {
        let mut s = seed;
        let mut b = seed ^ 0x9e37_79b9_7f4a_7c15;
        let (mut scan, mut tof, mut inten) = (vec![], vec![], vec![]);
        for _ in 0..n_bg {
            let s = &mut b;
            scan.push(lcg(s) % 60);
            tof.push(lcg(s) % 400);
            inten.push(1 + lcg(s) % 50);
        }
        for _ in 0..n_streaks {
            let t = lcg(&mut s) % 400;
            let s0 = lcg(&mut s) % 40;
            let len = 1 + lcg(&mut s) % 15;
            for k in 0..len {
                if lcg(&mut s) % 4 != 0 {
                    scan.push((s0 + k).min(59));
                    tof.push(t + lcg(&mut s) % 2);
                    inten.push(10 + lcg(&mut s) % 500);
                }
            }
        }
        FlatFrame {
            frame_id: 1,
            num_scans: 60,
            scan,
            tof,
            intensity: inten,
        }
    }

    #[test]
    fn grid_masks_equal_filter_iterated() {
        for seed in 0..20 {
            let f = frame(seed, 400, 40);
            for base in [
                FilterParams::default(),
                FilterParams {
                    num_iterations: 1,
                    ..Default::default()
                },
                FilterParams {
                    num_iterations: 3,
                    min_window_intensity: 20,
                    min_feature_intensity: 300,
                    ..Default::default()
                },
            ] {
                let masks = grid_keep_masks(&f, &base);
                for (j, (l, g)) in grid().into_iter().enumerate() {
                    let p = FilterParams {
                        min_feature_length: l,
                        max_internal_gap: g,
                        ..base
                    };
                    assert_eq!(masks[j], filter_iterated(&f, &p), "seed {seed} L{l} g{g}");
                }
            }
        }
    }

    #[test]
    fn near_matches_brute_force() {
        let f = frame(7, 300, 20);
        let g = frame(8, 300, 20);
        let keys = support_keys(&[&g], &FilterParams::default());
        let got = near(&f, &keys);
        for (i, &hit) in got.iter().enumerate() {
            let want = keys.iter().any(|&k| {
                let (ks, kt) = ((k >> 32) as i64, (k & 0xffff_ffff) as i64);
                (ks - f.scan[i] as i64).abs() <= 3 && (kt - f.tof[i] as i64).abs() <= 2
            });
            assert_eq!(hit, want);
        }
    }

    #[test]
    fn repeated_streaks_score_and_noise_does_not() {
        // Same streaks in the neighbour frame, different ones far away: the
        // estimate for the loosest setting is near 100, and stricter settings
        // keep less of it.
        let f = frame(11, 2000, 60);
        let nb = frame(11, 0, 60);
        let far = frame(99, 0, 60);
        let base = FilterParams::default();
        let mut t = Tally::default();
        t.add_frame(
            &f,
            &support_keys(&[&nb], &base),
            &support_keys(&[&far], &base),
            &base,
        );
        let e = t.estimates().unwrap();
        assert!(e[0].estimate > 90.0, "{e:?}"); // L2 gap2
        assert!(e[7].estimate < e[0].estimate); // L12 gap2
        assert!(e[7].kept_pct < e[0].kept_pct);
    }

    #[test]
    fn no_signal_gives_none() {
        let f = frame(3, 500, 0);
        let mut t = Tally::default();
        t.add_frame(&f, &[], &[], &FilterParams::default());
        assert_eq!(t.estimates(), None);
        assert_eq!(Tally::default().estimates(), None);
    }

    fn est(l: usize, g: usize, kept: f64, e: f64) -> SettingEstimate {
        SettingEstimate {
            min_feature_length: l,
            max_internal_gap: g,
            kept_pct: kept,
            estimate: e,
        }
    }

    #[test]
    fn choose_single_run() {
        let r = vec![
            est(2, 2, 80.0, 97.0),
            est(5, 2, 50.0, 91.0),
            est(8, 2, 30.0, 85.0),
        ];
        let c = choose(std::slice::from_ref(&r), 90.0).unwrap();
        assert_eq!(
            (c.min_feature_length, c.max_internal_gap, c.met_limit),
            (5, 2, true)
        );
        let c = choose(&[r], 99.0).unwrap();
        assert_eq!((c.min_feature_length, c.met_limit), (2, false));
    }

    #[test]
    fn choose_many_runs_needs_limit_in_every_run() {
        let a = vec![
            est(2, 2, 80.0, 97.0),
            est(5, 2, 50.0, 91.0),
            est(8, 2, 30.0, 90.5),
        ];
        let b = vec![
            est(2, 2, 82.0, 96.0),
            est(5, 2, 52.0, 89.0),
            est(8, 2, 32.0, 80.0),
        ];
        let c = choose(&[a.clone(), b.clone()], 90.0).unwrap();
        assert_eq!((c.min_feature_length, c.met_limit), (2, true));
        // No setting meets the limit everywhere: highest worst-run estimate.
        let c = choose(&[a, b], 98.0).unwrap();
        assert_eq!((c.min_feature_length, c.met_limit), (2, false));
        assert_eq!(choose(&[], 90.0), None);
    }

    #[test]
    fn sampling_is_even_and_handles_short_runs() {
        let t: Vec<f64> = (0..1000).map(|i| i as f64).collect();
        let s = sample_ms1(&t).unwrap();
        assert_eq!(s.far, 40);
        assert_eq!(s.positions.len(), SAMPLE_FRAMES);
        assert!(s.positions[0] > 40 && *s.positions.last().unwrap() < 1000 - 41);
        assert!(s.positions.windows(2).all(|w| w[1] > w[0]));
        assert_eq!(sample_ms1(&t[..80]), None);
        assert_eq!(sample_ms1(&[]), None);
        assert_eq!(sample_ms1(&[0.0, 0.0, 0.0]), None);
        // Few qualifying frames: all of them.
        let s = sample_ms1(&t[..100]).unwrap();
        assert_eq!(s.positions, (41..59).collect::<Vec<_>>());
    }
}
