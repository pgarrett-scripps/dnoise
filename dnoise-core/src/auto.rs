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

/// True when the points are ordered by (TOF, scan).
fn is_sorted_by_tof(f: &FlatFrame) -> bool {
    (1..f.len()).all(|i| (f.tof[i - 1], f.scan[i - 1]) <= (f.tof[i], f.scan[i]))
}

/// The order that sorts the frame by (TOF, scan).
fn tof_order(f: &FlatFrame) -> Vec<usize> {
    let mut o: Vec<usize> = (0..f.len()).collect();
    o.sort_unstable_by_key(|&i| (f.tof[i], f.scan[i]));
    o
}

/// The frame's points ordered by (TOF, scan). Keep decisions do not depend on
/// point order; the estimator works on sorted frames throughout.
pub fn sorted_by_tof(f: &FlatFrame) -> FlatFrame {
    if is_sorted_by_tof(f) {
        return f.clone();
    }
    // Sort packed (TOF, scan, intensity) values: much faster than sorting
    // indices by a key, and the same order (ties are identical points).
    let mut v: Vec<(u64, u32)> = (0..f.len())
        .map(|i| (key(f.scan[i], f.tof[i]), f.intensity[i]))
        .collect();
    v.sort_unstable();
    FlatFrame {
        frame_id: f.frame_id,
        num_scans: f.num_scans,
        scan: v.iter().map(|&(k, _)| (k & 0xffff_ffff) as u32).collect(),
        tof: v.iter().map(|&(k, _)| (k >> 32) as u32).collect(),
        intensity: v.iter().map(|&(_, x)| x).collect(),
    }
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

/// Run `f` on the frame sorted by (TOF, scan) and return per-point results in
/// the caller's order.
fn in_tof_order<T: Clone + Default>(
    frame: &FlatFrame,
    f: impl FnOnce(&FlatFrame) -> Vec<T>,
) -> Vec<T> {
    if is_sorted_by_tof(frame) {
        return f(frame);
    }
    let o = tof_order(frame);
    let r = f(&subset(frame, &o));
    let mut out = vec![T::default(); frame.len()];
    for (j, &i) in o.iter().enumerate() {
        out[i] = r[j].clone();
    }
    out
}

/// Tof-major key: sorted keys are ordered by (TOF, scan).
fn key(scan: u32, tof: u32) -> u64 {
    ((tof as u64) << 32) | scan as u64
}

/// Sorted, de-duplicated `(TOF, scan)` keys (TOF in the high 32 bits) of the
/// points in `frames` that survive the support filter.
pub fn support_keys(frames: &[&FlatFrame], base: &FilterParams) -> Vec<u64> {
    let p = support_params(base);
    let mut keys = Vec::new();
    let mut sc = Scratch::default();
    for f in frames {
        let f = &sorted_by_tof(f);
        let keep = iterated_sorted(f, &p, &mut sc);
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
/// [`SUPPORT_TOF_RADIUS`] TOF indices? `keys` as from [`support_keys`].
pub fn near(frame: &FlatFrame, keys: &[u64]) -> Vec<bool> {
    in_tof_order(frame, |f| near_sorted(f, keys))
}

/// [`near`] on a frame sorted by TOF: one sweep over points and keys with a
/// per-scan count of the keys inside the TOF window.
fn near_sorted(f: &FlatFrame, keys: &[u64]) -> Vec<bool> {
    let ds = SUPPORT_SCAN_RADIUS as usize;
    let dt = SUPPORT_TOF_RADIUS;
    let n = f.len();
    let mut out = vec![false; n];
    if n == 0 || keys.is_empty() {
        return out;
    }
    let kt = |k: u64| (k >> 32) as u32;
    let ks = |k: u64| (k & 0xffff_ffff) as usize;
    let max_scan = keys.iter().map(|&k| ks(k)).max().unwrap_or(0);
    let mut cnt = vec![0u32; max_scan + 1];
    let (mut lo, mut hi) = (0usize, 0usize);
    let mut i = 0;
    while i < n {
        let t = f.tof[i];
        let (lo_v, hi_v) = (t.saturating_sub(dt), t.saturating_add(dt));
        while hi < keys.len() && kt(keys[hi]) <= hi_v {
            cnt[ks(keys[hi])] += 1;
            hi += 1;
        }
        while lo < hi && kt(keys[lo]) < lo_v {
            cnt[ks(keys[lo])] -= 1;
            lo += 1;
        }
        while i < n && f.tof[i] == t {
            let s = f.scan[i] as usize;
            let a = s.saturating_sub(ds);
            let b = (s + ds).min(max_scan);
            out[i] = a <= b && cnt[a..=b].iter().any(|&c| c > 0);
            i += 1;
        }
    }
    out
}

/// Reusable buffers of the span kernel.
#[derive(Default)]
struct Scratch {
    profile: Vec<u64>,
    pos: Vec<u64>,
    occ: Vec<u64>,
}

fn bit(b: &[u64], i: usize) -> bool {
    (b[i >> 6] >> (i & 63)) & 1 == 1
}

/// Bits `[start, start + len)` of `b` (`len <= 64`) as the low bits of a word;
/// bits past the end read as 0.
fn bits_at(b: &[u64], start: usize, len: usize) -> u64 {
    if len == 0 {
        return 0;
    }
    let (w, o) = (start >> 6, start & 63);
    let get = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut v = get(w) >> o;
    if o != 0 {
        v |= get(w + 1) << (64 - o);
    }
    if len < 64 { v & ((1u64 << len) - 1) } else { v }
}

/// Largest set bit in the `len` positions before `end`.
fn last_before(b: &[u64], end: usize, len: usize) -> Option<usize> {
    let lo = end.saturating_sub(len);
    let mut hi = end;
    while hi > lo {
        let n = (hi - lo).min(64);
        let w = bits_at(b, hi - n, n);
        if w != 0 {
            return Some(hi - n + 63 - w.leading_zeros() as usize);
        }
        hi -= n;
    }
    None
}

/// Smallest set bit in the `len` positions from `start` on.
fn first_from(b: &[u64], start: usize, len: usize) -> Option<usize> {
    let hi = start.saturating_add(len).min(b.len() * 64);
    let mut lo = start;
    while lo < hi {
        let n = (hi - lo).min(64);
        let w = bits_at(b, lo, n);
        if w != 0 {
            return Some(lo + w.trailing_zeros() as usize);
        }
        lo += n;
    }
    None
}

fn set_bit(b: &mut [u64], i: usize, on: bool) {
    let m = 1u64 << (i & 63);
    if on {
        b[i >> 6] |= m;
    } else {
        b[i >> 6] &= !m;
    }
}

/// [`span_stats`] on a frame sorted by (TOF, scan), over only the points
/// listed in `idx` (ascending positions; the others add nothing, as if removed
/// from the frame). Results are per entry of `idx`. The TOF window slides (each point enters and
/// leaves once), and per scan the summed intensity plus two bitsets (positive,
/// occupied) give each point's run without rebuilding the whole run list for
/// every TOF block.
fn span_stats_sorted(
    f: &FlatFrame,
    idx: &[usize],
    p: &FilterParams,
    sc: &mut Scratch,
) -> (Vec<u32>, Vec<u64>) {
    let mut count = vec![0u32; idx.len()];
    let mut total = vec![0u64; idx.len()];
    if idx.is_empty() {
        return (count, total);
    }
    let words = f.num_scans.div_ceil(64).max(1);
    sc.profile.clear();
    sc.profile.resize(f.num_scans.max(1), 0);
    sc.pos.clear();
    sc.pos.resize(words, 0);
    sc.occ.clear();
    sc.occ.resize(words, 0);
    let Scratch { profile, pos, occ } = sc;
    let mwi = p.min_window_intensity;
    let step = p.max_internal_gap + 1;
    let w = p.mz_half_width;
    let m = idx.len();
    let (mut lo, mut hi) = (0usize, 0usize);
    let mut k = 0;
    while k < m {
        let c = f.tof[idx[k]];
        let block_lo = k;
        while k < m && f.tof[idx[k]] == c {
            k += 1;
        }
        let (lo_v, hi_v) = (c.saturating_sub(w), c.saturating_add(w));
        while hi < m && f.tof[idx[hi]] <= hi_v {
            let i = idx[hi];
            let s = f.scan[i] as usize;
            profile[s] += f.intensity[i] as u64;
            set_bit(pos, s, profile[s] > 0);
            set_bit(occ, s, profile[s] > 0 && profile[s] >= mwi);
            hi += 1;
        }
        while f.tof[idx[lo]] < lo_v {
            let i = idx[lo];
            let s = f.scan[i] as usize;
            profile[s] -= f.intensity[i] as u64;
            set_bit(pos, s, profile[s] > 0);
            set_bit(occ, s, profile[s] > 0 && profile[s] >= mwi);
            lo += 1;
        }
        // Block points ascend in scan: reuse the last run while it covers them.
        let mut last: Option<(usize, usize, u32, u64)> = None;
        for q in block_lo..k {
            let s = f.scan[idx[q]] as usize;
            if let Some((a, b, cn, tt)) = last {
                if s >= a && s <= b {
                    count[q] = cn;
                    total[q] = tt;
                    continue;
                }
            }
            // Nearest occupied scans at or around `s`. A run bridging an
            // unoccupied `s` has occupied scans on both sides within `step`
            // in total, and a run extends only across at most `step` scans.
            let (mut a, mut b) = if bit(occ, s) {
                (s, s)
            } else {
                let Some(a) = last_before(occ, s, step - 1) else {
                    continue;
                };
                let Some(b) = first_from(occ, s + 1, step - (s - a)) else {
                    continue;
                };
                (a, b)
            };
            while let Some(x) = last_before(occ, a, step) {
                a = x;
            }
            while let Some(x) = first_from(occ, b + 1, step) {
                b = x;
            }
            let mut cn = 0u32;
            let mut tt = 0u64;
            for wi in (a >> 6)..=(b >> 6) {
                let mut m = u64::MAX;
                if wi == a >> 6 {
                    m &= u64::MAX << (a & 63);
                }
                if wi == b >> 6 {
                    m &= u64::MAX >> (63 - (b & 63));
                }
                cn += (occ[wi] & m).count_ones();
                let mut x = pos[wi] & m;
                while x != 0 {
                    tt += profile[(wi << 6) + x.trailing_zeros() as usize];
                    x &= x - 1;
                }
            }
            count[q] = cn;
            total[q] = tt;
            last = Some((a, b, cn, tt));
        }
    }
    (count, total)
}

/// Per point: occupied-scan count and summed window intensity of the
/// gap-closed run covering it in one pass of the filter, before any length or
/// intensity acceptance (0, 0 when the point is in no run). One pass of
/// [`crate::filter::filter_once`] keeps exactly the points with
/// `count >= min_feature_length` and `total >= min_feature_intensity`;
/// `min_feature_length` is not read.
pub fn span_stats(frame: &FlatFrame, p: &FilterParams) -> (Vec<u32>, Vec<u64>) {
    let r = in_tof_order(frame, |f| {
        let all: Vec<usize> = (0..f.len()).collect();
        let (c, t) = span_stats_sorted(f, &all, p, &mut Scratch::default());
        c.into_iter().zip(t).collect::<Vec<(u32, u64)>>()
    });
    r.into_iter().unzip()
}

fn accept(count: u32, total: u64, l: usize, p: &FilterParams) -> bool {
    count > 0 && count as usize >= l && total >= p.min_feature_intensity
}

/// Passes 2.. of [`crate::filter::filter_iterated`] from the pass-1 mask.
fn iterate_from(
    f: &FlatFrame,
    mut keep: Vec<bool>,
    p: &FilterParams,
    sc: &mut Scratch,
) -> Vec<bool> {
    for _ in 1..p.num_iterations {
        if !keep.iter().any(|&b| b) {
            break;
        }
        let active: Vec<usize> = (0..f.len()).filter(|&i| keep[i]).collect();
        let (c, t) = span_stats_sorted(f, &active, p, sc);
        let mut next = vec![false; f.len()];
        for (q, &i) in active.iter().enumerate() {
            next[i] = accept(c[q], t[q], p.min_feature_length, p);
        }
        let any = next.iter().any(|&b| b);
        keep = next;
        if !any {
            break;
        }
    }
    keep
}

/// [`crate::filter::filter_iterated`] on a frame sorted by (TOF, scan).
fn iterated_sorted(f: &FlatFrame, p: &FilterParams, sc: &mut Scratch) -> Vec<bool> {
    let n = f.len();
    if n == 0 || p.num_iterations == 0 {
        return vec![true; n];
    }
    let all: Vec<usize> = (0..n).collect();
    let (c, t) = span_stats_sorted(f, &all, p, sc);
    let keep = (0..n)
        .map(|i| accept(c[i], t[i], p.min_feature_length, p))
        .collect();
    iterate_from(f, keep, p, sc)
}

/// Keep masks for every `(length, gap)` in [`grid`], each equal to
/// [`crate::filter::filter_iterated`] with `base`'s other parameters. The first
/// pass is shared by all lengths of one gap.
pub fn grid_keep_masks(frame: &FlatFrame, base: &FilterParams) -> Vec<Vec<bool>> {
    if is_sorted_by_tof(frame) {
        return grid_keep_masks_sorted(frame, base);
    }
    let o = tof_order(frame);
    grid_keep_masks_sorted(&subset(frame, &o), base)
        .into_iter()
        .map(|m| {
            let mut out = vec![false; frame.len()];
            for (j, &i) in o.iter().enumerate() {
                out[i] = m[j];
            }
            out
        })
        .collect()
}

fn grid_keep_masks_sorted(frame: &FlatFrame, base: &FilterParams) -> Vec<Vec<bool>> {
    AUTO_GAPS
        .iter()
        .flat_map(|&g| gap_keep_masks_sorted(frame, base, g))
        .collect()
}

/// The [`grid_keep_masks`] entries of one gap (one mask per [`AUTO_LENGTHS`]
/// value), so callers can run the gaps in parallel.
pub fn gap_keep_masks(frame: &FlatFrame, base: &FilterParams, gap: usize) -> Vec<Vec<bool>> {
    if is_sorted_by_tof(frame) {
        return gap_keep_masks_sorted(frame, base, gap);
    }
    let o = tof_order(frame);
    gap_keep_masks_sorted(&subset(frame, &o), base, gap)
        .into_iter()
        .map(|m| {
            let mut out = vec![false; frame.len()];
            for (j, &i) in o.iter().enumerate() {
                out[i] = m[j];
            }
            out
        })
        .collect()
}

fn gap_keep_masks_sorted(frame: &FlatFrame, base: &FilterParams, gap: usize) -> Vec<Vec<bool>> {
    let n = frame.len();
    if n == 0 || base.num_iterations == 0 {
        return vec![vec![true; n]; AUTO_LENGTHS.len()];
    }
    let mut sc = Scratch::default();
    let all: Vec<usize> = (0..n).collect();
    let pg = FilterParams {
        max_internal_gap: gap,
        ..*base
    };
    let (count, total) = span_stats_sorted(frame, &all, &pg, &mut sc);
    AUTO_LENGTHS
        .iter()
        .map(|&l| {
            let p = FilterParams {
                min_feature_length: l,
                ..pg
            };
            let keep = (0..n).map(|i| accept(count[i], total[i], l, &p)).collect();
            iterate_from(frame, keep, &p, &mut sc)
        })
        .collect()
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
        self.add_masks(frame, near_keys, far_keys, &grid_keep_masks(frame, base));
    }

    /// As [`Tally::add_frame`] with the frame already ordered by
    /// [`sorted_by_tof`] and its [`grid_keep_masks`] already computed (for
    /// example per gap with [`gap_keep_masks`], in parallel).
    pub fn add_masks(
        &mut self,
        frame: &FlatFrame,
        near_keys: &[u64],
        far_keys: &[u64],
        masks: &[Vec<bool>],
    ) {
        let sup = near(frame, near_keys);
        let ctl = near(frame, far_keys);
        let e: Vec<f64> = (0..frame.len())
            .map(|i| (sup[i] as i32 - ctl[i] as i32) as f64 * frame.intensity[i] as f64)
            .collect();
        self.points += frame.len() as u64;
        self.score_all += e.iter().sum::<f64>();
        for (j, m) in masks.iter().enumerate() {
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
                let (kt, ks) = ((k >> 32) as i64, (k & 0xffff_ffff) as i64);
                (ks - f.scan[i] as i64).abs() <= 3 && (kt - f.tof[i] as i64).abs() <= 2
            });
            assert_eq!(hit, want);
        }
    }

    #[test]
    fn kernel_matches_filter_on_sorted_frames_and_zero_intensity() {
        for seed in 0..20 {
            let mut f = frame(seed, 600, 50);
            // Some zero-intensity points: touched but never occupied.
            for i in (0..f.len()).step_by(7) {
                f.intensity[i] = 0;
            }
            let fs = sorted_by_tof(&f);
            for base in [
                FilterParams::default(),
                FilterParams {
                    num_iterations: 4,
                    min_window_intensity: 30,
                    min_feature_intensity: 500,
                    mz_half_width: 1,
                    ..Default::default()
                },
            ] {
                let masks = grid_keep_masks(&fs, &base);
                for (j, (l, g)) in grid().into_iter().enumerate() {
                    let p = FilterParams {
                        min_feature_length: l,
                        max_internal_gap: g,
                        ..base
                    };
                    assert_eq!(masks[j], filter_iterated(&fs, &p), "seed {seed} L{l} g{g}");
                }
                let sp = support_params(&base);
                let want: Vec<u64> = {
                    let k = filter_iterated(&f, &sp);
                    let mut v: Vec<u64> = (0..f.len())
                        .filter(|&i| k[i])
                        .map(|i| key(f.scan[i], f.tof[i]))
                        .collect();
                    v.sort_unstable();
                    v.dedup();
                    v
                };
                assert_eq!(support_keys(&[&f], &base), want, "seed {seed}");
            }
        }
    }

    #[test]
    fn kernel_matches_filter_across_bitset_words() {
        // Scans shifted over 64-bit word boundaries of the scan bitsets.
        for seed in 0..10 {
            for offset in [0u32, 30, 61, 100, 135] {
                let mut f = frame(seed, 500, 50);
                f.num_scans = 200;
                for s in f.scan.iter_mut() {
                    *s += offset;
                }
                for base in [
                    FilterParams::default(),
                    FilterParams {
                        num_iterations: 3,
                        min_window_intensity: 25,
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
                        assert_eq!(
                            masks[j],
                            filter_iterated(&f, &p),
                            "seed {seed} off {offset} L{l} g{g}"
                        );
                    }
                }
            }
        }
    }

    /// Runs may bridge more empty scans than one bitset word holds.
    #[test]
    fn kernel_matches_filter_at_large_gaps() {
        for seed in 0..10 {
            let mut f = frame(seed, 60, 6);
            f.num_scans = 60 * 17;
            for s in f.scan.iter_mut() {
                *s *= 17;
            }
            for gap in [0, 15, 16, 17, 62, 63, 64, 65, 100, 200, 2000] {
                for l in [1, 3, 8] {
                    let p = FilterParams {
                        max_internal_gap: gap,
                        min_feature_length: l,
                        ..Default::default()
                    };
                    let want = filter_iterated(&f, &p);
                    let got = iterated_sorted(&sorted_by_tof(&f), &p, &mut Scratch::default());
                    let mut back = vec![false; f.len()];
                    for (j, &i) in tof_order(&f).iter().enumerate() {
                        back[i] = got[j];
                    }
                    assert_eq!(back, want, "seed {seed} gap {gap} L{l}");
                }
            }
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
