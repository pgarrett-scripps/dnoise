//! The streak filter's kernel, shared by [`crate::filter`] and [`crate::auto`].
//!
//! It works on a frame sorted by (TOF, scan). [`crate::filter`] states the rule
//! it implements, and its tests hold the direct implementation it must match.

use crate::frame::FlatFrame;
use crate::params::FilterParams;

/// True when the points are ordered by (TOF, scan).
pub(crate) fn is_sorted_by_tof(f: &FlatFrame) -> bool {
    (1..f.len()).all(|i| (f.tof[i - 1], f.scan[i - 1]) <= (f.tof[i], f.scan[i]))
}

/// The order that sorts the frame by (TOF, scan).
pub(crate) fn tof_order(f: &FlatFrame) -> Vec<usize> {
    // Sorting the packed values is much faster than sorting indices by a key.
    let mut v: Vec<(u64, usize)> = (0..f.len())
        .map(|i| (key(f.scan[i], f.tof[i]), i))
        .collect();
    v.sort_unstable();
    v.into_iter().map(|(_, i)| i).collect()
}

pub(crate) fn subset(frame: &FlatFrame, idx: &[usize]) -> FlatFrame {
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
pub(crate) fn in_tof_order<T: Clone + Default>(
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
pub(crate) fn key(scan: u32, tof: u32) -> u64 {
    ((tof as u64) << 32) | scan as u64
}

/// Per target `(scan, TOF)`: is any key within `ds` scans and `dt` TOF indices?
/// `keys` are sorted [`key`] values, and the targets come in non-decreasing TOF
/// order. One sweep over both, with a per-scan count of the keys inside the TOF
/// window. A negative target TOF matches nothing.
pub(crate) fn near_sweep(
    targets: impl Iterator<Item = (u32, i64)>,
    keys: &[u64],
    ds: u32,
    dt: u32,
) -> Vec<bool> {
    let kt = |k: u64| (k >> 32) as i64;
    let ks = |k: u64| (k & 0xffff_ffff) as usize;
    let scans = keys.iter().map(|&k| ks(k) + 1).max().unwrap_or(0);
    let mut cnt = vec![0u32; scans];
    let (mut lo, mut hi) = (0usize, 0usize);
    targets
        .map(|(scan, t)| {
            if t < 0 {
                return false;
            }
            while hi < keys.len() && kt(keys[hi]) <= t + i64::from(dt) {
                cnt[ks(keys[hi])] += 1;
                hi += 1;
            }
            while lo < hi && kt(keys[lo]) < t - i64::from(dt) {
                cnt[ks(keys[lo])] -= 1;
                lo += 1;
            }
            let a = scan.saturating_sub(ds) as usize;
            let b = (scan as usize + ds as usize + 1).min(scans);
            a < b && cnt[a..b].iter().any(|&c| c > 0)
        })
        .collect()
}

/// Reusable buffers of the span kernel.
#[derive(Default)]
pub(crate) struct Scratch {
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

/// [`crate::auto::span_stats`] on a frame sorted by (TOF, scan), over only the points
/// listed in `idx` (ascending positions; the others add nothing, as if removed
/// from the frame). Results are per entry of `idx`. The TOF window slides (each
/// point enters and leaves once), and per scan the summed intensity plus two
/// bitsets (positive, occupied) give each point's run without rebuilding the
/// whole run list for every TOF block.
pub(crate) fn span_stats_sorted(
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

pub(crate) fn accept(count: u32, total: u64, l: usize, p: &FilterParams) -> bool {
    count > 0 && count as usize >= l && total >= p.min_feature_intensity
}

/// Passes 2.. of [`crate::filter::filter_iterated`] from the pass-1 mask.
pub(crate) fn iterate_from(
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
pub(crate) fn iterated_sorted(f: &FlatFrame, p: &FilterParams, sc: &mut Scratch) -> Vec<bool> {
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
