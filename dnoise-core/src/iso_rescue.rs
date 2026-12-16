//! **Experimental** MS1 isotope rescue for the streak filter, off by default.
//!
//! In low-input runs many real precursors leave MS1 streaks shorter than the
//! default `min_feature_length`, and lowering that length for every point keeps
//! noise as well. This stage keeps the default survivors plus the points that
//! survive a looser streak setting AND have an isotope partner: another loose
//! survivor at `m/z ± 1.00336 / z` (`z` in the configured charge range), within
//! a few scans and TOF indices. Chance streaks rarely have one, so the evidence
//! that rescues a short streak is the isotope pattern rather than its length.
//!
//! m/z comes from the linear acquisition-range map ([`Tof2MzConverter`]), which
//! is accurate to well under the TOF tolerance over one isotope spacing.

use crate::convert::{ConvertableDomain, Tof2MzConverter};
use crate::filter::filter_iterated;
use crate::frame::FlatFrame;
use crate::params::{FilterParams, IsoRescueParams};

/// Mass difference between the 13C and 12C isotopologues (Da).
pub const ISOTOPE_SPACING: f64 = 1.003_36;

fn key(scan: u32, tof: u32) -> u64 {
    (u64::from(scan) << 32) | u64::from(tof)
}

/// Any key in `sorted` within `scan ± scan_tol` and `tof ± tof_tol`.
fn any_near(sorted: &[u64], scan: u32, tof: i64, rp: &IsoRescueParams) -> bool {
    if tof < 0 || tof > i64::from(u32::MAX) {
        return false;
    }
    let tof = tof as u32;
    let lo_tof = tof.saturating_sub(rp.tof_tol);
    let hi_tof = tof.saturating_add(rp.tof_tol);
    let lo_scan = scan.saturating_sub(rp.scan_tol);
    let hi_scan = scan.saturating_add(rp.scan_tol);
    (lo_scan..=hi_scan).any(|s| {
        let lo = key(s, lo_tof);
        let hi = key(s, hi_tof);
        let start = sorted.partition_point(|&k| k < lo);
        start < sorted.len() && sorted[start] <= hi
    })
}

/// `strict` widened by the rescue rule: a point is kept when `strict` keeps it,
/// or when the loose streak setting keeps it and it has a loose-surviving
/// isotope partner. `strict` is the default filter's mask for `frame`.
pub fn rescue_mask(
    frame: &FlatFrame,
    strict: &[bool],
    params: &FilterParams,
    rp: &IsoRescueParams,
    tof2mz: &Tof2MzConverter,
) -> Vec<bool> {
    let loose_params = FilterParams {
        min_feature_length: rp.min_feature_length,
        max_internal_gap: rp.max_internal_gap,
        ..*params
    };
    let loose = filter_iterated(frame, &loose_params);
    let mut partners: Vec<u64> = (0..frame.len())
        .filter(|&k| loose[k])
        .map(|k| key(frame.scan[k], frame.tof[k]))
        .collect();
    partners.sort_unstable();
    partners.dedup();
    let mut keep = strict.to_vec();
    for k in 0..frame.len() {
        if keep[k] || !loose[k] {
            continue;
        }
        let mz = tof2mz.convert(frame.tof[k]);
        'charges: for z in rp.min_charge..=rp.max_charge {
            for sign in [1.0, -1.0] {
                let partner_mz = mz + sign * ISOTOPE_SPACING / f64::from(z);
                if partner_mz <= 0.0 {
                    continue;
                }
                let partner_tof = tof2mz.invert(partner_mz).round() as i64;
                if any_near(&partners, frame.scan[k], partner_tof, rp) {
                    keep[k] = true;
                    break 'charges;
                }
            }
        }
    }
    keep
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A short streak (3 scans, below the default length 5) at TOF `t`, with
    /// unit intensity.
    fn streak(scan: &mut Vec<u32>, tof: &mut Vec<u32>, t: u32, s0: u32) {
        for s in s0..s0 + 3 {
            scan.push(s);
            tof.push(t);
        }
    }

    #[test]
    fn rescues_a_short_streak_only_with_an_isotope_partner() {
        let conv = Tof2MzConverter::from_boundaries(100.0, 1700.0, 400_000);
        let mono = 150_000u32;
        let mz = conv.convert(mono);
        let partner = conv.invert(mz + ISOTOPE_SPACING / 2.0).round() as u32;
        let (mut scan, mut tof) = (Vec::new(), Vec::new());
        streak(&mut scan, &mut tof, mono, 100);
        streak(&mut scan, &mut tof, partner, 100);
        // A lone short streak with nothing at its isotope positions.
        streak(&mut scan, &mut tof, 250_000, 300);
        let n = scan.len();
        let frame = FlatFrame {
            frame_id: 1,
            num_scans: 700,
            scan,
            tof,
            intensity: vec![10; n],
        };
        let params = FilterParams::default();
        let strict = filter_iterated(&frame, &params);
        assert!(strict.iter().all(|&k| !k), "3-scan streaks fail length 5");
        let keep = rescue_mask(&frame, &strict, &params, &IsoRescueParams::default(), &conv);
        assert!(keep[..6].iter().all(|&k| k), "the isotope pair is rescued");
        assert!(keep[6..].iter().all(|&k| !k), "the lone streak is not");
    }

    #[test]
    fn keeps_every_strict_survivor() {
        let conv = Tof2MzConverter::from_boundaries(100.0, 1700.0, 400_000);
        let frame = FlatFrame {
            frame_id: 1,
            num_scans: 700,
            scan: (10..20).collect(),
            tof: vec![5000; 10],
            intensity: vec![10; 10],
        };
        let params = FilterParams::default();
        let strict = filter_iterated(&frame, &params);
        assert!(strict.iter().all(|&k| k));
        let keep = rescue_mask(&frame, &strict, &params, &IsoRescueParams::default(), &conv);
        assert_eq!(keep, strict);
    }
}
