//! **Experimental** MS1 isotope rescue for the streak filter, off by default
//! ([`crate::Stages::iso_rescue`]).
//!
//! In low-input runs many real precursors leave MS1 streaks shorter than the
//! default `min_feature_length`, and lowering that length for every point keeps
//! noise as well. This stage keeps the streak filter's survivors plus the points
//! that survive a looser streak setting ([`LENGTH`], [`GAP`]) AND have an isotope
//! partner: another loose survivor at `m/z +- 1.00336 / z` for a charge in
//! [`CHARGES`], within [`SCAN_TOL`] scans and [`TOF_TOL`] TOF indices.
//!
//! It adds nothing when the streak filter already runs at the loose setting or a
//! looser one. m/z comes from the linear acquisition-range map
//! ([`Tof2MzConverter`]), which is accurate to well under the TOF tolerance over
//! one isotope spacing.

use crate::convert::{ConvertableDomain, Tof2MzConverter};
use crate::frame::FlatFrame;
use crate::kernel::{Scratch, in_tof_order, iterated_sorted, key, near_sweep};
use crate::params::FilterParams;

/// Mass difference between the 13C and 12C isotopologues (Da).
pub const ISOTOPE_SPACING: f64 = 1.003_36;
/// Minimum occupied scans of the loose streak setting.
pub const LENGTH: usize = 3;
/// Maximum bridged gap of the loose streak setting.
pub const GAP: usize = 4;
/// Charge states whose isotope spacing is searched.
pub const CHARGES: std::ops::RangeInclusive<u8> = 2..=3;
/// Scan tolerance of the partner match.
pub const SCAN_TOL: u32 = 2;
/// TOF-index tolerance of the partner match.
pub const TOF_TOL: u32 = 2;

/// The streak filter's mask for `frame`, widened by the rescue.
pub(crate) fn streak_and_rescue(
    frame: &FlatFrame,
    params: &FilterParams,
    tof2mz: &Tof2MzConverter,
) -> Vec<bool> {
    if frame.is_empty() || params.num_iterations == 0 {
        return vec![true; frame.len()];
    }
    // Both settings and the partner search work on one sorted copy.
    in_tof_order(frame, |f| {
        let mut scratch = Scratch::default();
        let mut keep = iterated_sorted(f, params, &mut scratch);
        // A streak kept at a stricter setting is kept at a looser one, so the
        // loose pass has nothing to add here.
        if params.min_feature_length <= LENGTH && params.max_internal_gap >= GAP {
            return keep;
        }
        let loose_params = FilterParams {
            min_feature_length: LENGTH,
            max_internal_gap: GAP,
            ..*params
        };
        let loose = iterated_sorted(f, &loose_params, &mut scratch);
        rescue(f, &loose, tof2mz, &mut keep);
        keep
    })
}

/// Set `keep` for the `loose` points that have a loose isotope partner. `f` is
/// sorted by (TOF, scan).
fn rescue(f: &FlatFrame, loose: &[bool], tof2mz: &Tof2MzConverter, keep: &mut [bool]) {
    let mut partners: Vec<u64> = (0..f.len())
        .filter(|&k| loose[k])
        .map(|k| key(f.scan[k], f.tof[k]))
        .collect();
    partners.dedup();
    for z in CHARGES {
        for sign in [1.0, -1.0] {
            let open: Vec<usize> = (0..f.len()).filter(|&k| loose[k] && !keep[k]).collect();
            // Both conversions are monotone, so the targets stay in TOF order.
            let mut last = (u32::MAX, -1);
            let targets = open.iter().map(|&k| {
                if last.0 != f.tof[k] {
                    let mz = tof2mz.convert(f.tof[k]) + sign * ISOTOPE_SPACING / f64::from(z);
                    let tof = if mz > 0.0 {
                        tof2mz.invert(mz).round() as i64
                    } else {
                        -1
                    };
                    last = (f.tof[k], tof);
                }
                (f.scan[k], last.1)
            });
            let hits = near_sweep(targets, &partners, SCAN_TOL, TOF_TOL);
            for (&k, hit) in open.iter().zip(hits) {
                keep[k] |= hit;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::filter::filter_iterated;

    fn conv() -> Tof2MzConverter {
        Tof2MzConverter::from_boundaries(100.0, 1700.0, 400_000)
    }

    fn frame(points: &[(u32, u32)]) -> FlatFrame {
        FlatFrame {
            frame_id: 1,
            num_scans: 700,
            scan: points.iter().map(|p| p.0).collect(),
            tof: points.iter().map(|p| p.1).collect(),
            intensity: vec![10; points.len()],
        }
    }

    #[test]
    fn rescues_a_short_streak_only_with_an_isotope_partner() {
        let mono = 150_000u32;
        let partner = conv()
            .invert(conv().convert(mono) + ISOTOPE_SPACING / 2.0)
            .round() as u32;
        let streak = |t: u32, s0: u32| (s0..s0 + 3).map(move |s| (s, t));
        // The last short streak has nothing at its isotope positions.
        let points: Vec<_> = streak(mono, 100)
            .chain(streak(partner, 100))
            .chain(streak(250_000, 300))
            .collect();
        let f = frame(&points);
        let params = FilterParams::default();
        assert!(filter_iterated(&f, &params).iter().all(|&k| !k));
        let keep = streak_and_rescue(&f, &params, &conv());
        assert_eq!(keep, [[true; 6].as_slice(), &[false; 3]].concat());
        // Already at the loose setting: the filter alone.
        let loose = FilterParams {
            min_feature_length: 3,
            max_internal_gap: 4,
            ..params
        };
        assert_eq!(
            streak_and_rescue(&f, &loose, &conv()),
            filter_iterated(&f, &loose)
        );
    }

    /// The rule written out point by point.
    fn direct(f: &FlatFrame, params: &FilterParams) -> Vec<bool> {
        let loose = filter_iterated(
            f,
            &FilterParams {
                min_feature_length: LENGTH,
                max_internal_gap: GAP,
                ..*params
            },
        );
        let strict = filter_iterated(f, params);
        (0..f.len())
            .map(|k| {
                strict[k]
                    || loose[k]
                        && CHARGES
                            .flat_map(|z| [(z, 1.0), (z, -1.0)])
                            .any(|(z, sign)| {
                                let mz = conv().convert(f.tof[k])
                                    + sign * ISOTOPE_SPACING / f64::from(z);
                                mz > 0.0 && {
                                    let t = conv().invert(mz).round() as i64;
                                    (0..f.len()).any(|j| {
                                        loose[j]
                                            && f.scan[j].abs_diff(f.scan[k]) <= SCAN_TOL
                                            && (i64::from(f.tof[j]) - t).abs() <= i64::from(TOF_TOL)
                                    })
                                }
                            })
            })
            .collect()
    }

    #[test]
    fn matches_the_direct_rule() {
        let mut seed = 7u64;
        let mut below = |n: u32| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as u32) % n
        };
        let mut rescued = 0;
        for _ in 0..40 {
            let mut p = Vec::new();
            for _ in 0..40 {
                let (t, s0, len) = (below(390_000), below(600), 2 + below(6));
                let z = f64::from(1 + below(4));
                let t2 = conv()
                    .invert(conv().convert(t) + ISOTOPE_SPACING / z)
                    .round() as u32;
                for s in s0..s0 + len {
                    p.push((s, t));
                    p.push((s + below(4), t2 + below(4)));
                }
            }
            // As decoded: by scan, one point per position.
            p.sort_unstable();
            p.dedup();
            let f = frame(&p);
            let params = FilterParams::default();
            let keep = streak_and_rescue(&f, &params, &conv());
            assert_eq!(keep, direct(&f, &params));
            let strict = filter_iterated(&f, &params);
            rescued += keep
                .iter()
                .zip(&strict)
                .filter(|(k, s)| **k && !**s)
                .count();
        }
        assert!(rescued > 100, "{rescued}");
    }
}
