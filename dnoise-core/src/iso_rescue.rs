//! **Experimental** MS1 isotope rescue for the streak filter, off by default
//! ([`crate::Stages::iso_rescue`]).
//!
//! In low-input runs many real precursors leave MS1 streaks shorter than the
//! default `min_feature_length`, and lowering that length for every point keeps
//! noise as well. This stage keeps the streak filter's survivors plus the weak
//! points, those that survive only a looser streak setting ([`LENGTH`], [`GAP`]),
//! that have isotope partners: other loose survivors at multiples of
//! `1.00336 / z` for a charge in [`CHARGES`], within [`SCAN_TOL`] scans and
//! [`TOF_TOL`] TOF indices.
//!
//! **How many partners.** On a sparse run one partner is evidence enough. On a
//! dense run a partner often sits there by chance. [`Partners::measure`] counts
//! both on a few frames ([`sample_frames`]): the weak points with a partner at the
//! isotope spacing, and at spacings no isotope has ([`FALSE_SHIFTS`]). When the
//! false matches exceed [`MAX_FALSE_SHARE`] of the real ones, the run uses
//! [`Rule::TwoPartners`], else [`Rule::OnePartner`].
//!
//! It adds nothing when the streak filter already runs at the loose setting or a
//! looser one. m/z comes from the linear acquisition-range map
//! ([`Tof2MzConverter`]), which is accurate to well under the TOF tolerance over
//! one isotope spacing.

use crate::convert::{ConvertableDomain, Tof2MzConverter};
use crate::frame::FlatFrame;
use crate::kernel::{Scratch, in_tof_order, iterated_sorted, key, near_sweep};
use crate::params::FilterParams;
use crate::windows::FrameMeta;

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
/// Added to the isotope spacing (Th) to count chance matches.
pub const FALSE_SHIFTS: [f64; 4] = [0.07, -0.07, 0.11, -0.11];
/// Largest share of false to real matches at which one partner is enough.
pub const MAX_FALSE_SHARE: f64 = 0.05;
/// MS1 frames the matches are counted on.
const SAMPLE_FRAMES: usize = 16;

/// What a weak point needs to be kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Rule {
    /// One partner, one isotope spacing above or below.
    OnePartner,
    /// Two partners that form three isotope positions in a row with the point, at
    /// one charge, at least one of them kept by the streak filter itself.
    TwoPartners,
}

/// Weak points with a partner at the isotope spacing and at false spacings.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Partners {
    /// Weak points looked at.
    pub weak: u64,
    /// Those with a partner at the isotope spacing.
    pub real: u64,
    /// Those with a partner at a false spacing, summed over [`FALSE_SHIFTS`].
    pub fake: u64,
}

impl Partners {
    /// Count on raw MS1 frame `frame`. `gate` clears the points outside the run's
    /// MS1 gates from a mask of the frame's points.
    pub(crate) fn measure(
        frame: &FlatFrame,
        params: &FilterParams,
        tof2mz: &Tof2MzConverter,
        gate: impl Fn(&FlatFrame, &mut [bool]),
    ) -> Self {
        let mut out = Self::default();
        in_tof_order(frame, |f| {
            let mut scratch = Scratch::default();
            let full = iterated_sorted(f, params, &mut scratch);
            let mut loose = iterated_sorted(f, &loose(params), &mut scratch);
            let partners = keys(f, &loose);
            gate(f, &mut loose);
            let weak: Vec<usize> = (0..f.len()).filter(|&k| loose[k] && !full[k]).collect();
            let matched = |shift: f64| {
                let mut any = vec![false; weak.len()];
                for z in CHARGES {
                    for n in [1, -1] {
                        let hits = at_isotope(f, &weak, &partners, tof2mz, z, n, shift);
                        any.iter_mut().zip(hits).for_each(|(a, h)| *a |= h);
                    }
                }
                any.into_iter().filter(|&a| a).count() as u64
            };
            out.weak = weak.len() as u64;
            out.real = matched(0.0);
            out.fake = FALSE_SHIFTS.map(matched).iter().sum();
            // `in_tof_order` maps a value per point back; none is needed.
            vec![false; f.len()]
        });
        out
    }

    /// Add the counts of another frame.
    pub fn merge(self, other: Self) -> Self {
        Self {
            weak: self.weak + other.weak,
            real: self.real + other.real,
            fake: self.fake + other.fake,
        }
    }

    /// Share of the weak points with a partner at the isotope spacing.
    pub fn real_share(&self) -> f64 {
        self.real as f64 / self.weak.max(1) as f64
    }

    /// Share of the weak points with a partner at a false spacing (mean over
    /// [`FALSE_SHIFTS`]).
    pub fn false_share(&self) -> f64 {
        self.fake as f64 / FALSE_SHIFTS.len() as f64 / self.weak.max(1) as f64
    }

    /// The rule for this run.
    pub fn rule(&self) -> Rule {
        if self.false_share() <= MAX_FALSE_SHARE * self.real_share() {
            Rule::OnePartner
        } else {
            Rule::TwoPartners
        }
    }
}

/// MS1 frames to count partners on, spread evenly over the run, as indices into
/// its frame metadata.
pub fn sample_frames(meta: &[FrameMeta]) -> Vec<usize> {
    let ms1: Vec<usize> = (0..meta.len())
        .filter(|&i| meta[i].is_ms1() && meta[i].num_peaks > 0)
        .collect();
    let n = SAMPLE_FRAMES.min(ms1.len());
    (0..n)
        .map(|j| ms1[(2 * j + 1) * ms1.len() / (2 * n)])
        .collect()
}

fn loose(params: &FilterParams) -> FilterParams {
    FilterParams {
        min_feature_length: LENGTH,
        max_internal_gap: GAP,
        ..*params
    }
}

/// The streak filter's mask for `frame`, widened by the rescue.
pub(crate) fn streak_and_rescue(
    frame: &FlatFrame,
    params: &FilterParams,
    tof2mz: &Tof2MzConverter,
    rule: Rule,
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
        let loose = iterated_sorted(f, &loose(params), &mut scratch);
        match rule {
            Rule::OnePartner => one_partner(f, &loose, tof2mz, &mut keep),
            Rule::TwoPartners => two_partners(f, &loose, tof2mz, &mut keep),
        }
        keep
    })
}

/// Sorted positions of the points `mask` holds. `f` is sorted by (TOF, scan).
fn keys(f: &FlatFrame, mask: &[bool]) -> Vec<u64> {
    let mut keys: Vec<u64> = (0..f.len())
        .filter(|&k| mask[k])
        .map(|k| key(f.scan[k], f.tof[k]))
        .collect();
    keys.dedup();
    keys
}

/// For each of `points` (ascending): is any of `partners` at `n` isotope spacings
/// of charge `z` from it, with `shift` Th added to the spacing?
fn at_isotope(
    f: &FlatFrame,
    points: &[usize],
    partners: &[u64],
    tof2mz: &Tof2MzConverter,
    z: u8,
    n: i32,
    shift: f64,
) -> Vec<bool> {
    let offset = f64::from(n) * (ISOTOPE_SPACING / f64::from(z) + shift);
    // Both conversions are monotone, so the targets stay in TOF order.
    let mut last = (u32::MAX, -1);
    let targets = points.iter().map(|&k| {
        if last.0 != f.tof[k] {
            let mz = tof2mz.convert(f.tof[k]) + offset;
            let tof = if mz > 0.0 {
                tof2mz.invert(mz).round() as i64
            } else {
                -1
            };
            last = (f.tof[k], tof);
        }
        (f.scan[k], last.1)
    });
    near_sweep(targets, partners, SCAN_TOL, TOF_TOL)
}

fn one_partner(f: &FlatFrame, loose: &[bool], tof2mz: &Tof2MzConverter, keep: &mut [bool]) {
    let partners = keys(f, loose);
    for z in CHARGES {
        for n in [1, -1] {
            let open: Vec<usize> = (0..f.len()).filter(|&k| loose[k] && !keep[k]).collect();
            let hits = at_isotope(f, &open, &partners, tof2mz, z, n, 0.0);
            for (&k, hit) in open.iter().zip(hits) {
                keep[k] |= hit;
            }
        }
    }
}

fn two_partners(f: &FlatFrame, loose: &[bool], tof2mz: &Tof2MzConverter, keep: &mut [bool]) {
    let (partners, full) = (keys(f, loose), keys(f, keep));
    for z in CHARGES {
        let open: Vec<usize> = (0..f.len()).filter(|&k| loose[k] && !keep[k]).collect();
        let at = [-2, -1, 1, 2].map(|n| {
            let any = at_isotope(f, &open, &partners, tof2mz, z, n, 0.0);
            let full = at_isotope(f, &open, &full, tof2mz, z, n, 0.0);
            (any, full)
        });
        for (i, &k) in open.iter().enumerate() {
            keep[k] = at
                .windows(2)
                .any(|w| w[0].0[i] && w[1].0[i] && (w[0].1[i] || w[1].1[i]));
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
        let keep = streak_and_rescue(&f, &params, &conv(), Rule::OnePartner);
        assert_eq!(keep, [[true; 6].as_slice(), &[false; 3]].concat());
        // Already at the loose setting: the filter alone.
        let loose = FilterParams {
            min_feature_length: 3,
            max_internal_gap: 4,
            ..params
        };
        assert_eq!(
            streak_and_rescue(&f, &loose, &conv(), Rule::OnePartner),
            filter_iterated(&f, &loose)
        );
    }

    /// The rules written out point by point.
    fn direct(f: &FlatFrame, params: &FilterParams, rule: Rule) -> Vec<bool> {
        let loose = filter_iterated(f, &loose(params));
        let strict = filter_iterated(f, params);
        let at = |k: usize, mask: &[bool], z: u8, n: i32| {
            let mz = conv().convert(f.tof[k]) + f64::from(n) * (ISOTOPE_SPACING / f64::from(z));
            let t = conv().invert(mz.max(0.0)).round() as i64;
            mz > 0.0
                && (0..f.len()).any(|j| {
                    mask[j]
                        && f.scan[j].abs_diff(f.scan[k]) <= SCAN_TOL
                        && (i64::from(f.tof[j]) - t).abs() <= i64::from(TOF_TOL)
                })
        };
        let rescued = |k: usize| match rule {
            Rule::OnePartner => CHARGES
                .into_iter()
                .any(|z| at(k, &loose, z, 1) || at(k, &loose, z, -1)),
            Rule::TwoPartners => CHARGES.into_iter().any(|z| {
                [(-2, -1), (-1, 1), (1, 2)].iter().any(|&(a, b)| {
                    at(k, &loose, z, a)
                        && at(k, &loose, z, b)
                        && (at(k, &strict, z, a) || at(k, &strict, z, b))
                })
            }),
        };
        (0..f.len())
            .map(|k| strict[k] || loose[k] && rescued(k))
            .collect()
    }

    #[test]
    fn match_the_direct_rules() {
        let mut seed = 7u64;
        let mut below = |n: u32| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as u32) % n
        };
        let mut rescued = [0, 0];
        for _ in 0..40 {
            let mut p = Vec::new();
            for _ in 0..30 {
                let (t, s0, len) = (below(390_000), below(600), 2 + below(6));
                let z = f64::from(1 + below(4));
                for n in 0..1 + below(4) {
                    let mz = conv().convert(t) + f64::from(n) * ISOTOPE_SPACING / z;
                    let t2 = conv().invert(mz).round() as u32 + below(4);
                    let len = if below(3) == 0 { 7 } else { len };
                    p.extend((s0..s0 + len).map(|s| (s + below(2), t2)));
                }
            }
            // As decoded: by scan, one point per position.
            p.sort_unstable();
            p.dedup();
            let f = frame(&p);
            let params = FilterParams::default();
            let strict = filter_iterated(&f, &params);
            for (n, rule) in [Rule::OnePartner, Rule::TwoPartners]
                .into_iter()
                .enumerate()
            {
                let keep = streak_and_rescue(&f, &params, &conv(), rule);
                assert_eq!(keep, direct(&f, &params, rule), "{rule:?}");
                rescued[n] += keep
                    .iter()
                    .zip(&strict)
                    .filter(|(k, s)| **k && !**s)
                    .count();
            }
        }
        assert!(rescued[1] > 100 && rescued[0] > rescued[1], "{rescued:?}");
    }

    /// A sparse frame of isotope pairs needs one partner. Unrelated streaks packed
    /// so densely that any spacing finds one need two.
    #[test]
    fn the_rule_follows_the_false_matches() {
        let params = FilterParams::default();
        let measure =
            |points: &[(u32, u32)]| Partners::measure(&frame(points), &params, &conv(), |_, _| {});
        let sparse: Vec<_> = (0..20u32)
            .flat_map(|n| {
                let mono = 100_000 + 10_000 * n;
                let mz = conv().convert(mono) + ISOTOPE_SPACING / 2.0;
                [mono, conv().invert(mz).round() as u32]
            })
            .flat_map(|t| (100..103).map(move |s| (s, t)))
            .collect();
        let m = measure(&sparse);
        assert_eq!((m.weak, m.real, m.fake), (120, 120, 0));
        assert_eq!(m.rule(), Rule::OnePartner);

        let dense: Vec<_> = (0..500u32)
            .flat_map(|n| (100..103).map(move |s| (s, 150_000 + 11 * n)))
            .collect();
        let m = measure(&dense);
        assert!(m.false_share() > 0.2, "{m:?}");
        assert_eq!(m.rule(), Rule::TwoPartners);
        // Points outside the gate do not count.
        let m = Partners::measure(&frame(&dense), &params, &conv(), |_, k| k.fill(false));
        assert_eq!(m, Partners::default());
        assert_eq!(m.rule(), Rule::OnePartner);
    }
}
