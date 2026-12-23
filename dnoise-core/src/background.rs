//! **Experimental** constant-background filter for MS1, off by default
//! ([`crate::Stages::constant_background`]).
//!
//! A peptide elutes for seconds; a contaminant or an electronic line stays at one
//! (scan, TOF) position for minutes. A point that survived the other MS1 stages
//! is dropped when its position, within [`SCAN_TOL`] scans and [`TOF_TOL`] TOF
//! indices, is occupied in all [`REFERENCES`] reference frames.
//!
//! **References.** For a frame at time `t` they are the MS1 frames nearest to
//! `t - 2d`, `t - d`, `t + d` and `t + 2d`, with the step `d` at 2 min. Near a run
//! edge, the times that fall outside the run are replaced by the next multiples
//! of `d` on the other side (up to `5d`). `d` needs a run of `8d`, so that four
//! such times always exist: a run with less than 16 min of MS1 uses an eighth of
//! its span instead. Below a step of 30 s a reference could still show the same
//! peptide, so on a run shorter than 4 min the filter does not run at all. A frame
//! without four references (a gap in the acquisition) keeps all its points.
//!
//! **What occupies a reference** is a point that survives the same MS1 stages
//! there. Reference frames are shared: at most [`MAX_REFERENCE_FRAMES`], spread
//! evenly at a quarter step or wider, are filtered once per run and held as
//! sorted positions, which bounds memory and work whatever the run length.

use crate::frame::FlatFrame;
use crate::kernel::{near_sweep, subset, tof_order};
use crate::windows::FrameMeta;

/// Scan tolerance of the position match.
pub const SCAN_TOL: u32 = 3;
/// TOF-index tolerance of the position match.
pub const TOF_TOL: u32 = 2;
/// Reference frames a position must be occupied in.
pub const REFERENCES: usize = 4;
/// Step between references in seconds, on a run long enough for it.
pub const STEP_SECONDS: f64 = 120.0;
/// Shortest step; a run that needs a shorter one is not filtered.
pub const MIN_STEP_SECONDS: f64 = 30.0;
/// Most reference frames held for a run.
pub const MAX_REFERENCE_FRAMES: usize = 256;

/// Which frames of a run serve as references. Read them, turn each into
/// positions with [`crate::Denoiser::background_positions`], and hand the result
/// to [`crate::Denoiser::set_background`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ReferencePlan {
    /// Indices into the run's frame metadata, ascending.
    pub frames: Vec<usize>,
    /// Step between references in seconds.
    pub step: f64,
    times: Vec<f64>,
    span: (f64, f64),
}

/// Choose the reference frames of a run, or `None` when its MS1 frames cover too
/// little time.
pub fn plan(meta: &[FrameMeta]) -> Option<ReferencePlan> {
    let ms1: Vec<usize> = (0..meta.len()).filter(|&i| meta[i].is_ms1()).collect();
    let t0 = meta[*ms1.first()?].rt;
    let t1 = meta[*ms1.last()?].rt;
    let step = STEP_SECONDS.min((t1 - t0) / 8.0);
    if step.is_nan() || step < MIN_STEP_SECONDS {
        return None;
    }
    let spacing = (step / 4.0).max((t1 - t0) / (MAX_REFERENCE_FRAMES - 1) as f64);
    let mut frames: Vec<usize> = Vec::new();
    let mut at = 0;
    for j in 0..MAX_REFERENCE_FRAMES {
        let t = t0 + j as f64 * spacing;
        if t > t1 {
            break;
        }
        while at + 1 < ms1.len() && (meta[ms1[at + 1]].rt - t).abs() <= (meta[ms1[at]].rt - t).abs()
        {
            at += 1;
        }
        if frames.last() != Some(&ms1[at]) {
            frames.push(ms1[at]);
        }
    }
    let times = frames.iter().map(|&i| meta[i].rt).collect();
    Some(ReferencePlan {
        frames,
        step,
        times,
        span: (t0, t1),
    })
}

/// The reference frames of a run with the positions occupied in each.
#[derive(Debug, Clone)]
pub struct ConstantBackground {
    plan: ReferencePlan,
    positions: Vec<Vec<u64>>,
}

impl ConstantBackground {
    /// `positions[k]` belongs to `plan.frames[k]`.
    pub fn new(plan: ReferencePlan, positions: Vec<Vec<u64>>) -> Self {
        assert_eq!(plan.frames.len(), positions.len(), "one list per reference");
        Self { plan, positions }
    }

    /// The references of a frame at time `t`, or `None` when it lacks some.
    fn references(&self, t: f64) -> Option<[usize; REFERENCES]> {
        let ReferencePlan {
            step, times, span, ..
        } = &self.plan;
        let mut found = [usize::MAX; REFERENCES];
        let mut n = 0;
        for k in [-1, 1, -2, 2, -3, 3, -4, 4, -5, 5] {
            let target = t + f64::from(k) * step;
            if target < span.0 || target > span.1 {
                continue;
            }
            let after = times.partition_point(|&x| x < target);
            let nearest = [after.checked_sub(1), Some(after)]
                .into_iter()
                .flatten()
                .filter(|&j| j < times.len())
                .min_by(|&a, &b| {
                    (times[a] - target)
                        .abs()
                        .total_cmp(&(times[b] - target).abs())
                })?;
            // An acquisition gap: no frame stands for this time.
            if (times[nearest] - target).abs() >= step / 2.0 {
                return None;
            }
            found[n] = nearest;
            n += 1;
            if n == REFERENCES {
                return Some(found);
            }
        }
        None
    }

    /// Whether a frame at time `t` has all its references.
    pub fn covers(&self, t: f64) -> bool {
        self.references(t).is_some()
    }

    /// Clear `keep` for the kept points of a frame at time `t` whose position is
    /// occupied in every reference. Without all references nothing changes.
    pub(crate) fn apply(&self, frame: &FlatFrame, t: f64, keep: &mut [bool]) {
        let Some(references) = self.references(t) else {
            return;
        };
        let kept: Vec<usize> = (0..frame.len()).filter(|&i| keep[i]).collect();
        let sub = subset(frame, &kept);
        let mut constant = tof_order(&sub);
        for r in references {
            let targets = constant
                .iter()
                .map(|&j| (sub.scan[j], i64::from(sub.tof[j])));
            let hits = near_sweep(targets, &self.positions[r], SCAN_TOL, TOF_TOL);
            let mut hit = hits.into_iter();
            constant.retain(|_| hit.next() == Some(true));
        }
        for j in constant {
            keep[kept[j]] = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kernel::key;

    /// One MS1 frame every `cycle` seconds, `n` of them, from 100 s on.
    fn run(n: usize, cycle: f64) -> Vec<FrameMeta> {
        (0..n)
            .map(|i| FrameMeta {
                id: i + 1,
                num_scans: 100,
                num_peaks: 1,
                ms_ms_type: 0,
                rt: 100.0 + i as f64 * cycle,
            })
            .collect()
    }

    fn background(meta: &[FrameMeta], occupied: impl Fn(f64) -> Vec<u64>) -> ConstantBackground {
        let plan = plan(meta).unwrap();
        let positions = plan.times.iter().map(|&t| occupied(t)).collect();
        ConstantBackground::new(plan, positions)
    }

    /// Reference times of a frame at `t`, relative to it.
    fn offsets(b: &ConstantBackground, t: f64) -> Vec<i64> {
        let r = b.references(t).unwrap();
        r.iter()
            .map(|&j| (b.plan.times[j] - t).round() as i64)
            .collect()
    }

    #[test]
    fn long_runs_use_two_and_four_minutes_and_edges_look_the_other_way() {
        let meta = run(3601, 1.0);
        let b = background(&meta, |_| vec![]);
        assert_eq!(b.plan.step, 120.0);
        assert_eq!(b.plan.frames.len(), 121);
        assert_eq!(offsets(&b, 1900.0), [-120, 120, -240, 240]);
        assert_eq!(offsets(&b, 100.0), [120, 240, 360, 480]);
        assert_eq!(offsets(&b, 3700.0), [-120, -240, -360, -480]);
        assert_eq!(offsets(&b, 220.0), [-120, 120, 240, 360]);
    }

    #[test]
    fn short_runs_scale_the_step_and_very_short_ones_are_refused() {
        let b = background(&run(401, 1.0), |_| vec![]);
        assert_eq!(b.plan.step, 50.0);
        assert!((0..=400).all(|i| b.covers(100.0 + f64::from(i))));
        assert_eq!(plan(&run(239, 1.0)), None);
        assert_eq!(plan(&run(1, 1.0)), None);
        assert_eq!(plan(&[]), None);
    }

    #[test]
    fn reference_frames_are_bounded() {
        let p = plan(&run(20_000, 1.0)).unwrap();
        assert!(p.frames.len() <= MAX_REFERENCE_FRAMES, "{}", p.frames.len());
        let b = ConstantBackground::new(p.clone(), vec![vec![]; p.frames.len()]);
        assert!((0..20_000).all(|i| b.covers(100.0 + f64::from(i))));
    }

    #[test]
    fn drops_only_positions_occupied_in_every_reference() {
        let meta = run(3601, 1.0);
        let frame = FlatFrame {
            frame_id: 1,
            num_scans: 100,
            scan: vec![50, 50, 50, 50, 50],
            tof: vec![1000, 2000, 3000, 4000, 5000],
            intensity: vec![9; 5],
        };
        // 1000: always there, at the edge of the tolerance. 2000: one scan too
        // far. 3000: one TOF index too far. 4000: only until 2100 s.
        let b = background(&meta, |t| {
            let mut k = vec![key(53, 1002), key(54, 2000), key(50, 3003)];
            if t < 2100.0 {
                k.push(key(50, 4000));
            }
            k.push(key(50, 5000));
            k
        });
        let mut keep = vec![true, true, true, true, false];
        b.apply(&frame, 1900.0, &mut keep);
        assert_eq!(keep, [false, true, true, true, false]);
        // 4000 is there in all four references of an earlier frame.
        let mut keep = vec![true; 5];
        b.apply(&frame, 1000.0, &mut keep);
        assert_eq!(keep, [false, true, true, false, false]);
    }

    /// Missing references keep points, never remove them.
    #[test]
    fn a_gap_in_the_run_keeps_every_point() {
        let mut meta = run(1801, 1.0);
        // No MS1 between 900 s and 1500 s.
        meta.retain(|m| m.rt < 900.0 || m.rt > 1500.0);
        let b = background(&meta, |_| vec![key(50, 1000)]);
        let frame = FlatFrame {
            frame_id: 1,
            num_scans: 100,
            scan: vec![50],
            tof: vec![1000],
            intensity: vec![9],
        };
        assert!(!b.covers(850.0));
        let mut keep = vec![true];
        b.apply(&frame, 850.0, &mut keep);
        assert_eq!(keep, [true]);
        assert!(b.covers(400.0));
        b.apply(&frame, 400.0, &mut keep);
        assert_eq!(keep, [false]);
    }
}
