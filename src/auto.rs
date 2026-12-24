//! Opt-in auto mode: choose the streak filter's `min_feature_length` and
//! `max_internal_gap` from the data, one setting per dataset.
//!
//! The estimator lives in [`dnoise_core::auto`] (no I/O). This module samples
//! and reads the MS1 frames of each run and applies the choice rule. It uses no
//! precursor table and no search result, so it runs the same on DDA and DIA.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use dnoise_core::auto::{Tally, gap_keep_masks, sample_ms1_where, sorted_by_tof, support_keys};
use rayon::prelude::*;

use crate::filter::filter_iterated;
use crate::frame::FlatFrame;
use crate::tsr::FrameReader;
use crate::{CropParams, DnoiseError, FilterParams, Result};

pub use dnoise_core::auto::{
    AUTO_GAPS, AUTO_LENGTHS, AutoChoice, DEFAULT_LIMIT, SettingEstimate, choose, grid,
};

/// Estimates for every grid setting on one run.
#[derive(Debug, Clone, serde::Serialize)]
#[non_exhaustive]
pub struct RunEstimate {
    /// Input `.d` folder.
    pub input: PathBuf,
    /// MS1 frames sampled.
    pub frames_sampled: usize,
    /// One entry per grid setting, in [`grid`] order.
    pub settings: Vec<SettingEstimate>,
}

/// The outcome of auto mode for one dataset (one or more runs).
#[derive(Debug, Clone, serde::Serialize)]
#[non_exhaustive]
pub struct AutoOutcome {
    /// Required percent of estimated real signal kept.
    pub limit: f64,
    /// The chosen setting (the defaults when `fallback` is set).
    pub choice: AutoChoice,
    /// Per-run estimates for the runs that could be estimated.
    pub runs: Vec<RunEstimate>,
    /// Runs that could not be estimated (unreadable, too few MS1 frames or no
    /// repeated signal).
    pub skipped: Vec<PathBuf>,
    /// True when no run could be estimated and the defaults were used.
    pub fallback: bool,
}

/// Estimate every grid setting on one run, sampling MS1 frames evenly, within
/// the retention-time bounds of `crop` if it has any. Nothing else of the run's
/// recipe enters: not the crop's m/z, mobility or intensity bounds, not the MS1
/// gates, not the halo filter. `Ok(None)` when the run (or the time range) is
/// too short or has no repeated MS1 signal.
pub fn estimate_run(
    input: &Path,
    base: &FilterParams,
    crop: Option<&CropParams>,
    cancel: Option<&AtomicBool>,
) -> Result<Option<RunEstimate>> {
    estimate(input, base, crop, None, false, cancel)
}

/// As [`estimate_run`], sampling the given MS1 positions (0-based positions in
/// the run's MS1 frame list) instead of the even spacing. For tests and checks
/// against other implementations.
pub fn estimate_run_at(
    input: &Path,
    base: &FilterParams,
    positions: &[usize],
) -> Result<Option<RunEstimate>> {
    estimate(input, base, None, Some(positions), false, None)
}

fn estimate(
    input: &Path,
    base: &FilterParams,
    crop: Option<&CropParams>,
    positions: Option<&[usize]>,
    default_only: bool,
    cancel: Option<&AtomicBool>,
) -> Result<Option<RunEstimate>> {
    let meta = crate::tdf::read_frame_meta(&input.join("analysis.tdf"))?;
    let ms1: Vec<usize> = (0..meta.len()).filter(|&j| meta[j].is_ms1()).collect();
    let times: Vec<f64> = ms1.iter().map(|&j| meta[j].rt).collect();
    let inside = |t: f64| crop.is_none_or(|c| c.contains_rt(t));
    let Some(mut s) = sample_ms1_where(&times, inside) else {
        return Ok(None);
    };
    if let Some(p) = positions {
        if p.iter().any(|&k| k < s.far || k + s.far >= ms1.len()) {
            return Err(DnoiseError::InvalidInput(
                "auto: sampled MS1 position too close to the run edge".into(),
            ));
        }
        s.positions = p.to_vec();
    }
    let reader = FrameReader::new(input).map_err(|e| DnoiseError::OpenFrames(e.to_string()))?;
    // Every part below starts by reading a frame, so this check covers them all.
    let read = |k: usize| -> Result<FlatFrame> {
        if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            return Err(DnoiseError::Cancelled);
        }
        let j = ms1[k];
        if meta[j].num_peaks == 0 {
            return Ok(FlatFrame {
                frame_id: meta[j].id,
                num_scans: meta[j].num_scans,
                scan: vec![],
                tof: vec![],
                intensity: vec![],
            });
        }
        reader
            .get(j)
            .map(|f| FlatFrame::from_frame(&f))
            .map_err(|e| DnoiseError::FrameRead {
                index: j,
                message: e.to_string(),
            })
    };
    let far = s.far;
    let tally = s
        .positions
        .par_iter()
        .map(|&k| -> Result<Tally> {
            // Four similar-sized parts per sampled frame (two support key
            // sets, two gaps of the grid), so idle threads can take parts of
            // frames still running.
            let support = |a: usize, b: usize| -> Result<Vec<u64>> {
                Ok(support_keys(&[&read(a)?, &read(b)?], base))
            };
            let ((nk, fk), main) = rayon::join(
                || rayon::join(|| support(k - 1, k + 1), || support(k - far, k + far)),
                || -> Result<(FlatFrame, Vec<Vec<bool>>)> {
                    let f = sorted_by_tof(&read(k)?);
                    if default_only {
                        let masks = grid()
                            .into_iter()
                            .map(|setting| {
                                let p = FilterParams {
                                    min_feature_length: setting.0,
                                    max_internal_gap: setting.1,
                                    ..*base
                                };
                                if is_default(setting) {
                                    filter_iterated(&f, &p)
                                } else {
                                    vec![false; f.len()]
                                }
                            })
                            .collect();
                        return Ok((f, masks));
                    }
                    let (m2, m4) = rayon::join(
                        || gap_keep_masks(&f, base, AUTO_GAPS[0]),
                        || gap_keep_masks(&f, base, AUTO_GAPS[1]),
                    );
                    Ok((f, m2.into_iter().chain(m4).collect()))
                },
            );
            let (f, masks) = main?;
            let mut t = Tally::default();
            t.add_masks(&f, &nk?, &fk?, &masks);
            Ok(t)
        })
        .try_reduce(Tally::default, |a, b| Ok(a.merge(&b)))?;
    Ok(tally.estimates().map(|settings| RunEstimate {
        input: input.to_path_buf(),
        frames_sampled: s.positions.len(),
        settings,
    }))
}

/// The default length and gap are called too harsh for a run when they keep less
/// than this estimated percent of its repeated MS1 signal.
///
/// Chosen on 30 runs, the same ones it was then checked on, so its error rate on
/// other runs is unknown. It flags 6 of them, all low-input, where the defaults keep
/// 72% or less of the signal at the run's precursor positions. The other 24 keep
/// 79% or more. The estimates lie close on both sides: 75.5 and 77.7.
pub const LOW_SIGNAL_ESTIMATE: f64 = 76.0;

/// A run with more raw points per MS1 frame than this (median over the middle half
/// of its MS1 frames) is not checked: the estimate is slow there, and no such run was
/// found to be too harsh for the defaults.
///
/// Chosen after seeing the 30 runs of [`LOW_SIGNAL_ESTIMATE`]. The densest one flagged
/// there has about 137,000, and the 13 runs this skips have 285,603 or more. Untested on
/// other runs: a dense file that the defaults do suit badly gets no warning.
pub const DENSE_MS1_POINTS: u64 = 270_000;

/// How the default length and gap fit one run. Informs only: no setting and no
/// output point depends on it.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
#[serde(untagged)]
#[non_exhaustive]
pub enum SignalCheck {
    /// The run was estimated.
    #[non_exhaustive]
    Estimated {
        /// Estimated percent of the repeated MS1 signal the default setting keeps.
        default_estimate: f64,
        /// True below [`LOW_SIGNAL_ESTIMATE`].
        low: bool,
        /// The length and gap auto mode would pick at its default limit. Worked out
        /// only when `low`.
        #[serde(skip_serializing_if = "Option::is_none")]
        auto_choice: Option<AutoChoice>,
    },
    /// The run has more points than [`DENSE_MS1_POINTS`] and was not estimated.
    #[non_exhaustive]
    Skipped {
        /// Why.
        skipped: &'static str,
        /// Median raw points per MS1 frame.
        median_ms1_points: u64,
    },
}

impl SignalCheck {
    /// Check one run, with the sampling of [`estimate_run`]. `Ok(None)` when it cannot
    /// be estimated. The default alone is judged first, the other settings only when
    /// it is too harsh, which saves time on every run it suits.
    pub fn run(
        input: &Path,
        base: &FilterParams,
        crop: Option<&CropParams>,
        cancel: Option<&AtomicBool>,
    ) -> Result<Option<Self>> {
        let meta = crate::tdf::read_frame_meta(&input.join("analysis.tdf"))?;
        if let Some(median) = median_ms1_points(&meta, crop).filter(|&m| m > DENSE_MS1_POINTS) {
            return Ok(Some(Self::Skipped {
                skipped: "dense file",
                median_ms1_points: median,
            }));
        }
        let judged = estimate(input, base, crop, None, true, cancel)?;
        let of_default = judged.and_then(|run| {
            run.settings
                .into_iter()
                .find(|e| is_default((e.min_feature_length, e.max_internal_gap)))
        });
        let Some(default_estimate) = of_default.map(|e| e.estimate) else {
            return Ok(None);
        };
        let low = default_estimate < LOW_SIGNAL_ESTIMATE;
        let auto_choice = if low {
            estimate_run(input, base, crop, cancel)?
                .and_then(|run| choose(&[run.settings], DEFAULT_LIMIT))
        } else {
            None
        };
        Ok(Some(Self::Estimated {
            default_estimate,
            low,
            auto_choice,
        }))
    }

    /// The setting auto mode would pick, when the defaults are too harsh.
    pub fn auto_choice(&self) -> Option<AutoChoice> {
        match self {
            Self::Estimated { auto_choice, .. } => *auto_choice,
            Self::Skipped { .. } => None,
        }
    }

    /// The warning for the user, if the defaults are too harsh for the run.
    pub fn warning(&self) -> Option<String> {
        let Self::Estimated {
            default_estimate,
            low: true,
            auto_choice,
        } = self
        else {
            return None;
        };
        let mut text = format!(
            "the default settings would keep only about {default_estimate:.0}% of this file's \
             repeated MS1 signal. This often happens with low-input samples. Try --auto"
        );
        if let Some(c) = auto_choice {
            text += &format!(
                " (it would pick length {}, gap {})",
                c.min_feature_length, c.max_internal_gap
            );
        }
        Some(text + ".")
    }
}

/// Median raw points of the MS1 frames in the middle half of the run, inside the
/// retention-time bounds of `crop` if it has any. Empty frames do not count.
fn median_ms1_points(meta: &[dnoise_core::FrameMeta], crop: Option<&CropParams>) -> Option<u64> {
    let points: Vec<u64> = meta
        .iter()
        .filter(|m| m.is_ms1() && m.num_peaks > 0 && crop.is_none_or(|c| c.contains_rt(m.rt)))
        .map(|m| m.num_peaks)
        .collect();
    let n = points.len();
    let mut middle = points[n / 4..(3 * n / 4).max(n.min(1))].to_vec();
    middle.sort_unstable();
    middle.get(middle.len() / 2).copied()
}

fn is_default((length, gap): (usize, usize)) -> bool {
    let d = AutoChoice::default();
    length == d.min_feature_length && gap == d.max_internal_gap
}

/// Choose one setting for all `inputs`, estimating input `i` with `estimate(i)`.
/// Runs that cannot be read or estimated are skipped with a warning; if none can
/// be estimated, the defaults are used.
#[cfg(feature = "config")]
pub(crate) fn choose_for(
    inputs: &[&Path],
    limit: f64,
    mut estimate: impl FnMut(usize) -> Result<Option<RunEstimate>>,
) -> Result<AutoOutcome> {
    if !(limit > 0.0 && limit <= 100.0) {
        return Err(DnoiseError::InvalidInput(format!(
            "auto_limit must be in (0, 100], got {limit}"
        )));
    }
    let mut runs = Vec::new();
    let mut skipped = Vec::new();
    for (i, input) in inputs.iter().enumerate() {
        tracing::info!(input = %input.display(), "auto: estimating");
        let estimate = match estimate(i) {
            Err(DnoiseError::Cancelled) => return Err(DnoiseError::Cancelled),
            Err(e) => {
                tracing::warn!(input = %input.display(), "auto: run not estimated: {e}");
                skipped.push(input.to_path_buf());
                continue;
            }
            Ok(estimate) => estimate,
        };
        match estimate {
            Some(r) => {
                for e in &r.settings {
                    tracing::info!(
                        input = %input.display(),
                        min_feature_length = e.min_feature_length,
                        max_internal_gap = e.max_internal_gap,
                        kept_pct = format!("{:.1}", e.kept_pct),
                        estimate = format!("{:.1}", e.estimate),
                        "auto: estimate"
                    );
                }
                runs.push(r);
            }
            None => {
                tracing::warn!(
                    input = %input.display(),
                    "auto: too few MS1 frames (inside the RT crop, if any) or no repeated MS1 signal; \
                     run not estimated"
                );
                skipped.push(input.to_path_buf());
            }
        }
    }
    let per_run: Vec<Vec<SettingEstimate>> = runs.iter().map(|r| r.settings.clone()).collect();
    let (choice, fallback) = match choose(&per_run, limit) {
        Some(c) => (c, false),
        None => {
            let d = AutoChoice::default();
            tracing::warn!(
                min_feature_length = d.min_feature_length,
                max_internal_gap = d.max_internal_gap,
                "auto: no run could be estimated; using the default setting"
            );
            (d, true)
        }
    };
    if !fallback && !choice.met_limit {
        tracing::warn!(
            limit,
            "auto: no setting reaches the limit in every run; taking the highest worst-run estimate"
        );
    }
    tracing::info!(
        min_feature_length = choice.min_feature_length,
        max_internal_gap = choice.max_internal_gap,
        limit,
        runs = runs.len(),
        "auto: chosen setting (reproduce with --min-feature-length {} --max-internal-gap {})",
        choice.min_feature_length,
        choice.max_internal_gap
    );
    Ok(AutoOutcome {
        limit,
        choice,
        runs,
        skipped,
        fallback,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_median_covers_the_middle_half_inside_the_crop() {
        // Frame i at i minutes with i thousand points, every third one MS/MS.
        let meta: Vec<dnoise_core::FrameMeta> = (0..120)
            .map(|i| dnoise_core::FrameMeta {
                id: i + 1,
                num_scans: 100,
                num_peaks: 1000 * i as u64,
                ms_ms_type: if i % 3 == 0 { 8 } else { 0 },
                rt: 60.0 * i as f64,
            })
            .collect();
        let median = |crop: Option<&CropParams>| median_ms1_points(&meta, crop);
        assert_eq!(median(None), Some(61_000));
        let crop = CropParams {
            rt_min: Some(80.0),
            rt_max: Some(100.0),
            ..Default::default()
        };
        assert_eq!(median(Some(&crop)), Some(89_000));
        assert_eq!(median_ms1_points(&meta[1..2], None), Some(1000));
        assert_eq!(median_ms1_points(&meta[..1], None), None);
        assert_eq!(median_ms1_points(&[], None), None);
    }
}
