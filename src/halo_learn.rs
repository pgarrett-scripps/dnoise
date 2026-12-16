//! Run-side learning for the experimental learned halo
//! ([`dnoise_core::halo_learned`]): pick frame pairs from the run and learn its
//! profile, or load a saved one.
//!
//! Pairs: `A` from the MS1 frames in the middle half of the run (by MS1 frame
//! order), evenly spread, skipping every fifth MS1 frame (the frames the
//! experiment driver scores on, so learning and those scores stay disjoint),
//! and `B` the first such MS1 frame at least 30 s after `A`.

use crate::error::{DnoiseError, Result};
use crate::tsr::FrameReader;
use dnoise_core::FlatFrame;
use dnoise_core::convert::Tof2MzConverter;
use dnoise_core::halo_learned::{self, HaloProfile, LearnParams};
use dnoise_core::params::HaloLearnedParams;
use dnoise_core::windows::FrameMeta;
use rayon::prelude::*;

/// Every `SCORE_EVERY`-th MS1 frame is left out of learning.
pub const SCORE_EVERY: usize = 5;

/// `(A, B)` positions in `meta` for learning.
pub fn select_pairs(meta: &[FrameMeta], pairs: usize) -> Vec<(usize, usize)> {
    let ms1: Vec<usize> = (0..meta.len()).filter(|&i| meta[i].is_ms1()).collect();
    let usable = |k: usize| !k.is_multiple_of(SCORE_EVERY);
    let (lo, hi) = (ms1.len() / 4, 3 * ms1.len() / 4);
    let cand: Vec<usize> = (lo..hi).filter(|&k| usable(k)).collect();
    let n = pairs.min(cand.len());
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

/// The run's profile: loaded from `p.profile`, or learned from its own frames.
pub fn profile(
    reader: &FrameReader,
    meta: &[FrameMeta],
    tof2mz: &Tof2MzConverter,
    p: &HaloLearnedParams,
) -> Result<HaloProfile> {
    let mut prof = match &p.profile {
        Some(path) => {
            let text = std::fs::read(path)?;
            serde_json::from_slice(&text).map_err(|e| {
                DnoiseError::InvalidInput(format!("halo profile {}: {e}", path.display()))
            })?
        }
        None => {
            let frames: Vec<(FlatFrame, FlatFrame)> = select_pairs(meta, p.pairs)
                .par_iter()
                .map(|&(a, b)| -> Result<_> {
                    let fa = reader
                        .get(a)
                        .map_err(|e| DnoiseError::OpenFrames(e.to_string()))?;
                    let fb = reader
                        .get(b)
                        .map_err(|e| DnoiseError::OpenFrames(e.to_string()))?;
                    Ok((FlatFrame::from_frame(&fa), FlatFrame::from_frame(&fb)))
                })
                .collect::<Result<_>>()?;
            let lp = LearnParams {
                iso_tol: p.iso_tol,
                ..LearnParams::default()
            };
            halo_learned::learn(&frames, tof2mz, &lp)
        }
    };
    if p.scale != 1.0 {
        prof.scale(p.scale);
    }
    Ok(prof)
}
