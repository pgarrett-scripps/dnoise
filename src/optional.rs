//! What the experimental optional MS1 filters need from the whole run, read
//! before the frames are processed: the m/z map (isotope rescue), a learned halo
//! profile, and the reference frames of the constant-background filter.
//!
//! Frames are read in parallel and dropped as soon as they are used, so at most
//! two decoded frames per thread are held at a time.

use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use dnoise_core::background::{self, ConstantBackground, MIN_STEP_SECONDS};
use dnoise_core::halo_learned::{HaloLearner, MIN_PARENTS, select_pairs};
use rayon::prelude::*;
use tracing::{info, warn};

use crate::frame::FlatFrame;
use crate::tsr::{FrameReader, MetadataReader};
use crate::{Denoiser, DnoiseError, Result};

/// What the filters found, for the run record. A field is `None` when its filter
/// is off.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Prepared {
    /// Parent ions the learned halo profile was made of.
    pub halo_learned_parents: Option<u64>,
    /// Step between constant-background references in seconds; 0 when the run is
    /// too short for the filter.
    pub background_step_seconds: Option<f64>,
    /// MS1 frames the constant-background filter left alone because they lack
    /// references.
    pub background_frames_without_references: Option<usize>,
}

/// Prepare every optional filter `denoiser` has switched on. Call it after the
/// gates are attached: the background references pass through them.
pub(crate) fn prepare(
    denoiser: &mut Denoiser,
    reader: &FrameReader,
    in_tdf: &Path,
    cancel: Option<&AtomicBool>,
) -> Result<Prepared> {
    let mut out = Prepared::default();
    let stages = *denoiser.stages();
    let mut tof2mz = None;
    if stages.iso_rescue || stages.halo_learned {
        let md = MetadataReader::new(in_tdf).map_err(|e| DnoiseError::Metadata(e.to_string()))?;
        tof2mz = Some(md.mz_converter);
    }
    let mut profile = None;
    if let Some(tof2mz) = tof2mz.filter(|_| stages.halo_learned) {
        let on = &*denoiser;
        let learner = select_pairs(denoiser.meta())
            .par_iter()
            .try_fold(
                || HaloLearner::new(tof2mz),
                |mut learner, &(a, b)| -> Result<HaloLearner> {
                    let read = |i| read_frame(on, reader, i, cancel);
                    learner.add_pair(&read(a)?, &read(b)?);
                    Ok(learner)
                },
            )
            .try_reduce(
                || HaloLearner::new(tof2mz),
                |mut a, b| {
                    a.merge(&b);
                    Ok(a)
                },
            )?;
        let learned = learner.finish();
        let parents = learned.parents();
        if learned.is_usable() {
            info!(parents, "learned halo: profile ready");
        } else {
            warn!(
                "learned halo: only {parents} parent ions in this run (needs {MIN_PARENTS}); \
                 the box halo filter runs instead"
            );
        }
        out.halo_learned_parents = Some(parents);
        profile = Some(learned);
    }
    let plan = background::plan(denoiser.meta()).filter(|_| stages.constant_background);
    denoiser.set_tof2mz(tof2mz);
    denoiser.set_halo_profile(profile);
    if !stages.constant_background {
        return Ok(out);
    }
    let Some(plan) = plan else {
        warn!(
            "constant background: less than {:.0} min of MS1, too short to tell background from \
             a peptide; the filter does not run",
            8.0 * MIN_STEP_SECONDS / 60.0
        );
        out.background_step_seconds = Some(0.0);
        return Ok(out);
    };
    let on = &*denoiser;
    let positions = plan
        .frames
        .par_iter()
        .map(|&i| {
            let frame = read_frame(on, reader, i, cancel)?;
            Ok(on.background_positions(&frame))
        })
        .collect::<Result<Vec<_>>>()?;
    info!(
        references = plan.frames.len(),
        step_seconds = plan.step,
        "constant background: reference frames ready"
    );
    out.background_step_seconds = Some(plan.step);
    let background = ConstantBackground::new(plan, positions);
    let missing = denoiser
        .meta()
        .iter()
        .filter(|m| m.is_ms1() && !background.covers(m.rt))
        .count();
    if missing > 0 {
        warn!(
            "constant background: {missing} MS1 frames lack reference frames (a gap in the \
             acquisition) and keep all their points"
        );
    }
    out.background_frames_without_references = Some(missing);
    denoiser.set_background(Some(background));
    Ok(out)
}

fn read_frame(
    denoiser: &Denoiser,
    reader: &FrameReader,
    i: usize,
    cancel: Option<&AtomicBool>,
) -> Result<FlatFrame> {
    if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
        return Err(DnoiseError::Cancelled);
    }
    let m = &denoiser.meta()[i];
    if m.num_peaks == 0 {
        // A reader cannot decode an absent payload.
        return Ok(FlatFrame {
            frame_id: m.id,
            num_scans: m.num_scans,
            scan: vec![],
            tof: vec![],
            intensity: vec![],
        });
    }
    let frame = reader.get(i).map_err(|e| DnoiseError::FrameRead {
        index: i,
        message: e.to_string(),
    })?;
    Ok(FlatFrame::from_frame(&frame))
}
