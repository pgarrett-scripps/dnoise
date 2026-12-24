//! Learns the halo profile of the experimental learned halo from the run, before
//! the frames are processed.
//!
//! Frames are read in parallel and dropped as soon as they are used, so at most
//! two decoded frames per thread are held at a time.

use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use dnoise_core::halo_learned::{HaloLearner, MIN_PARENTS, select_pairs};
use rayon::prelude::*;
use tracing::{info, warn};

use crate::frame::FlatFrame;
use crate::tsr::{FrameReader, MetadataReader};
use crate::{Denoiser, DnoiseError, Result};

/// Set the learned halo profile of `denoiser` when that filter is on. Returns the
/// number of parent ions it was made of, `None` when the filter is off.
pub(crate) fn prepare(
    denoiser: &mut Denoiser,
    reader: &FrameReader,
    in_tdf: &Path,
    cancel: Option<&AtomicBool>,
) -> Result<Option<u64>> {
    if !denoiser.stages().halo_learned {
        return Ok(None);
    }
    let md = MetadataReader::new(in_tdf).map_err(|e| DnoiseError::Metadata(e.to_string()))?;
    let tof2mz = md.mz_converter;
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
    denoiser.set_halo_profile(Some(learned));
    Ok(Some(parents))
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
