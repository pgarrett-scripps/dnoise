//! Experiment A check: does the halo stage remove the points the isotope rescue
//! keeps? Runs a sample of MS1 frames through four arms of the same config,
//! rescue off/on by halo off/on, and compares survivor sets:
//!
//! - rescued before halo: survivors with rescue minus without, halo off;
//! - of those, the share the halo arm (rescue on) still keeps;
//! - for scale, the share of default survivors the halo keeps.
//!
//! If halo kept rescued points at a much lower rate than default survivors, the
//! rescue would mostly be undone downstream.
//!
//! Usage: cargo run --release --example iso_rescue_halo -- <PATH.d> <dnoise.toml> [stride]

use dnoise::config::Config;
use dnoise::{IsoRescueParams, RunContext};
use std::collections::HashSet;
use std::path::Path;

type Points = Vec<HashSet<(u32, u32)>>;

fn survivors(
    input: &Path,
    resolved: &dnoise::config::ResolvedConfig,
    rescue: bool,
    halo: bool,
    frames: &[usize],
) -> anyhow::Result<Points> {
    let rp = IsoRescueParams::default();
    let mut stages = resolved.stages();
    stages.iso_rescue = rescue.then_some(&rp);
    if !halo {
        stages.halo = None;
    }
    let ctx = RunContext::open(input, &resolved.filter, &stages)?;
    frames
        .iter()
        .map(|&i| {
            let f = ctx.process(i)?;
            Ok(f.survivors.iter().map(|&(s, t, _)| (s, t)).collect())
        })
        .collect()
}

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = Path::new(&args[0]);
    let mut cfg = Config::load(Path::new(&args[1])).map_err(anyhow::Error::msg)?;
    cfg.ms1_polygon = Some(true);
    let stride: usize = args.get(2).map_or(Ok(20), |s| s.parse())?;
    let resolved = cfg.resolve(input)?;
    let stages = resolved.stages();
    let probe = RunContext::open(input, &resolved.filter, &stages)?;
    let frames: Vec<usize> = (0..probe.len())
        .filter(|&i| probe.is_ms1(i))
        .step_by(stride)
        .collect();
    drop(probe);
    let base_raw = survivors(input, &resolved, false, false, &frames)?;
    let resc_raw = survivors(input, &resolved, true, false, &frames)?;
    let base_halo = survivors(input, &resolved, false, true, &frames)?;
    let resc_halo = survivors(input, &resolved, true, true, &frames)?;
    let (mut rescued, mut rescued_kept, mut base, mut base_kept, mut added_final) = (0, 0, 0, 0, 0);
    for k in 0..frames.len() {
        for p in resc_raw[k].difference(&base_raw[k]) {
            rescued += 1;
            rescued_kept += usize::from(resc_halo[k].contains(p));
        }
        base += base_raw[k].len();
        base_kept += base_raw[k]
            .iter()
            .filter(|p| base_halo[k].contains(p))
            .count();
        added_final += resc_halo[k].difference(&base_halo[k]).count();
    }
    let pct = |a: usize, b: usize| 100.0 * a as f64 / b.max(1) as f64;
    println!(
        "{}\tframes={}\trescued_before_halo={rescued}\thalo_keeps_rescued={:.1}%\thalo_keeps_default={:.1}%\trescue_adds_after_halo={added_final}",
        input.display(),
        frames.len(),
        pct(rescued_kept, rescued),
        pct(base_kept, base),
    );
    Ok(())
}
