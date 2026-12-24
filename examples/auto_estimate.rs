//! Auto-mode estimates for one run, as CSV on stdout (for checks against the
//! Python pilot). Usage: auto_estimate INPUT.d [POSITIONS]
//! POSITIONS: comma-separated 0-based MS1 positions; omitted = even sampling.
use dnoise::FilterParams;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let input = PathBuf::from(
        args.next()
            .ok_or("usage: auto_estimate INPUT.d [POSITIONS]")?,
    );
    let positions: Option<Vec<usize>> = args
        .next()
        .map(|s| s.split(',').map(|x| x.trim().parse()).collect())
        .transpose()?;
    let t0 = std::time::Instant::now();
    let base = FilterParams::default();
    let r = match positions {
        Some(p) => dnoise::auto::estimate_run_at(&input, &base, &p),
        None => dnoise::auto::estimate_run(&input, &base, None, None),
    }?
    .ok_or("run could not be estimated")?;
    println!("L,gap,pts,est_far_i");
    for e in &r.settings {
        println!(
            "{},{},{},{}",
            e.min_feature_length, e.max_internal_gap, e.kept_pct, e.estimate
        );
    }
    eprintln!(
        "frames {} in {:.2}s",
        r.frames_sampled,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
