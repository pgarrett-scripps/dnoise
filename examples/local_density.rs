//! Pilot (try/local-density): repeated MS1 signal by local point density.
//!
//! local_density counts INPUT.d              raw-point counts per candidate window, no signal
//! local_density tally  INPUT.d SCANS TOFS   per fit half, density class and grid setting:
//!                                           points and repeated signal (TSV on stdout)
//! Frames and estimator are those of --auto. The k-th sampled frame belongs to half k % 2.
use dnoise::FilterParams;
use dnoise::filter::filter_iterated;
use dnoise::frame::FlatFrame;
use dnoise::tsr::FrameReader;
use dnoise_core::auto::{grid, grid_keep_masks, near, sample_ms1, sorted_by_tof, support_keys};
use rayon::prelude::*;
use std::path::Path;
use std::time::Instant;

/// Half-widths (scans, TOF indices) of the candidate windows, smallest first.
const WINDOWS: [(u32, u32); 5] = [(10, 250), (20, 500), (25, 1000), (50, 2000), (50, 4000)];
/// Half-width of a streak's own TOF columns, as in the filter.
const OWN: u32 = 3;
const CLASSES: usize = 4;

/// Per point of a TOF-sorted frame: other points within `ds` scans and `dt` TOF indices.
fn within(f: &FlatFrame, ds: u32, dt: u32) -> Vec<u32> {
    let mut per_scan = vec![0u32; f.num_scans.max(1)];
    let (mut lo, mut hi) = (0, 0);
    (0..f.len())
        .map(|i| {
            let (s, t) = (f.scan[i], f.tof[i]);
            while hi < f.len() && f.tof[hi] <= t.saturating_add(dt) {
                per_scan[f.scan[hi] as usize] += 1;
                hi += 1;
            }
            while f.tof[lo] < t.saturating_sub(dt) {
                per_scan[f.scan[lo] as usize] -= 1;
                lo += 1;
            }
            let a = s.saturating_sub(ds) as usize;
            let b = ((s + ds) as usize + 1).min(per_scan.len());
            per_scan[a..b].iter().sum::<u32>()
        })
        .collect()
}

/// Raw points in the window around each point, without its own TOF columns.
fn density(f: &FlatFrame, (ds, dt): (u32, u32)) -> Vec<u32> {
    let own = within(f, ds, OWN);
    let all = within(f, ds, dt);
    all.iter().zip(own).map(|(a, o)| a - o).collect()
}

/// Fisher-Yates with a splitmix64 generator.
fn shuffle(v: &mut [u32], mut state: u64) {
    for i in (1..v.len()).rev() {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        v.swap(i, ((z ^ (z >> 31)) % (i as u64 + 1)) as usize);
    }
}

struct Sampled {
    density: Vec<u32>,
    signal: Vec<f64>,
    masks: Vec<Vec<bool>>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let input = Path::new(&a[2]);
    // (reader index, frame id, scans, points, time) of the MS1 frames, in time order.
    let ms1: Vec<(usize, usize, usize, usize, f64)> = rusqlite::Connection::open_with_flags(
        input.join("analysis.tdf"),
        rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY,
    )?
    .prepare("SELECT Id, NumScans, NumPeaks, Time, MsMsType FROM Frames ORDER BY Id")?
    .query_map([], |r| {
        let n = |i: usize| r.get::<_, i64>(i).map(|x| x as usize);
        Ok((n(0)?, n(1)?, n(2)?, r.get::<_, f64>(3)?, n(4)?))
    })?
    .collect::<Result<Vec<_>, _>>()?
    .into_iter()
    .enumerate()
    .filter(|(_, r)| r.4 == 0)
    .map(|(i, r)| (i, r.0, r.1, r.2, r.3))
    .collect();
    let times: Vec<f64> = ms1.iter().map(|m| m.4).collect();
    let s = sample_ms1(&times).ok_or("too few MS1 frames")?;
    let reader = FrameReader::new(input)?;
    let read = |k: usize| {
        let (index, frame_id, num_scans, points, _) = ms1[k];
        if points == 0 {
            return FlatFrame {
                frame_id,
                num_scans,
                scan: vec![],
                tof: vec![],
                intensity: vec![],
            };
        }
        sorted_by_tof(&FlatFrame::from_frame(&reader.get(index).expect("frame")))
    };

    if a[1] == "counts" {
        let frames: Vec<FlatFrame> = s.positions.par_iter().map(|&k| read(k)).collect();
        println!("scans\ttofs\tp10\tp25\tp50\tp75\tp90\tzero_pct");
        for w in WINDOWS {
            let mut d: Vec<u32> = frames.par_iter().flat_map_iter(|f| density(f, w)).collect();
            d.sort_unstable();
            let q = |p: usize| d[(d.len() - 1) * p / 100];
            let zero = d.partition_point(|&x| x == 0) as f64 / d.len() as f64;
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}",
                w.0,
                w.1,
                q(10),
                q(25),
                q(50),
                q(75),
                q(90),
                100.0 * zero
            );
        }
        return Ok(());
    }

    let window = (a[3].parse()?, a[4].parse()?);
    let base = FilterParams::default();
    let frames: Vec<Sampled> = s
        .positions
        .par_iter()
        .map(|&k| {
            let f = read(k);
            let near_keys = support_keys(&[&read(k - 1), &read(k + 1)], &base);
            let far_keys = support_keys(&[&read(k - s.far), &read(k + s.far)], &base);
            let (x, y) = (near(&f, &near_keys), near(&f, &far_keys));
            Sampled {
                density: density(&f, window),
                signal: (0..f.len())
                    .map(|i| {
                        f64::from(i32::from(x[i]) - i32::from(y[i])) * f64::from(f.intensity[i])
                    })
                    .collect(),
                masks: grid_keep_masks(&f, &base),
            }
        })
        .collect();

    // Control: the same densities dealt out at random among the points of each half.
    let mut shuffled: Vec<Vec<u32>> = frames.iter().map(|f| f.density.clone()).collect();
    for half in 0..2 {
        let mut all: Vec<u32> = (half..frames.len())
            .step_by(2)
            .flat_map(|k| frames[k].density.iter().copied())
            .collect();
        shuffle(&mut all, 20_261_223 + half as u64);
        let mut next = all.into_iter();
        for k in (half..frames.len()).step_by(2) {
            shuffled[k].fill_with(|| next.next().unwrap());
        }
    }
    let real: Vec<Vec<u32>> = frames.iter().map(|f| f.density.clone()).collect();

    println!("labels\tfit_half\thalf\tclass\tupper\tL\tgap\tkept\tsignal");
    for (labels, density) in [("density", &real), ("shuffled", &shuffled)] {
        for fit in 0..2 {
            // Cut-offs at the quartiles of the points of the fit frames.
            let mut d: Vec<u32> = (fit..frames.len())
                .step_by(2)
                .flat_map(|k| density[k].iter().copied())
                .collect();
            d.sort_unstable();
            let cuts: Vec<u32> = (1..CLASSES).map(|c| d[d.len() * c / CLASSES]).collect();
            for half in 0..2 {
                // Column 0 is every point, column 1 + j is grid setting j.
                let mut kept = vec![[0u64; CLASSES]; grid().len() + 1];
                let mut signal = vec![[0f64; CLASSES]; grid().len() + 1];
                for (f, density) in frames.iter().zip(density).skip(half).step_by(2) {
                    for (i, x) in density.iter().enumerate() {
                        let c = cuts.partition_point(|cut| cut <= x);
                        kept[0][c] += 1;
                        signal[0][c] += f.signal[i];
                        for (j, m) in f.masks.iter().enumerate() {
                            if m[i] {
                                kept[j + 1][c] += 1;
                                signal[j + 1][c] += f.signal[i];
                            }
                        }
                    }
                }
                for (j, (l, g)) in std::iter::once((0, 0)).chain(grid()).enumerate() {
                    for c in 0..CLASSES {
                        let upper = cuts.get(c).map_or("inf".into(), u32::to_string);
                        println!(
                            "{labels}\t{fit}\t{half}\t{c}\t{upper}\t{l}\t{g}\t{}\t{}",
                            kept[j][c], signal[j][c]
                        );
                    }
                }
            }
        }
    }

    // Single-threaded cost of the density count next to the streak filter's.
    let (mut count, mut filter) = (0.0, 0.0);
    for &k in s.positions.iter().step_by(8) {
        let f = read(k);
        let t = Instant::now();
        std::hint::black_box(density(&f, window));
        count += t.elapsed().as_secs_f64();
        let t = Instant::now();
        std::hint::black_box(filter_iterated(&f, &base));
        filter += t.elapsed().as_secs_f64();
    }
    eprintln!("density {count:.4} s, streak filter {filter:.4} s, single thread, 5 frames");
    Ok(())
}
