//! The 8 strongest raw extra-point distances of a run, from its LEARNING frame pairs
//! only, for step b of score.rs. Same count as lead/ghost.rs: ions of 3000 or more in
//! frame A that are gone in B, points in A minus points in B within 2 scans.
//! Written to a file before anything is scored.
//!
//! usage: distances RUN.d > FILE
use dnoise::frame::FlatFrame;
use dnoise::tsr::{ConvertableDomain, FrameReader, MetadataReader};
use dnoise::{FilterParams, RunContext, Stages};
use dnoise_core::halo_learned::select_pairs;
use rayon::prelude::*;
use std::path::Path;

const D: i64 = 300;
const NB: usize = 2 * D as usize + 1;

fn by_scan(f: &FlatFrame) -> Vec<Vec<(i64, u32)>> {
    let mut v = vec![Vec::new(); f.num_scans + 1];
    for k in 0..f.len() {
        v[f.scan[k] as usize].push((i64::from(f.tof[k]), f.intensity[k]));
    }
    v.iter_mut().for_each(|s| s.sort_unstable());
    v
}
fn near(f: &[Vec<(i64, u32)>], s: usize, t: i64, dt: i64, mut g: impl FnMut(i64, u32)) {
    for row in &f[s.saturating_sub(2)..(s + 3).min(f.len())] {
        let from = row.partition_point(|x| x.0 < t - dt);
        row[from..]
            .iter()
            .take_while(|x| x.0 <= t + dt)
            .for_each(|x| g(x.0 - t, x.1));
    }
}
fn main() {
    let input = std::env::args().nth(1).unwrap();
    let input = Path::new(&input);
    let mz = MetadataReader::new(input).unwrap().mz_converter;
    let reader = FrameReader::new(input).unwrap();
    let (p, st) = (FilterParams::default(), Stages::default());
    let ctx = RunContext::open(input, &p, &st).unwrap();
    let h = select_pairs(ctx.denoiser().meta())
        .par_iter()
        .map(|&(x, y)| {
            let get = |i: usize| by_scan(&FlatFrame::from_frame(&reader.get(i).unwrap()));
            let (a, b) = (get(x), get(y));
            let mut h = vec![0f64; NB];
            let mut mask = vec![false; NB];
            for s in 0..a.len() {
                for &(t, i) in a[s].iter().filter(|x| x.1 >= 3000) {
                    let max = |f: &[Vec<(i64, u32)>]| {
                        let mut m = 0;
                        near(f, s, t, 3, |_, w| m = m.max(w));
                        m
                    };
                    if max(&a) > i || f64::from(max(&b)) >= 0.1 * f64::from(i) {
                        continue;
                    }
                    let q = mz.convert(t as f64);
                    mask.fill(false);
                    for z in 1..=6 {
                        for k in [-2.0, -1.0, 1.0, 2.0, 3.0] {
                            let d = (mz.invert(q + k * 1.00336 / f64::from(z)) - t as f64).round()
                                as i64;
                            for e in (d - 4).max(-D)..=(d + 4).min(D) {
                                mask[(e + D) as usize] = true;
                            }
                        }
                    }
                    for (sign, f) in [(1.0, &a), (-1.0, &b)] {
                        near(f, s, t, D, |d, w| {
                            if d.abs() >= 4
                                && !mask[(d + D) as usize]
                                && f64::from(w) < 0.3 * f64::from(i)
                            {
                                h[(d + D) as usize] += sign;
                            }
                        });
                    }
                }
            }
            h
        })
        .reduce(
            || vec![0f64; NB],
            |a, b| a.iter().zip(&b).map(|(x, y)| x + y).collect(),
        );
    let v = |d: i64| (d - 1..=d + 1).map(|e| h[(e + D) as usize]).sum::<f64>();
    let mut c: Vec<i64> = (-D + 1..D).filter(|d| d.abs() > 5).collect();
    c.sort_by(|&x, &y| v(y).total_cmp(&v(x)));
    let mut top: Vec<i64> = vec![];
    for d in c {
        if top.len() < 8 && top.iter().all(|p| (p - d).abs() > 3) {
            top.push(d);
        }
    }
    println!(
        "{}",
        top.iter()
            .map(|d| d.to_string())
            .collect::<Vec<_>>()
            .join(" ")
    );
}
