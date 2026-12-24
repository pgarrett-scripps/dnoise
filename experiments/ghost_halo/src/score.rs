//! Ghost filter against the box halo on one run, at the default streak setting and
//! at the one auto mode picks.
//!
//! Step a, as in try/halo-learned's halo_v3: on every fifth MS1 frame, which learning
//! never sees, the share of the MS1 intensity inside precursor boxes (`id` where the
//! box file has them, `prec` otherwise) that each filter removes from the same
//! pre-halo survivors. `shift`: the same boxes 7.3 Th away, a background control.
//!
//! Step b, as in lead/ghost.rs: points around ions of 3000 or more in a score frame
//! that are gone in a score frame about 30 s later, minus the points there then,
//! in each filter's output. `at_ghosts`: per ion, at the 8 distances of DISTANCES
//! (src/distances.rs, from the learning frames, written before scoring), each floored at 0 and summed over both m/z groups.
//!
//! usage: score LABEL RUN.d BOXES.csv|- DISTANCES [PAIRS]
use dnoise::frame::FlatFrame;
use dnoise::tsr::{ConvertableDomain, FrameReader, MetadataReader, Tof2MzConverter};
use dnoise::{HaloParams, RunContext, config::Config};
use dnoise_core::ghost::{GhostLearner, GhostProfile, MZ_EDGES, Tuning};
use dnoise_core::halo::horizontal_halo_keep_mask;
use dnoise_core::halo_learned::select_pairs;
use rayon::prelude::*;
use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

const D: i64 = 300;
const NB: usize = 2 * D as usize + 1;
const KINDS: [&str; 3] = ["id", "prec", "shift"];

struct S {
    off: Vec<usize>,
    t: Vec<u32>,
    i: Vec<u32>,
}
fn sorted(f: &FlatFrame, keep: Option<&[bool]>) -> S {
    let mut v: Vec<_> = (0..f.len())
        .filter(|&k| keep.is_none_or(|m| m[k]))
        .map(|k| (f.scan[k], f.tof[k], f.intensity[k]))
        .collect();
    v.sort_unstable();
    let mut off = vec![0; f.num_scans + 2];
    for x in &v {
        off[x.0 as usize + 1] += 1;
    }
    for k in 1..off.len() {
        off[k] += off[k - 1];
    }
    S {
        off,
        t: v.iter().map(|x| x.1).collect(),
        i: v.iter().map(|x| x.2).collect(),
    }
}
impl S {
    fn near(&self, s: i64, t: i64, ds: i64, dt: i64, mut g: impl FnMut(i64, u32)) {
        for u in (s - ds).max(0)..=(s + ds).min(self.off.len() as i64 - 2) {
            let (a, b) = (self.off[u as usize], self.off[u as usize + 1]);
            let st = a + self.t[a..b].partition_point(|&x| i64::from(x) < t - dt);
            for j in st..b {
                if i64::from(self.t[j]) > t + dt {
                    break;
                }
                g(i64::from(self.t[j]) - t, self.i[j]);
            }
        }
    }
    fn max(&self, s: i64, t: i64) -> u32 {
        let mut m = 0;
        self.near(s, t, 2, 3, |_, i| m = m.max(i));
        m
    }
}

type Boxes = HashMap<usize, Vec<(usize, u32, u32, u32, u32)>>;
fn boxes(path: &str) -> Boxes {
    let mut out = Boxes::new();
    if path == "-" {
        return out;
    }
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let c = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let ix = [
        "scan_lo", "scan_hi", "tof_lo", "tof_hi", "frame_lo", "frame_hi",
    ]
    .map(c);
    let (kind, ok) = (c("kind"), c("peptide_q_ok"));
    for l in lines {
        let f: Vec<&str> = l.split(',').collect();
        let Some(k) = KINDS.iter().position(|x| *x == f[kind]) else {
            continue;
        };
        if k == 0 && f[ok] != "True" {
            continue;
        }
        let v = ix.map(|i| f[i].parse::<f64>().unwrap() as u32);
        for id in v[4]..=v[5] {
            out.entry(id as usize)
                .or_default()
                .push((k, v[0], v[1], v[2], v[3]));
        }
    }
    out
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (label, input) = (&a[1], Path::new(&a[2]));
    let top: Vec<i64> = std::fs::read_to_string(&a[4])
        .unwrap()
        .split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect();
    assert_eq!(top.len(), 8);
    let np: usize = a.get(5).map_or(24, |x| x.parse().unwrap());
    let reader = FrameReader::new(input).unwrap();
    let mz: Tof2MzConverter = MetadataReader::new(input).unwrap().mz_converter;
    let raw = |i: usize| FlatFrame::from_frame(&reader.get(i).unwrap());
    let boxes = boxes(&a[3]);
    let base = Config::default().resolve(input).unwrap();
    let stages = base.stages();
    let ctx = RunContext::open(input, &base.filter, &stages).unwrap();
    let meta = ctx.denoiser().meta().to_vec();
    let ms1: Vec<usize> = (0..meta.len()).filter(|&i| meta[i].is_ms1()).collect();

    let t0 = Instant::now();
    let pairs = select_pairs(&meta);
    let learner = pairs
        .par_iter()
        .fold(
            || GhostLearner::new(mz),
            |mut l, &(x, y)| {
                l.add_pair(&raw(x), &raw(y));
                l
            },
        )
        .reduce(
            || GhostLearner::new(mz),
            |mut x, y| {
                x.merge(&y);
                x
            },
        );
    // TUNE="reach=60,past=0": a variant of the rules, for the tuning round.
    let mut tuning = Tuning::default();
    let variant = std::env::var("TUNE").unwrap_or_default();
    for (k, v) in variant.split(',').filter_map(|x| x.split_once('=')) {
        let v: f64 = v.parse().unwrap();
        match k {
            "reach" => tuning.reach = v as i64,
            "centre" => tuning.centre = v,
            "past" => tuning.past = v > 0.0,
            "iso" => tuning.iso_points = v > 0.0,
            "ratio" => tuning.ratio = v,
            "share" => tuning.share = v,
            "yield" => tuning.min_yield = v,
            "apart" => tuning.apart = v as usize,
            _ => panic!("unknown rule {k}"),
        }
    }
    let profile: GhostProfile = learner.finish_with(tuning);
    let learn_s = t0.elapsed().as_secs_f64();
    println!(
        "== {label}: {} parents, {} ghosts, learned in {learn_s:.1} s, usable {}",
        profile.parents(),
        profile.ghosts.len(),
        profile.is_usable()
    );
    for g in &profile.ghosts {
        println!(
            "  m/z from {:3}: {:+4}..{:+4} ratio {:.3} extra per parent {:.2}",
            MZ_EDGES[g.band], g.from, g.to, g.ratio, g.per_parent
        );
    }

    // Score frames, never learned from, and pairs of them 30 s apart.
    let score: Vec<usize> = (0..ms1.len())
        .step_by(5)
        .filter(|&k| meta[ms1[k]].num_peaks > 0)
        .collect();
    let mid: Vec<usize> = score
        .iter()
        .copied()
        .filter(|k| (ms1.len() / 4..3 * ms1.len() / 4).contains(k))
        .collect();
    let bpairs: Vec<(usize, usize)> = (0..np.min(mid.len()))
        .filter_map(|j| {
            let k = mid[j * mid.len() / np.min(mid.len())];
            let t = meta[ms1[k]].rt + 30.0;
            score
                .iter()
                .find(|&&b| b > k && meta[ms1[b]].rt >= t)
                .map(|&b| (ms1[k], ms1[b]))
        })
        .collect();

    let auto = dnoise::auto::estimate_run(input, &base.filter, None, None)
        .unwrap()
        .unwrap();
    let pick = dnoise::auto::choose(&[auto.settings], dnoise::auto::DEFAULT_LIMIT).unwrap();
    let hp = HaloParams::default();
    for (name, len, gap) in [
        ("default", 5, 2),
        ("auto", pick.min_feature_length, pick.max_internal_gap),
    ] {
        if name == "auto" && !variant.is_empty() {
            continue;
        }
        let mut p = base.filter;
        p.min_feature_length = len;
        p.max_internal_gap = gap;
        let mut st = base.stages();
        st.halo = None;
        let ctx = RunContext::open(input, &p, &st).unwrap();
        let survivors = |i: usize| {
            let d = ctx.process(i).unwrap();
            FlatFrame {
                frame_id: d.frame_id,
                num_scans: d.num_scans,
                scan: d.survivors.iter().map(|p| p.0).collect(),
                tof: d.survivors.iter().map(|p| p.1).collect(),
                intensity: d.survivors.iter().map(|p| p.2).collect(),
            }
        };
        let masks = |f: &FlatFrame| -> [Vec<bool>; 2] {
            let b = horizontal_halo_keep_mask(&f.scan, &f.tof, &f.intensity, f.num_scans, &hp);
            let mut g = vec![true; f.len()];
            if profile.is_usable() {
                profile.apply(f, &mut g);
            } else {
                g.clone_from(&b);
            }
            [b, g]
        };
        // Step a.
        let t = score
            .par_iter()
            .map(|&k| {
                let f = survivors(ms1[k]);
                let m = masks(&f);
                let none = Vec::new();
                let bx = boxes.get(&f.frame_id).unwrap_or(&none);
                let mut bucket: HashMap<u32, Vec<usize>> = HashMap::new();
                for (n, b) in bx.iter().enumerate() {
                    (b.3 / 64..=b.4 / 64).for_each(|k| bucket.entry(k).or_default().push(n));
                }
                let mut o = [0f64; 12]; // points, removed x2, per kind: total, lost x2
                for j in 0..f.len() {
                    let mut kinds = [false; 3];
                    for &n in bucket.get(&(f.tof[j] / 64)).into_iter().flatten() {
                        let b = bx[n];
                        if (b.1..=b.2).contains(&f.scan[j]) && (b.3..=b.4).contains(&f.tof[j]) {
                            kinds[b.0] = true;
                        }
                    }
                    o[0] += 1.0;
                    let w = f64::from(f.intensity[j]);
                    for h in 0..2 {
                        o[1 + h] += !m[h][j] as u8 as f64;
                    }
                    for c in 0..3 {
                        if kinds[c] {
                            o[3 + 3 * c] += w;
                            for h in 0..2 {
                                o[4 + 3 * c + h] += w * !m[h][j] as u8 as f64;
                            }
                        }
                    }
                }
                o
            })
            .reduce(
                || [0.0; 12],
                |mut a, b| {
                    a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                    a
                },
            );
        let sig = if t[3] > 0.0 { 0 } else { 1 };
        // Step b.
        let (n, h) = bpairs
            .par_iter()
            .map(|&(x, y)| {
                let (rx, ry) = (raw(x), raw(y));
                let (sx, sy) = (survivors(x), survivors(y));
                let (mx, my) = (masks(&sx), masks(&sy));
                let (ra, rb) = (sorted(&rx, None), sorted(&ry, None));
                let lv = [
                    (sorted(&rx, None), sorted(&ry, None)),
                    (sorted(&sx, None), sorted(&sy, None)),
                    (sorted(&sx, Some(&mx[0])), sorted(&sy, Some(&my[0]))),
                    (sorted(&sx, Some(&mx[1])), sorted(&sy, Some(&my[1]))),
                ];
                // Ions of the pre-halo survivors, the same for every filter.
                let sa = &lv[1].0;
                let mut n = [0f64; 2];
                let mut h = vec![0f64; 8 * NB];
                let mut mask = vec![false; NB];
                for s in 0..sa.off.len() - 1 {
                    for j in sa.off[s]..sa.off[s + 1] {
                        let (s, t, i) = (s as i64, i64::from(sa.t[j]), sa.i[j]);
                        if i < 3000
                            || ra.max(s, t) > i
                            || f64::from(rb.max(s, t)) >= 0.1 * f64::from(i)
                        {
                            continue;
                        }
                        let q = mz.convert(t as f64);
                        let g = (q >= 650.0) as usize;
                        n[g] += 1.0;
                        mask.fill(false);
                        for z in 1..=6 {
                            for k in [-2.0, -1.0, 1.0, 2.0, 3.0] {
                                let d = (mz.invert(q + k * 1.00336 / f64::from(z)) - t as f64)
                                    .round() as i64;
                                for e in (d - 4).max(-D)..=(d + 4).min(D) {
                                    mask[(e + D) as usize] = true;
                                }
                            }
                        }
                        for (l, (u, v)) in lv.iter().enumerate() {
                            for (sign, f) in [(1.0, u), (-1.0, v)] {
                                f.near(s, t, 2, D, |d, w| {
                                    if d.abs() >= 4
                                        && !mask[(d + D) as usize]
                                        && f64::from(w) < 0.3 * f64::from(i)
                                    {
                                        h[(l * 2 + g) * NB + (d + D) as usize] += sign;
                                    }
                                });
                            }
                        }
                    }
                }
                (n, h)
            })
            .reduce(
                || ([0.0; 2], vec![0f64; 8 * NB]),
                |mut a, b| {
                    a.0.iter_mut().zip(b.0).for_each(|(x, y)| *x += y);
                    a.1.iter_mut().zip(b.1).for_each(|(x, y)| *x += y);
                    a
                },
            );
        let v = |l: usize, g: usize, d: i64| {
            (d - 1..=d + 1)
                .map(|e| h[(l * 2 + g) * NB + (e + D) as usize])
                .sum::<f64>()
        };
        let at = |l: usize| {
            top.iter()
                .map(|&d| {
                    (0..2)
                        .map(|g| (v(l, g, d) / n[g].max(1.0)).max(0.0))
                        .sum::<f64>()
                })
                .sum::<f64>()
        };
        let span = |l: usize, lo: i64, hi: i64| {
            (-D..=D)
                .filter(|d| d.abs() >= lo && d.abs() <= hi)
                .map(|d| h[l * 2 * NB + (d + D) as usize] + h[(l * 2 + 1) * NB + (d + D) as usize])
                .sum::<f64>()
        };
        println!(
            "ROW\t{label}\t{name}\t{variant}\t{}\t{:.4}\t{:.4}\t{:.3}\t{:.3}",
            profile.ghosts.len(),
            100.0 * t[4 + 3 * sig] / t[3 + 3 * sig].max(1.0),
            100.0 * t[5 + 3 * sig] / t[3 + 3 * sig].max(1.0),
            at(2),
            at(3)
        );
        // What is left at each distance, and whether the filter knew a ghost there
        // (in none, one or both of the two learning bands of the m/z group).
        for &d in &top {
            for g in 0..2 {
                let left = |l: usize| (v(l, g, d) / n[g].max(1.0)).max(0.0);
                let known = (2 * g..2 * g + 2)
                    .filter(|&b| {
                        profile.ghosts.iter().any(|x| {
                            x.band == b
                                && (i64::from(x.from) - 1..=i64::from(x.to) + 1).contains(&d)
                        })
                    })
                    .count();
                println!(
                    "LEFT\t{label}\t{name}\t{d}\t{}\t{:.3}\t{:.3}\t{:.3}\t{known}",
                    ["<650", ">=650"][g],
                    left(1),
                    left(2),
                    left(3)
                );
            }
        }
        let pct = |c: usize, h: usize| 100.0 * t[4 + 3 * c + h] / t[3 + 3 * c].max(1.0);
        println!(
            "  [{name} L{len} G{gap}] removed of survivors: box {:.2}%, ghost {:.2}%",
            100.0 * t[1] / t[0],
            100.0 * t[2] / t[0]
        );
        println!(
            "    a {} intensity lost: box {:.4}%, ghost {:.4}% | shifted control: box {:.4}%, ghost {:.4}%",
            KINDS[sig],
            pct(sig, 0),
            pct(sig, 1),
            pct(2, 0),
            pct(2, 1)
        );
        println!("    b ions {}/{} distances {top:?}", n[0], n[1]);
        for (l, w) in ["raw", "no halo", "box", "ghost"].iter().enumerate() {
            println!(
                "      {w:8} at_ghosts per ion {:.2} | all extras within 80 {:.0}, 80 to 300 {:.0}",
                at(l),
                span(l, 4, 80),
                span(l, 81, 300)
            );
        }
    }
}
