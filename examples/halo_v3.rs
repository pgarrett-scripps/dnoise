//! Experiment B driver: learned halo v3 against the box halo on one run.
//!
//! Every variant is applied to the same score frames, at the box halo's place
//! in the pipeline: the paper config runs with the halo off, and each variant
//! then filters those survivors. Learning uses other frames (disjoint from the
//! score frames, see `select`).
//!
//! Variants, one row each in `--out`:
//! - `box` at each `peak_fraction` of the sweep (the comparator);
//! - `v3a`: profile learned on `--kernel-from` (A1), no isotope protection;
//! - `v3b`: the same profile with isotope protection at apply;
//! - `v3c`: profile learned on this run, with isotope protection; falls back to
//!   the box at the config's `peak_fraction` below `--min-parents`;
//! - `agree`: v3c-style profiles learned on each `--replicate` run, applied to
//!   this run's score frames, and the Jaccard overlap of their removed sets.
//!
//! Scores per row: points removed; intensity in and removed from each box kind
//! of `--boxes` (`id`, `rand`, `prec`, `shift`; a point counts once per kind);
//! and isotope-position against random-offset removals (iso/off), with parents
//! the survivors' local maxima >= 1000 (+-2 scans x +-3 TOF), isotope positions
//! +k*1.00336/z (z 1-6, k 1-3, up to 400 TOF) +-6 TOF at +-2 scans, and as many
//! random offsets in [7, 400] per parent.
//!
//! Usage: halo_v3 --run D --label L --config TOML --boxes CSV --out CSV
//!   [--kernel-from D] [--replicate D]... [--score-every 5] [--pairs 40] [--min-parents 2000]

use anyhow::{Context, Result, anyhow};
use dnoise::RunContext;
use dnoise::config::{Config, ResolvedConfig};
use dnoise::tsr::{ConvertableDomain, FrameReader, MetadataReader, Tof2MzConverter};
use dnoise_core::FlatFrame;
use dnoise_core::halo::horizontal_halo_keep_mask;
use dnoise_core::halo_learned::{self, HaloProfile, IsoProtect, LearnParams};
use rayon::prelude::*;
use rusqlite::{Connection, OpenFlags};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

const BOX_SWEEP: [f64; 13] = [
    0.0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.40, 0.50,
];
const KINDS: [&str; 4] = ["id", "rand", "prec", "shift"];

/// Removed points per score frame, as `(frame, scan, tof)`.
type Removed = Vec<HashSet<(usize, u32, u32)>>;

struct Args {
    run: PathBuf,
    label: String,
    config: PathBuf,
    boxes: PathBuf,
    out: PathBuf,
    kernel_from: Option<PathBuf>,
    replicates: Vec<PathBuf>,
    score_every: usize,
    pairs: usize,
    min_parents: u64,
}

fn args() -> Result<Args> {
    let mut it = std::env::args().skip(1);
    let mut m: HashMap<String, Vec<String>> = HashMap::new();
    while let Some(k) = it.next() {
        let v = it.next().ok_or_else(|| anyhow!("{k} needs a value"))?;
        m.entry(k).or_default().push(v);
    }
    let one = |k: &str| m.get(k).and_then(|v| v.first()).cloned();
    let need = |k: &str| one(k).ok_or_else(|| anyhow!("missing {k}"));
    Ok(Args {
        run: need("--run")?.into(),
        label: need("--label")?,
        config: need("--config")?.into(),
        boxes: need("--boxes")?.into(),
        out: need("--out")?.into(),
        kernel_from: one("--kernel-from").map(PathBuf::from),
        replicates: m
            .get("--replicate")
            .cloned()
            .unwrap_or_default()
            .into_iter()
            .map(PathBuf::from)
            .collect(),
        score_every: one("--score-every").map_or(Ok(5), |s| s.parse())?,
        pairs: one("--pairs").map_or(Ok(40), |s| s.parse())?,
        min_parents: one("--min-parents").map_or(Ok(2000), |s| s.parse())?,
    })
}

/// MS1 frames as (position in Frames, Id, Time).
fn ms1_frames(run: &Path) -> Result<Vec<(usize, usize, f64)>> {
    let c =
        Connection::open_with_flags(run.join("analysis.tdf"), OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let mut st = c.prepare("SELECT Id, Time, MsMsType FROM Frames ORDER BY Id")?;
    let rows = st.query_map([], |r| {
        Ok((
            r.get::<_, i64>(0)?,
            r.get::<_, f64>(1)?,
            r.get::<_, i64>(2)?,
        ))
    })?;
    let mut out = Vec::new();
    for (pos, r) in rows.enumerate() {
        let (id, t, ty) = r?;
        if ty == 0 {
            out.push((pos, id as usize, t));
        }
    }
    Ok(out)
}

/// Score frames: every `every`-th MS1 frame. Learn pairs: `A` from the other
/// MS1 frames in the middle half of the run, spread evenly, and `B` the first
/// MS1 frame at least 30 s later that is not a score frame.
fn select(
    ms1: &[(usize, usize, f64)],
    every: usize,
    pairs: usize,
) -> (Vec<usize>, Vec<(usize, usize)>) {
    let score: Vec<usize> = (0..ms1.len()).step_by(every).collect();
    let is_score = |k: usize| k.is_multiple_of(every);
    let (lo, hi) = (ms1.len() / 4, 3 * ms1.len() / 4);
    let cand: Vec<usize> = (lo..hi).filter(|&k| !is_score(k)).collect();
    let mut out = Vec::new();
    for n in 0..pairs.min(cand.len()) {
        let a = cand[n * cand.len() / pairs.min(cand.len())];
        if let Some(b) = (a + 1..ms1.len()).find(|&b| ms1[b].2 >= ms1[a].2 + 30.0 && !is_score(b)) {
            out.push((ms1[a].0, ms1[b].0));
        }
    }
    (score.iter().map(|&k| ms1[k].0).collect(), out)
}

fn raw(reader: &FrameReader, pos: usize) -> Result<FlatFrame> {
    let f = reader.get(pos).map_err(|e| anyhow!("{e}"))?;
    Ok(FlatFrame::from_frame(&f))
}

fn tof2mz(run: &Path) -> Result<Tof2MzConverter> {
    Ok(MetadataReader::new(run.join("analysis.tdf"))
        .map_err(|e| anyhow!("{e}"))?
        .mz_converter)
}

/// Learn a profile on `run`'s learn pairs; returns it and the learn time.
fn learn_on(run: &Path, every: usize, pairs: usize) -> Result<(HaloProfile, f64)> {
    let t0 = Instant::now();
    let ms1 = ms1_frames(run)?;
    let (_, pair_pos) = select(&ms1, every, pairs);
    let reader = FrameReader::new(run).map_err(|e| anyhow!("{e}"))?;
    let frames: Vec<(FlatFrame, FlatFrame)> = pair_pos
        .par_iter()
        .map(|&(a, b)| Ok((raw(&reader, a)?, raw(&reader, b)?)))
        .collect::<Result<_>>()?;
    let prof = halo_learned::learn(&frames, &tof2mz(run)?, &LearnParams::default());
    Ok((prof, t0.elapsed().as_secs_f64()))
}

#[derive(Clone, Copy)]
struct BoxRow {
    kind: usize,
    scan: (u32, u32),
    tof: (u32, u32),
}

fn read_boxes(path: &Path) -> Result<HashMap<usize, Vec<BoxRow>>> {
    let text = std::fs::read_to_string(path).with_context(|| path.display().to_string())?;
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().context("empty boxes")?.split(',').collect();
    let col = |n: &str| {
        head.iter()
            .position(|h| *h == n)
            .ok_or_else(|| anyhow!("boxes: no column {n}"))
    };
    let (ck, cs0, cs1, ct0, ct1, cf0, cf1) = (
        col("kind")?,
        col("scan_lo")?,
        col("scan_hi")?,
        col("tof_lo")?,
        col("tof_hi")?,
        col("frame_lo")?,
        col("frame_hi")?,
    );
    let cq = col("peptide_q_ok").ok();
    let mut out: HashMap<usize, Vec<BoxRow>> = HashMap::new();
    for l in lines {
        let f: Vec<&str> = l.split(',').collect();
        let Some(kind) = KINDS.iter().position(|k| *k == f[ck]) else {
            continue;
        };
        if kind == 0 && cq.is_some_and(|c| f[c] != "True") {
            continue;
        }
        let p = |c: usize| -> Result<u32> { Ok(f[c].parse::<f64>()? as u32) };
        let b = BoxRow {
            kind,
            scan: (p(cs0)?, p(cs1)?),
            tof: (p(ct0)?, p(ct1)?),
        };
        for id in p(cf0)?..=p(cf1)? {
            out.entry(id as usize).or_default().push(b);
        }
    }
    Ok(out)
}

/// One score frame: pre-halo survivors and their per-point labels.
struct ScoreFrame {
    flat: FlatFrame,
    /// Bitmask of box kinds each point falls in.
    kinds: Vec<u8>,
    iso: Vec<bool>,
    off: Vec<bool>,
}

fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Isotope-position and random-offset labels (see the module docs).
fn iso_off(f: &FlatFrame, conv: &Tof2MzConverter) -> (Vec<bool>, Vec<bool>) {
    let n = f.len();
    let mut by: Vec<usize> = (0..n).collect();
    by.sort_unstable_by_key(|&k| (f.scan[k], f.tof[k]));
    let mut block: HashMap<u32, (usize, usize)> = HashMap::new();
    for (j, &k) in by.iter().enumerate() {
        let e = block.entry(f.scan[k]).or_insert((j, j));
        e.1 = j + 1;
    }
    let range = |s: i64, lo: i64, hi: i64, mut g: Box<dyn FnMut(usize) + '_>| {
        if s < 0 {
            return;
        }
        if let Some(&(a, b)) = block.get(&(s as u32)) {
            let start = a + by[a..b].partition_point(|&k| (f.tof[k] as i64) < lo);
            for &k in &by[start..b] {
                if f.tof[k] as i64 > hi {
                    break;
                }
                g(k);
            }
        }
    };
    let (mut iso, mut off) = (vec![false; n], vec![false; n]);
    for p in 0..n {
        let (s, t, i) = (f.scan[p] as i64, f.tof[p] as i64, f.intensity[p]);
        if i < 1000 {
            continue;
        }
        let mut apex = true;
        for v in s - 2..=s + 2 {
            range(v, t - 3, t + 3, Box::new(|k| apex &= f.intensity[k] <= i));
        }
        if !apex {
            continue;
        }
        let mz = conv.convert(t as u32);
        let mut offsets = Vec::new();
        for z in 1..=6 {
            for k in 1..=3 {
                let o = (conv.invert(mz + f64::from(k) * 1.003_36 / f64::from(z)) - t as f64)
                    .round() as i64;
                if o <= 400 {
                    offsets.push(o);
                }
            }
        }
        let mut seed = splitmix(((s as u64) << 32) | t as u64);
        let rand: Vec<i64> = (0..offsets.len())
            .map(|_| {
                seed = splitmix(seed);
                7 + (seed % 394) as i64
            })
            .collect();
        for (set, list) in [(&mut iso, &offsets), (&mut off, &rand)] {
            for &o in list.iter() {
                for v in s - 2..=s + 2 {
                    range(
                        v,
                        t + o - 6,
                        t + o + 6,
                        Box::new(|k| {
                            if f.intensity[k] < i {
                                set[k] = true;
                            }
                        }),
                    );
                }
            }
        }
    }
    (iso, off)
}

#[derive(Default, Clone)]
struct Tally {
    base: u64,
    removed: u64,
    kind_int: [f64; 4],
    kind_lost: [f64; 4],
    iso_base: u64,
    iso_removed: u64,
    off_base: u64,
    off_removed: u64,
}

fn tally(frames: &[ScoreFrame], masks: &[Vec<bool>]) -> Tally {
    let mut t = Tally::default();
    for (sf, keep) in frames.iter().zip(masks) {
        for (p, &kept) in keep.iter().enumerate() {
            let gone = !kept;
            let int = f64::from(sf.flat.intensity[p]);
            t.base += 1;
            t.removed += u64::from(gone);
            for k in 0..4 {
                if sf.kinds[p] & (1 << k) != 0 {
                    t.kind_int[k] += int;
                    if gone {
                        t.kind_lost[k] += int;
                    }
                }
            }
            if sf.iso[p] {
                t.iso_base += 1;
                t.iso_removed += u64::from(gone);
            }
            if sf.off[p] {
                t.off_base += 1;
                t.off_removed += u64::from(gone);
            }
        }
    }
    t
}

fn main() -> Result<()> {
    let a = args()?;
    let mut cfg = Config::load(&a.config).map_err(anyhow::Error::msg)?;
    cfg.ms1_polygon = Some(true);
    let resolved: ResolvedConfig = cfg.resolve(&a.run)?;
    let box_params = resolved.halo.context("config has no halo")?;
    let conv = tof2mz(&a.run)?;
    let ms1 = ms1_frames(&a.run)?;
    let (score_pos, _) = select(&ms1, a.score_every, a.pairs);
    let boxes = read_boxes(&a.boxes)?;

    // Denoise time of the whole run with the box halo, for the learn-time bar.
    let stages = resolved.stages();
    let ctx = RunContext::open(&a.run, &resolved.filter, &stages)?;
    let t0 = Instant::now();
    (0..ctx.len())
        .into_par_iter()
        .try_for_each(|i| ctx.process(i).map(|_| ()))?;
    let denoise_s = t0.elapsed().as_secs_f64();
    drop(ctx);

    // Pre-halo survivors on the score frames.
    let mut no_halo = resolved.stages();
    no_halo.halo = None;
    let ctx = RunContext::open(&a.run, &resolved.filter, &no_halo)?;
    let frames: Vec<ScoreFrame> = score_pos
        .par_iter()
        .map(|&pos| {
            let d = ctx.process(pos)?;
            let flat = FlatFrame {
                frame_id: d.frame_id,
                num_scans: d.num_scans,
                scan: d.survivors.iter().map(|p| p.0).collect(),
                tof: d.survivors.iter().map(|p| p.1).collect(),
                intensity: d.survivors.iter().map(|p| p.2).collect(),
            };
            let empty = Vec::new();
            let bx = boxes.get(&d.frame_id).unwrap_or(&empty);
            // Index the frame's boxes by 64-wide TOF bucket.
            let mut bucket: HashMap<u32, Vec<usize>> = HashMap::new();
            for (n, b) in bx.iter().enumerate() {
                for k in b.tof.0 / 64..=b.tof.1 / 64 {
                    bucket.entry(k).or_default().push(n);
                }
            }
            let kinds = (0..flat.len())
                .map(|p| {
                    let (s, t) = (flat.scan[p], flat.tof[p]);
                    bucket.get(&(t / 64)).map_or(0u8, |list| {
                        list.iter()
                            .map(|&n| &bx[n])
                            .filter(|b| {
                                (b.scan.0..=b.scan.1).contains(&s)
                                    && (b.tof.0..=b.tof.1).contains(&t)
                            })
                            .fold(0u8, |m, b| m | (1 << b.kind))
                    })
                })
                .collect();
            let (iso, off) = iso_off(&flat, &conv);
            Ok(ScoreFrame {
                flat,
                kinds,
                iso,
                off,
            })
        })
        .collect::<Result<_>>()?;
    drop(ctx);

    let mut out = std::fs::File::create(&a.out)?;
    writeln!(
        out,
        "label,variant,param,score_frames,base,removed,id_int,id_lost,rand_int,rand_lost,prec_int,prec_lost,shift_int,shift_lost,iso_base,iso_removed,off_base,off_removed,parents,fallback,learn_s,denoise_s"
    )?;
    let mut row = |variant: &str,
                   param: String,
                   t: &Tally,
                   parents: u64,
                   fallback: bool,
                   learn_s: f64|
     -> Result<()> {
        writeln!(
            out,
            "{},{variant},{param},{},{},{},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0},{:.0},{},{},{},{},{parents},{fallback},{learn_s:.3},{denoise_s:.3}",
            a.label,
            frames.len(),
            t.base,
            t.removed,
            t.kind_int[0],
            t.kind_lost[0],
            t.kind_int[1],
            t.kind_lost[1],
            t.kind_int[2],
            t.kind_lost[2],
            t.kind_int[3],
            t.kind_lost[3],
            t.iso_base,
            t.iso_removed,
            t.off_base,
            t.off_removed
        )?;
        Ok(())
    };
    let box_masks = |pf: f64| -> Vec<Vec<bool>> {
        let hp = dnoise::HaloParams {
            peak_fraction: pf,
            ..box_params
        };
        frames
            .par_iter()
            .map(|sf| {
                horizontal_halo_keep_mask(
                    &sf.flat.scan,
                    &sf.flat.tof,
                    &sf.flat.intensity,
                    sf.flat.num_scans,
                    &hp,
                )
            })
            .collect()
    };
    let learned_masks = |prof: &HaloProfile, iso: bool| -> Vec<Vec<bool>> {
        let ip = IsoProtect {
            tof2mz: conv,
            iso_tol: 6,
        };
        frames
            .par_iter()
            .map(|sf| {
                let mut keep = vec![true; sf.flat.len()];
                halo_learned::apply(&sf.flat, prof, iso.then_some(&ip), &mut keep);
                keep
            })
            .collect()
    };

    for pf in BOX_SWEEP {
        row(
            "box",
            format!("{pf}"),
            &tally(&frames, &box_masks(pf)),
            0,
            false,
            0.0,
        )?;
    }
    if let Some(k) = &a.kernel_from {
        let (prof, learn_s) = learn_on(k, a.score_every, a.pairs)?;
        row(
            "v3a",
            "kernel_from_A1".into(),
            &tally(&frames, &learned_masks(&prof, false)),
            prof.total_parents(),
            false,
            learn_s,
        )?;
        row(
            "v3b",
            "kernel_from_A1".into(),
            &tally(&frames, &learned_masks(&prof, true)),
            prof.total_parents(),
            false,
            learn_s,
        )?;
    }
    let (own, learn_s) = learn_on(&a.run, a.score_every, a.pairs)?;
    let fallback = own.total_parents() < a.min_parents;
    let own_masks = if fallback {
        box_masks(box_params.peak_fraction)
    } else {
        learned_masks(&own, true)
    };
    row(
        "v3c",
        "own_run".into(),
        &tally(&frames, &own_masks),
        own.total_parents(),
        fallback,
        learn_s,
    )?;
    std::fs::write(
        a.out.with_file_name(format!("{}.profile.json", a.label)),
        serde_json::to_vec(&own)?,
    )?;

    if !a.replicates.is_empty() {
        let mut sets: Vec<(String, Removed)> = Vec::new();
        let removed = |m: &[Vec<bool>]| -> Removed {
            frames
                .iter()
                .zip(m)
                .map(|(sf, keep)| {
                    (0..sf.flat.len())
                        .filter(|&p| !keep[p])
                        .map(|p| (sf.flat.frame_id, sf.flat.scan[p], sf.flat.tof[p]))
                        .collect()
                })
                .collect()
        };
        sets.push((a.label.clone(), removed(&learned_masks(&own, true))));
        for r in &a.replicates {
            let (prof, _) = learn_on(r, a.score_every, a.pairs)?;
            let name = r
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_default();
            sets.push((name, removed(&learned_masks(&prof, true))));
        }
        for i in 0..sets.len() {
            for j in i + 1..sets.len() {
                let (mut inter, mut union) = (0usize, 0usize);
                for (x, y) in sets[i].1.iter().zip(&sets[j].1) {
                    inter += x.intersection(y).count();
                    union += x.union(y).count();
                }
                let jac = inter as f64 / union.max(1) as f64;
                let t = Tally::default();
                row(
                    "agree",
                    format!("{}~{}:jaccard={jac:.4}", sets[i].0, sets[j].0),
                    &t,
                    0,
                    false,
                    0.0,
                )?;
            }
        }
    }
    Ok(())
}
