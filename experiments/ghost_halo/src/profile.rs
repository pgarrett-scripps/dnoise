//! Does a ghost follow its parent's mobility profile?
//!
//! Parents as in ghost.rs: ions of 3000 or more in MS1 frame A that are gone in
//! frame B about 30 s later. At a ghost offset, the points in A are ghosts plus
//! whatever else lies there. The points at the same place in B are only the latter,
//! so B compared with the parent's profile (from A) is the control.
//!
//! usage: profile NAME INPUT.d PAIRS OFFSET...
use dnoise::frame::FlatFrame;
use dnoise::tsr::{ConvertableDomain, FrameReader, MetadataReader};
use rayon::prelude::*;
use std::path::Path;

const R: i64 = 10; // scans either side of the apex
const N: usize = 2 * R as usize + 1;

struct S {
    off: Vec<usize>,
    t: Vec<u32>,
    i: Vec<u32>,
}
fn sorted(f: &FlatFrame) -> S {
    let mut v: Vec<_> = (0..f.len())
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
            let st = a + self.t[a..b].partition_point(|&x| (x as i64) < t - dt);
            for j in st..b {
                if self.t[j] as i64 > t + dt {
                    break;
                }
                g(u - s, self.i[j]);
            }
        }
    }
    fn max(&self, s: i64, t: i64, a: i64, b: i64) -> u32 {
        let mut m = 0;
        self.near(s, t, a, b, |_, i| m = m.max(i));
        m
    }
    /// Summed intensity per scan at `t +- dt`, without points of `cap` or more.
    fn profile(&self, s: i64, t: i64, dt: i64, cap: f64) -> [f64; N] {
        let mut p = [0.0; N];
        self.near(s, t, R, dt, |d, i| {
            if (i as f64) < cap {
                p[(d + R) as usize] += i as f64
            }
        });
        p
    }
}
fn corr(a: &[f64; N], b: &[f64; N]) -> f64 {
    let m = |x: &[f64; N]| x.iter().sum::<f64>() / N as f64;
    let (ma, mb) = (m(a), m(b));
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for k in 0..N {
        ab += (a[k] - ma) * (b[k] - mb);
        aa += (a[k] - ma).powi(2);
        bb += (b[k] - mb).powi(2);
    }
    if aa * bb > 0.0 {
        ab / (aa * bb).sqrt()
    } else {
        0.0
    }
}
fn centre(p: &[f64; N]) -> f64 {
    p.iter()
        .enumerate()
        .map(|(k, x)| (k as i64 - R) as f64 * x)
        .sum::<f64>()
        / p.iter().sum::<f64>()
}
#[derive(Default, Clone)]
struct Side {
    streaks: Vec<(f64, f64, f64)>, // correlation, centre difference, scans / parent scans
    points: f64,
    under_parent: f64,
    sum: Vec<f64>,
}
fn med(mut v: Vec<f64>, q: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    if v.is_empty() {
        f64::NAN
    } else {
        v[((v.len() - 1) as f64 * q) as usize]
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let input = Path::new(&a[2]);
    let np: usize = a[3].parse().unwrap();
    let offsets: Vec<i64> = a[4..].iter().map(|x| x.parse().unwrap()).collect();
    let mz = MetadataReader::new(input).unwrap().mz_converter;
    let rd = FrameReader::new(input).unwrap();
    let db = rusqlite::Connection::open_with_flags(
        input.join("analysis.tdf"),
        rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY,
    )
    .unwrap();
    let m: Vec<(usize, f64)> = db
        .prepare("select Id,Time from Frames where MsMsType=0 and NumPeaks>0 order by Id")
        .unwrap()
        .query_map([], |r| Ok((r.get::<_, i64>(0)? as usize - 1, r.get(1)?)))
        .unwrap()
        .map(|x| x.unwrap())
        .collect();
    let n = m.len();
    let pairs: Vec<(usize, usize)> = (0..np)
        .filter_map(|j| {
            let k = n / 4 + (2 * j + 1) * (n / 2) / (2 * np);
            let b = (k + 1..n).find(|&b| m[b].1 >= m[k].1 + 30.0)?;
            Some((m[k].0, m[b].0))
        })
        .collect();
    let parts: Vec<(usize, [f64; N], Vec<[Side; 2]>)> = pairs
        .par_iter()
        .map(|&(x, y)| {
            let get = |k: usize| sorted(&FlatFrame::from_frame(&rd.get(k).unwrap()));
            let (sa, sb) = (get(x), get(y));
            let mut ions = 0;
            let mut mean = [0.0; N];
            let mut out = vec![[Side::default(), Side::default()]; offsets.len()];
            for s in 0..sa.off.len() - 1 {
                for j in sa.off[s]..sa.off[s + 1] {
                    let (s, t, i) = (s as i64, sa.t[j] as i64, sa.i[j]);
                    if i < 3000
                        || sa.max(s, t, 2, 3) > i
                        || sb.max(s, t, 2, 3) as f64 >= 0.1 * i as f64
                    {
                        continue;
                    }
                    let q = mz.convert(t as f64);
                    let isotope = |d: i64| {
                        (1..=6).any(|z| {
                            [-2.0, -1.0, 1.0, 2.0, 3.0].iter().any(|k| {
                                let e = mz.invert(q + k * 1.00336 / z as f64) - t as f64;
                                (e.round() as i64 - d).abs() <= 4
                            })
                        })
                    };
                    let p = sa.profile(s, t, 3, f64::INFINITY);
                    ions += 1;
                    let total: f64 = p.iter().sum();
                    (0..N).for_each(|k| mean[k] += p[k] / total);
                    for (o, &d) in offsets.iter().enumerate() {
                        if isotope(d) {
                            continue;
                        }
                        for (side, f) in [&sa, &sb].into_iter().enumerate() {
                            let g = f.profile(s, t + d, 1, 0.3 * i as f64);
                            let r = &mut out[o][side];
                            r.sum.resize(N, 0.0);
                            let scans = g.iter().filter(|&&x| x > 0.0).count();
                            r.points += scans as f64;
                            r.under_parent +=
                                (0..N).filter(|&k| g[k] > 0.0 && p[k] > 0.0).count() as f64;
                            (0..N).for_each(|k| r.sum[k] += (g[k] > 0.0) as u8 as f64);
                            if scans >= 3 {
                                let width = p.iter().filter(|&&x| x > 0.0).count() as f64;
                                r.streaks.push((
                                    corr(&p, &g),
                                    centre(&g) - centre(&p),
                                    scans as f64 / width,
                                ));
                            }
                        }
                    }
                }
            }
            (ions, mean, out)
        })
        .collect();
    let ions: usize = parts.iter().map(|p| p.0).sum();
    println!("== {} ions {ions}", a[1]);
    for (o, d) in offsets.iter().enumerate() {
        println!("  offset {d:+}");
        for side in 0..2 {
            let mut t = Side {
                sum: vec![0.0; N],
                ..Default::default()
            };
            for (_, _, out) in &parts {
                let x = &out[o][side];
                t.points += x.points;
                t.under_parent += x.under_parent;
                t.streaks.extend(&x.streaks);
                x.sum.iter().enumerate().for_each(|(k, v)| t.sum[k] += v);
            }
            let col = |f: fn(&(f64, f64, f64)) -> f64| t.streaks.iter().map(f).collect::<Vec<_>>();
            let share = |f: &dyn Fn(&(f64, f64, f64)) -> bool| {
                100.0 * t.streaks.iter().filter(|x| f(x)).count() as f64
                    / t.streaks.len().max(1) as f64
            };
            println!(
                "    {}: streaks {:4} | corr median {:.2} (q25 {:.2}), >=0.7 {:3.0}% | |centre diff| median {:.2} q75 {:.2} scans, <=1 {:3.0}% | scans/parent {:.2} | points {:5} under parent {:3.0}%",
                ["ion there", "ion gone "][side],
                t.streaks.len(),
                med(col(|x| x.0), 0.5),
                med(col(|x| x.0), 0.25),
                share(&|x| x.0 >= 0.7),
                med(col(|x| x.1.abs()), 0.5),
                med(col(|x| x.1.abs()), 0.75),
                share(&|x| x.1.abs() <= 1.0),
                med(col(|x| x.2), 0.5),
                t.points,
                100.0 * t.under_parent / t.points.max(1.0)
            );
            let per: Vec<String> = t
                .sum
                .iter()
                .map(|x| format!("{:.2}", x / ions.max(1) as f64))
                .collect();
            println!(
                "      points per ion by scan from the apex: {}",
                per.join(" ")
            );
        }
    }
}
