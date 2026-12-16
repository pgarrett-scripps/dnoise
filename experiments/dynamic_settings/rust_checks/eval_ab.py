"""Checks A and B for the Rust auto mode (rules fixed by the lead, 2026-12-16 15:26).

A (port): on the frames dyn.py used, Rust est_far_i within 0.5 points of Python on
  every setting of all 30 counted runs, and the same pick at limit 90.
B (even frames): per-run Rust pick at limit 90 on evenly spaced frames; true_mean
  from dyn_even.py on the same frames. PASS = worst run true_mean >= 80 and no DIA
  run more than 5 points below the default (L5 gap2).
"""
import sys
from pathlib import Path

import pandas as pd

H = Path(__file__).parent
E = H.parent
LIMIT = 90.0


def pick(d, thr=LIMIT):
    ok = d[d.est_far_i >= thr]
    r = ok.loc[ok.pts.idxmin()] if len(ok) else d.loc[d.est_far_i.idxmax()]
    return int(r.L), int(r.gap)


def python_csv(n):
    for sub in ("pilot", "confirm"):
        f = E / sub / f"{n}.csv"
        if f.exists():
            return pd.read_csv(f)
    raise FileNotFoundError(n)


def check_a(runs):
    rows = []
    for n in runs:
        f = H / "a" / f"{n}.csv"
        if not f.exists():
            continue
        r = pd.read_csv(f)
        p = python_csv(n)
        m = p.merge(r, on=["L", "gap"], suffixes=("_py", "_rs"))
        de = (m.est_far_i_rs - m.est_far_i_py).abs()
        dp = (m.pts_rs - m.pts_py).abs()
        pp, pr = pick(p), pick(r.rename(columns={}))
        rows.append((n, len(m), de.max(), dp.max(), f"L{pp[0]}g{pp[1]}", f"L{pr[0]}g{pr[1]}", pp == pr))
    a = pd.DataFrame(rows, columns=["run", "settings", "max_d_est", "max_d_pts", "pick_py", "pick_rs", "same_pick"])
    a["pass"] = (a.max_d_est <= 0.5) & a.same_pick & (a.settings == 16)
    a.to_csv(H / "check_a.csv", index=False)
    print(a.round(3).to_string(index=False))
    ok = len(a) == len(runs) and a["pass"].all()
    print("CHECK A", "PASS" if ok else "FAIL", f"({len(a)}/{len(runs)} runs)")
    return ok


def check_b(runs):
    rows = []
    for n in runs:
        fr, fp = H / "b" / f"rust_{n}.csv", H / "b" / f"{n}.csv"
        if not (fr.exists() and fp.exists()):
            continue
        r, p = pd.read_csv(fr), pd.read_csv(fp)
        L, g = pick(r)
        t = p.set_index(["L", "gap"])
        old = python_csv(n)
        oL, og = pick(old)
        rows.append({
            "run": n, "mode": p["mode"].iloc[0], "pick": f"L{L}g{g}",
            "pts": t.loc[(L, g), "pts"], "est_rs": r.set_index(["L", "gap"]).loc[(L, g), "est_far_i"],
            "true_mean": t.loc[(L, g), "true_mean"], "default_true_mean": t.loc[(5, 2), "true_mean"],
            "default_pts": t.loc[(5, 2), "pts"],
            "pilot_pick": f"L{oL}g{og}", "pilot_pick_true_mean": old.set_index(["L", "gap"]).loc[(oL, og), "true_mean"],
        })
    b = pd.DataFrame(rows)
    b["vs_default"] = b.true_mean - b.default_true_mean
    b.to_csv(H / "check_b.csv", index=False)
    pd.set_option("display.width", 220)
    print(b.round(1).to_string(index=False))
    worst = b.true_mean.min()
    dia = b[b["mode"] == "dia"].vs_default.min()
    print(f"worst {worst:.1f} ({b.loc[b.true_mean.idxmin(), 'run']}), average {b.true_mean.mean():.1f}, "
          f"pilot/confirm picks worst {b.pilot_pick_true_mean.min():.1f} average {b.pilot_pick_true_mean.mean():.1f}, "
          f"default worst {b.default_true_mean.min():.1f} average {b.default_true_mean.mean():.1f}, "
          f"worst DIA vs default {dia:+.1f}")
    ok = len(b) == len(runs) and worst >= 80 and dia >= -5
    print("CHECK B", "PASS" if ok else "FAIL", f"({len(b)}/{len(runs)} runs)")
    return ok


if __name__ == "__main__":
    runs = [ln.split("\t")[0] for ln in (H / "runs.tsv").read_text().splitlines() if ln]
    which = sys.argv[1:] or ["a", "b"]
    if "a" in which:
        check_a(runs)
    if "b" in which:
        check_b(runs)
