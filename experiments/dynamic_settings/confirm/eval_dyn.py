"""Evaluate the frozen label-free setting picker on the confirm runs.

Rules fixed by the lead before any confirm run finished (brief 2026-12-16 15:16):
  picker: per run, fewest kept points among L x gap with est_far_i >= thr, else highest est_far_i
  thresholds: 85 and 90, both reported
  answer key: a run counts only if non-empty share of real boxes >= 1.5 x shifted share
  PASS at both thresholds, vs fixed settings interpolated to the same mean kept points:
    worst-run true_mean >= fixed + 5, average true_mean >= fixed - 1
Fixed comparator: each gap line (gap 2, gap 4) over L, each run's true_mean linearly
interpolated at the L where the mean kept points over the counted runs equals the
picker's mean. The better gap line is used for each criterion (strictest for the picker).
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).parent
THRS = (85, 90)
LINE = re.compile(r"^(\S+): .*nonempty real (\d+)% shifted (\d+)%")


def key():
    rows = []
    for f in sorted((H / "logs").glob("*.log")):
        for ln in f.read_text().splitlines():
            m = LINE.match(ln)
            if m:
                n, r, s = m.group(1), int(m.group(2)), int(m.group(3))
                rows.append((n, r, s, r >= 1.5 * s))
    return pd.DataFrame(rows, columns=["run", "nonempty_real", "nonempty_shifted", "counted"])


def pick(d, thr):
    ok = d[d.est_far_i >= thr]
    return ok.loc[ok.pts.idxmin()] if len(ok) else d.loc[d.est_far_i.idxmax()]


def fixed_at(df, runs, target):
    """Per gap line: per-run true_mean interpolated where mean pts over runs == target."""
    out = {}
    for g, d in df[df.run.isin(runs)].groupby("gap"):
        tm = d.pivot(index="L", columns="run", values="true_mean")[runs]
        mp = d.groupby("L").pts.mean().loc[tm.index].values  # decreasing in L
        if not (mp.min() <= target <= mp.max()):
            out[g] = None
            continue
        x = np.interp(target, mp[::-1], np.arange(len(mp))[::-1].astype(float))
        i = int(np.floor(x))
        j = min(i + 1, len(mp) - 1)
        w = x - i
        v = (1 - w) * tm.iloc[i].values + w * tm.iloc[j].values
        out[g] = pd.Series(v, index=runs)
    return out


def main():
    df = pd.concat([pd.read_csv(f) for f in sorted(H.glob("*.csv")) if f.name not in ("picks.csv", "verdict.csv", "key.csv", "est_error.csv")], ignore_index=True)
    k = key()
    k.to_csv(H / "key.csv", index=False)
    runs = [r for r in k[k.counted].run if r in set(df.run)]
    print("answer key:\n" + k.to_string(index=False))
    print("excluded:", ", ".join(k[~k.counted].run) or "none")
    picks, verdict = [], []
    for thr in THRS:
        p = pd.DataFrame([pick(df[df.run == r].reset_index(drop=True), thr) for r in runs]).reset_index(drop=True)
        p["thr"] = thr
        picks.append(p)
        P = p.pts.mean()
        fx = fixed_at(df, runs, P)
        pt = p.set_index("run").true_mean.loc[runs]
        res = {"thr": thr, "mean_pts": P, "pick_worst": pt.min(), "pick_avg": pt.mean(),
               "pick_worst_run": pt.idxmin()}
        for g, v in fx.items():
            res[f"gap{g}_worst"] = None if v is None else v.min()
            res[f"gap{g}_avg"] = None if v is None else v.mean()
        fw = max(v.min() for v in fx.values() if v is not None)
        fa = max(v.mean() for v in fx.values() if v is not None)
        res.update(fixed_worst=fw, fixed_avg=fa, d_worst=pt.min() - fw, d_avg=pt.mean() - fa)
        res["pass"] = bool(res["d_worst"] >= 5 and res["d_avg"] >= -1)
        verdict.append(res)
    picks = pd.concat(picks, ignore_index=True)
    picks.to_csv(H / "picks.csv", index=False)
    v = pd.DataFrame(verdict)
    v.to_csv(H / "verdict.csv", index=False)
    pd.set_option("display.width", 200)
    print(picks[["thr", "run", "mode", "L", "gap", "pts", "est_far_i", "true_mean"]].round(1).to_string(index=False))
    print(v.round(2).T.to_string())
    e = []
    for mode, d in df[df.run.isin(runs)].groupby("mode"):
        err = d.est_far_i - d.true_mean
        row = {"mode": mode, "scope": "all settings", "n": len(d), "mae": err.abs().mean(), "largest_miss": err.loc[err.abs().idxmax()]}
        e.append(row)
        for thr in THRS:
            q = picks[(picks.thr == thr) & (picks["mode"] == mode)]
            er = q.est_far_i - q.true_mean
            e.append({"mode": mode, "scope": f"picked thr {thr}", "n": len(q), "mae": er.abs().mean(), "largest_miss": er.loc[er.abs().idxmax()] if len(q) else np.nan})
    e = pd.DataFrame(e)
    e.to_csv(H / "est_error.csv", index=False)
    print(e.round(2).to_string(index=False))
    print("OVERALL", "PASS" if v["pass"].all() else "FAIL")


if __name__ == "__main__":
    sys.exit(main())
