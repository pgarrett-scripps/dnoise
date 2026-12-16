"""Experiment C verdict: does the learned point score hold on runs it has not seen?

Per group (runs.tsv), every arm was searched with Sage in one search per arm
(sage.sh). Per run and arm:
  binary reduction  1 - frame-binary bytes / raw bytes (sizes.tsv)
  lfq               LFQ-quantified precursors at 1% q, no decoys (as 79j)
  faithful          share of precursors quantified in the ORIGINAL search that
                    are still quantified within 0.5 log2 of their original
                    area (the lead's faith.py)
  pick shift        median log2 area shift of instrument-picked precursors
                    (precursor_area; reported, not gating)
The length/gap line is the upper envelope of default, len3, gap4 and len3gap4
in binary reduction (as experiment A's score.py), interpolated, never
extrapolated.

Rule (fixed by the lead before the run):
 1. self_len3 and self_mid: faithful above the line on every run, by at least
    3 pp on the two 250 pg runs (ultra_hye_*);
 2. LFQ count no more than 0.5% below the line on any run;
 3. random_len3 faithful below the line on every run (else the metric is not
    trustworthy);
 4. dda5: per-species median log2(A/B) of protein intensities no further from
    the original's than the length/gap arm nearest in mean binary reduction,
    and median protein CV no worse than that arm's by more than 0.005.
Proteins: Sage protein groups of one species (HUMAN, YEAST or ECOLI), intensity
the sum of their peptides' LFQ values, quantified in all three replicates of a
condition (CV) or of both conditions (ratio).

usage: python eval_c.py   (writes results/ next to this file)
"""
from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
W = Path.home() / ".cache/dnoise_learned_score"
OUT = H / "results"
LINE = ["default", "len3", "gap4", "len3gap4"]
TEST = ["self_len3", "self_mid", "random_len3"]
FDR = 0.01
RUNS = pd.read_csv(H / "runs.tsv", sep="\t")


def lfq(group: str, arm: str) -> pd.DataFrame:
    q = pd.read_csv(W / "sage" / group / arm / "lfq.tsv", sep="\t")
    q = q[(q.q_value <= FDR) & ~q.proteins.str.contains("rev_")]
    q.columns = [Path(c).name if c.endswith(".d") else c for c in q.columns]
    return q.set_index(["peptide", "charge"])


def area_shift(arm: str, label: str) -> float:
    a = pd.read_csv(W / "areas" / arm / f"{label}.csv")
    both = a[(a.area_original > 0) & (a.area_denoised > 0)]
    return float(np.median(np.log2(both.area_denoised / both.area_original)))


def on_line(points: pd.DataFrame, x: float, col: str) -> float:
    p = points.sort_values("reduction")
    xs, ys = p.reduction.to_numpy(), p[col].to_numpy()
    if not xs[0] <= x <= xs[-1]:
        return float("nan")
    env = np.maximum.accumulate(ys[::-1])[::-1]
    return float(np.interp(x, xs, env))


def table() -> pd.DataFrame:
    sizes = pd.read_csv(W / "sizes.tsv", sep="\t").drop_duplicates(["label", "arm"], keep="last").set_index(["label", "arm"])
    rows = []
    for group, g in RUNS.groupby("group", sort=False):
        orig = lfq(group, "original")
        for arm in LINE + TEST:
            q = lfq(group, arm)
            for r in g.itertuples():
                d = Path(r.path).name
                raw_bytes = (Path(r.path) / "analysis.tdf_bin").stat().st_size
                o = orig[d][orig[d] > 0]
                x = q[d].reindex(o.index).fillna(0)
                ratio = np.log2(x[x > 0] / o[x > 0])
                rows.append({"group": group, "label": r.label, "arm": arm,
                             "reduction": 100 * (1 - sizes.loc[(r.label, arm), "bytes"] / raw_bytes),
                             "lfq": int((q[d] > 0).sum()), "lfq_original": int((orig[d] > 0).sum()),
                             "faithful": 100 * (ratio.abs() <= 0.5).sum() / len(o),
                             "pick_shift": area_shift(arm, r.label)})
    t = pd.DataFrame(rows)
    for col in ("faithful", "lfq", "pick_shift"):
        t[f"{col}_line"] = [on_line(t[(t.label == r.label) & t.arm.isin(LINE)], r.reduction, col)
                            for r in t.itertuples()]
    t["faithful_gain_pp"] = t.faithful - t.faithful_line
    t["lfq_vs_line_pct"] = 100 * (t.lfq / t.lfq_line - 1)
    return t


def proteins(group: str, arm: str, files: dict[str, str]) -> pd.DataFrame:
    q = lfq(group, arm).reset_index()
    sp = q.proteins.str.findall(r"_(HUMAN|YEAST|ECOLI)\b").map(set)
    q = q[sp.map(len) == 1].assign(species=sp[sp.map(len) == 1].map(lambda s: next(iter(s))))
    cols = list(files)
    p = q.groupby(["proteins", "species"])[cols].sum()
    return p.rename(columns=files)


def dda5(t: pd.DataFrame) -> pd.DataFrame:
    g = RUNS[RUNS.group == "dda5"]
    files = {Path(r.path).name: r.label for r in g.itertuples()}
    A = [l for l in files.values() if "_A" in l]
    B = [l for l in files.values() if "_B" in l]
    rows = []
    for arm in ["original"] + LINE + TEST:
        p = proteins("dda5", arm, files)
        full = p[(p[A] > 0).all(axis=1) & (p[B] > 0).all(axis=1)]
        ratio = np.log2(full[A].mean(axis=1) / full[B].mean(axis=1))
        cv = []
        for cond in (A, B):
            x = p[(p[cond] > 0).all(axis=1)][cond]
            cv.append(x.std(axis=1, ddof=1) / x.mean(axis=1))
        row = {"arm": arm, "proteins_ratio": len(full), "median_cv": float(pd.concat(cv).median()),
               "reduction": float(t[(t.group == "dda5") & (t.arm == arm)].reduction.mean()) if arm != "original" else 0.0}
        for sp in ("HUMAN", "YEAST", "ECOLI"):
            row[f"log2AB_{sp}"] = float(ratio[full.index.get_level_values("species") == sp].median())
        rows.append(row)
    s = pd.DataFrame(rows).set_index("arm")
    o = s.loc["original"]
    for sp in ("HUMAN", "YEAST", "ECOLI"):
        s[f"dev_{sp}"] = (s[f"log2AB_{sp}"] - o[f"log2AB_{sp}"]).abs()
    out = []
    for arm in TEST:
        near = (s.loc[LINE].reduction - s.loc[arm].reduction).abs().idxmin()
        ok_ratio = all(s.loc[arm, f"dev_{sp}"] <= s.loc[near, f"dev_{sp}"] for sp in ("HUMAN", "YEAST", "ECOLI"))
        ok_cv = s.loc[arm, "median_cv"] <= s.loc[near, "median_cv"] + 0.005
        out.append({"arm": arm, "nearest_line_arm": near, "ratio_ok": ok_ratio, "cv_ok": ok_cv})
    return s.reset_index().merge(pd.DataFrame(out), on="arm", how="left")


def main() -> None:
    OUT.mkdir(exist_ok=True)
    t = table()
    t.round(4).to_csv(OUT / "c_arms.csv", index=False)
    test = t[t.arm.isin(TEST)]
    print(test[["label", "arm", "reduction", "faithful", "faithful_line", "faithful_gain_pp", "lfq",
                "lfq_line", "lfq_vs_line_pct", "pick_shift", "pick_shift_line"]].round(2).to_string(index=False))
    verdict = {}
    for arm in ("self_len3", "self_mid"):
        a = test[test.arm == arm]
        ultra = a[a.label.str.startswith("ultra_hye")]
        verdict[f"{arm}: faithful above line every run"] = bool((a.faithful_gain_pp > 0).all())
        verdict[f"{arm}: >= 3 pp on both 250 pg runs"] = bool((ultra.faithful_gain_pp >= 3).all())
        verdict[f"{arm}: LFQ no more than 0.5% below line"] = bool((a.lfq_vs_line_pct >= -0.5).all())
    r = test[test.arm == "random_len3"]
    verdict["random_len3 below line every run"] = bool((r.faithful_gain_pp < 0).all())
    if (RUNS.group == "dda5").any() and (W / "sage/dda5/self_len3/lfq.tsv").exists():
        q = dda5(t)
        q.round(4).to_csv(OUT / "c_dda5.csv", index=False)
        print(q.round(4).to_string(index=False))
        for row in q[q.arm.isin(["self_len3", "self_mid"])].itertuples():
            verdict[f"{row.arm}: dda5 species ratios vs {row.nearest_line_arm}"] = bool(row.ratio_ok)
            verdict[f"{row.arm}: dda5 protein CV vs {row.nearest_line_arm}"] = bool(row.cv_ok)
    for k, v in verdict.items():
        print(("PASS " if v else "FAIL ") + k)
    print("OVERALL", "PASS" if all(verdict.values()) else "FAIL")
    pd.Series(verdict).to_csv(OUT / "c_verdict.csv", header=["pass"])


if __name__ == "__main__":
    main()
