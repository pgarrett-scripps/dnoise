"""Experiment A (isotope rescue): score every arm against the lead's pass rule.

Inputs, from run_arm.sh and sage_arm.sh under WORK/results/<arm>/:
  sizes.tsv        MS1 points and frame-binary bytes of each denoised run
  areas/<run>.csv  precursor_area output (raw vs denoised MS1 area per precursor)
  sage/            Sage results.sage.tsv and lfq.tsv for the six SCP runs
The original arm's Sage search is the paper's (results/platforms/lowinput_search/
original), same Sage build, config and FASTA, so it is reused, not rerun.

Per run and arm: Sage PSMs, peptides and LFQ-quantified precursors at 1% FDR
(as 79j_lowinput_search.py counts them), frame-binary and MS1-point reduction,
precursor retention and the median log2 area shift of retained precursors (as
79i_lowinput_relaxed.py computes them).

Pass rule (fixed before the run): on at least 5 of 6 SCP runs, rescue's LFQ
count lies above the trade-off line through default, len3, gap4 and len3gap4
at rescue's binary reduction, and rescue's median log2 area shift is no worse
than that line's at the same reduction. The line is piecewise linear in binary
reduction through the upper envelope of the four arms; a rescue reduction
outside the arms' range is reported as out of range, which does not pass.

  usage: python3 score.py   (writes results/*.csv next to this file)
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = Path.home() / "Data/scratch/dnoise_iso_rescue/results"
RAW = Path.home() / "Data/dnoise/data/platforms/raw"
ORIGINAL = Path.home() / "Repos/d_noise-paper/paper/analysis/results/platforms/lowinput_search/original"
OUT = HERE / "results"
ARMS = ["default", "len3", "gap4", "len3gap4", "rescue"]
TRADEOFF = ["default", "len3", "gap4", "len3gap4"]
FDR = 0.01
SCP = {
    "scp_tcell_1": "TCell_1C_20A_I50_L25_Slot1-48_1_2740.d",
    "scp_tcell_5": "TCell_5C_22B_I50_L25_Slot1-37_1_2722.d",
    "scp_tcell_40": "TCell_40C_23H_I50_L25_Slot1-41_1_2726.d",
    "scp_hela_10ng": "HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d",
    "scp_hela_1ng": "HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d",
    "scp_hela_156pg": "HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d",
}
CONTROLS = {
    "ultra_hye_5min": "LFQ_Ultra_PASEF_5min_250pg_Condition_A_REP1.d",
    "ultra_hye_15min": "LFQ_Ultra_PASEF_15min_250pg_Condition_A_REP1.d",
    "ht_hela_50ng": "AD_MS_036_AV1_S3-H1_1_6077.d",
    "pro_a549": "CAD20211212chenc_WOSP00101_DDA_60min_A549_rep1_1_Slot1-10_1_3152.d",
    "pro2_hela_coli_1to1": "250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d",
}


def raw_sizes(d: str) -> tuple[int, int]:
    c = sqlite3.connect(f"file:{RAW / d / 'analysis.tdf'}?mode=ro", uri=True)
    (pts,) = c.execute("SELECT SUM(NumPeaks) FROM Frames WHERE MsMsType = 0").fetchone()
    return int(pts), (RAW / d / "analysis.tdf_bin").stat().st_size


def area_metrics(csv: Path) -> dict:
    a = pd.read_csv(csv)
    signal = a[a.area_original > 0]
    both = signal[signal.area_denoised > 0]
    low = signal[signal.area_original <= signal.area_original.quantile(0.25)]
    return {
        "retained_pct": 100 * len(both) / len(signal),
        "q1_retained_pct": 100 * (low.area_denoised > 0).mean(),
        "median_log2_ratio": float(np.median(np.log2(both.area_denoised / both.area_original))),
    }


def sage_counts(res: Path) -> pd.DataFrame:
    r = pd.read_csv(res / "results.sage.tsv", sep="\t")
    r = r[r.label == 1]
    rows = {}
    for f, g in r.groupby("filename"):
        rows[Path(f).name] = {"psms": int((g.spectrum_q <= FDR).sum()),
                              "peptides": g[g.peptide_q <= FDR].peptide.nunique()}
    q = pd.read_csv(res / "lfq.tsv", sep="\t")
    q = q[(q.q_value <= FDR) & ~q.proteins.str.contains("rev_")]
    for col in q.columns:
        if Path(col).name in rows:
            rows[Path(col).name]["lfq_quantified"] = int((q[col] > 0).sum())
    return pd.DataFrame.from_dict(rows, orient="index")


def table() -> pd.DataFrame:
    rows = []
    sage = {arm: sage_counts(WORK / arm / "sage") for arm in ARMS}
    sage["original"] = sage_counts(ORIGINAL)
    for group, runs in (("scp", SCP), ("control", CONTROLS)):
        for label, d in runs.items():
            raw_pts, raw_bytes = raw_sizes(d)
            if group == "scp":
                rows.append({"label": label, "group": group, "arm": "original",
                             **sage["original"].loc[d].to_dict(),
                             "binary_removed_pct": 0.0, "ms1_points_removed_pct": 0.0,
                             "retained_pct": 100.0, "q1_retained_pct": 100.0,
                             "median_log2_ratio": 0.0})
            for arm in ARMS:
                s = pd.read_csv(WORK / arm / "sizes.tsv", sep="\t").set_index("run").loc[d]
                row = {"label": label, "group": group, "arm": arm,
                       "binary_removed_pct": 100 * (1 - s.binary_bytes / raw_bytes),
                       "ms1_points_removed_pct": 100 * (1 - s.ms1_points / raw_pts),
                       "denoise_seconds": s.seconds,
                       **area_metrics(WORK / arm / "areas" / f"{d.removesuffix('.d')}.csv")}
                if group == "scp":
                    row.update(sage[arm].loc[d].to_dict())
                rows.append(row)
    return pd.DataFrame(rows)


def on_tradeoff(points: pd.DataFrame, x: float, col: str) -> float:
    """`col` on the upper envelope of the trade-off arms at binary reduction x."""
    p = points.sort_values("binary_removed_pct")
    xs, ys = p.binary_removed_pct.to_numpy(), p[col].to_numpy()
    if not xs[0] <= x <= xs[-1]:
        return float("nan")
    # Upper envelope: best value reachable at any reduction >= x along the line.
    env = np.maximum.accumulate(ys[::-1])[::-1]
    return float(np.interp(x, xs, env))


def verdict(t: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for label in SCP:
        g = t[(t.label == label)]
        trade = g[g.arm.isin(TRADEOFF)]
        r = g[g.arm == "rescue"].iloc[0]
        lfq_line = on_tradeoff(trade, r.binary_removed_pct, "lfq_quantified")
        shift_line = on_tradeoff(trade, r.binary_removed_pct, "median_log2_ratio")
        rows.append({"label": label,
                     "rescue_binary_removed_pct": r.binary_removed_pct,
                     "rescue_lfq": r.lfq_quantified, "tradeoff_lfq": lfq_line,
                     "rescue_log2_shift": r.median_log2_ratio, "tradeoff_log2_shift": shift_line,
                     "lfq_above": bool(r.lfq_quantified > lfq_line),
                     "shift_no_worse": bool(r.median_log2_ratio >= shift_line),
                     "in_range": not np.isnan(lfq_line)})
    v = pd.DataFrame(rows)
    v["pass_run"] = v.lfq_above & v.shift_no_worse & v.in_range
    return v


def main() -> None:
    OUT.mkdir(exist_ok=True)
    t = table()
    t.round(4).to_csv(OUT / "iso_rescue_arms.csv", index=False)
    v = verdict(t)
    v.round(4).to_csv(OUT / "iso_rescue_verdict.csv", index=False)
    cols = ["label", "arm", "lfq_quantified", "psms", "binary_removed_pct",
            "ms1_points_removed_pct", "retained_pct", "q1_retained_pct",
            "median_log2_ratio", "denoise_seconds"]
    print(t[[c for c in cols if c in t]].round(2).to_string(index=False))
    print()
    print(v.round(3).to_string(index=False))
    n = int(v.pass_run.sum())
    print(f"\nPASS {n}/6 SCP runs (needs >= 5): {'PASS' if n >= 5 else 'FAIL'}")


if __name__ == "__main__":
    main()
