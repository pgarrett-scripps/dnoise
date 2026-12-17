"""Check C: auto mode on real Sage searches, DDA only (rule fixed by the lead, 2026-12-16 15:26).

Arms: original, default, auto, and the length/gap line (default, len3, gap4,
len3gap4: upper envelope in binary reduction, interpolated, never extrapolated).
Cached arms are reused: experiment C (~/.cache/dnoise_learned_score) for ultra,
ht and dda5, experiment A (~/Data/scratch/dnoise_iso_rescue) and the paper's
lowinput_search/original for scp. Every arm of a group is one Sage search over
all runs of the group (FDR per arm).

Metrics per run (as experiment C): lfq = LFQ-quantified precursors at 1% q, no
decoys. faithful = share of precursors quantified in the original search that are
still quantified within 0.5 log2 of their original area.

PASS =
 1. on every low-input run (LOW), auto lfq >= default lfq and auto faithful >=
    default faithful;
 2. dda5 (one setting for the six runs): auto lfq >= 99% of default lfq on every
    run, and the earlier rule: per-species median log2(A/B) of protein
    intensities no further from the original's than the line arm nearest in mean
    binary reduction, median protein CV no worse than that arm's by more than 0.005.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
C = Path.home() / ".cache/dnoise_learned_score"
A = Path.home() / "Data/scratch/dnoise_iso_rescue/results"
SCP_ORIGINAL = Path("/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/results/platforms/lowinput_search/original")
W = Path.home() / ".cache/dnoise_dynamic/c"
LINE = ["default", "len3", "gap4", "len3gap4"]
LOW = ["ultra_hye_5min", "ultra_hye_15min", "scp_hela_156pg", "scp_hela_1ng", "scp_tcell_1", "ht_hela_10ng"]
FDR = 0.01
RUNS = pd.read_csv(H / "runs.tsv", sep="\t")
AUTO = pd.read_csv(W / "sizes.tsv", sep="\t").drop_duplicates("label", keep="last").set_index("label")
C_SIZES = pd.read_csv(C / "sizes.tsv", sep="\t").drop_duplicates(["label", "arm"], keep="last").set_index(["label", "arm"])


def sage_dir(group: str, arm: str) -> Path:
    if arm == "auto":
        return W / "sage" / group / "auto"
    if group == "scp":
        return SCP_ORIGINAL if arm == "original" else A / arm / "sage"
    return C / "sage" / group / arm


def lfq(group: str, arm: str) -> pd.DataFrame:
    q = pd.read_csv(sage_dir(group, arm) / "lfq.tsv", sep="\t")
    q = q[(q.q_value <= FDR) & ~q.proteins.str.contains("rev_")]
    q.columns = [Path(c).name if c.endswith(".d") else c for c in q.columns]
    return q.set_index(["peptide", "charge"])


def binary_bytes(group: str, arm: str, label: str, d: str) -> float:
    if arm == "auto":
        return AUTO.loc[label, "bytes"]
    if group == "scp":
        return pd.read_csv(A / arm / "sizes.tsv", sep="\t").set_index("run").loc[d, "binary_bytes"]
    return C_SIZES.loc[(label, arm), "bytes"]


def on_line(points: pd.DataFrame, x: float, col: str) -> float:
    p = points.sort_values("reduction")
    xs, ys = p.reduction.to_numpy(), p[col].to_numpy()
    if not xs[0] <= x <= xs[-1]:
        return float("nan")
    env = np.maximum.accumulate(ys[::-1])[::-1]
    return float(np.interp(x, xs, env))


def table() -> pd.DataFrame:
    rows = []
    for group, g in RUNS.groupby("group", sort=False):
        orig = lfq(group, "original")
        for arm in LINE + ["auto"]:
            q = lfq(group, arm)
            for r in g.itertuples():
                d = Path(r.path).name
                raw = (Path(r.path) / "analysis.tdf_bin").stat().st_size
                o = orig[d][orig[d] > 0]
                x = q[d].reindex(o.index).fillna(0)
                ratio = np.log2(x[x > 0] / o[x > 0])
                rows.append({"group": group, "label": r.label, "arm": arm,
                             "setting": f"L{AUTO.loc[r.label, 'L']}g{AUTO.loc[r.label, 'gap']}" if arm == "auto" else arm,
                             "reduction": 100 * (1 - binary_bytes(group, arm, r.label, d) / raw),
                             "lfq": int((q[d] > 0).sum()), "lfq_original": int((orig[d] > 0).sum()),
                             "faithful": 100 * (ratio.abs() <= 0.5).sum() / len(o)})
    t = pd.DataFrame(rows)
    for col in ("faithful", "lfq"):
        t[f"{col}_line"] = [on_line(t[(t.label == r.label) & t.arm.isin(LINE)], r.reduction, col) for r in t.itertuples()]
    return t


def proteins(arm: str, files: dict[str, str]) -> pd.DataFrame:
    q = lfq("dda5", arm).reset_index()
    sp = q.proteins.str.findall(r"_(HUMAN|YEAST|ECOLI)\b").map(set)
    q = q[sp.map(len) == 1].assign(species=sp[sp.map(len) == 1].map(lambda s: next(iter(s))))
    return q.groupby(["proteins", "species"])[list(files)].sum().rename(columns=files)


def dda5(t: pd.DataFrame) -> pd.DataFrame:
    g = RUNS[RUNS.group == "dda5"]
    files = {Path(r.path).name: r.label for r in g.itertuples()}
    a = [v for v in files.values() if "_A" in v]
    b = [v for v in files.values() if "_B" in v]
    rows = []
    for arm in ["original"] + LINE + ["auto"]:
        p = proteins(arm, files)
        full = p[(p[a] > 0).all(axis=1) & (p[b] > 0).all(axis=1)]
        ratio = np.log2(full[a].mean(axis=1) / full[b].mean(axis=1))
        cv = []
        for cond in (a, b):
            x = p[(p[cond] > 0).all(axis=1)][cond]
            cv.append(x.std(axis=1, ddof=1) / x.mean(axis=1))
        row = {"arm": arm, "proteins_ratio": len(full), "median_cv": float(pd.concat(cv).median()),
               "reduction": float(t[(t.group == "dda5") & (t.arm == arm)].reduction.mean()) if arm != "original" else 0.0}
        for sp in ("HUMAN", "YEAST", "ECOLI"):
            row[f"log2AB_{sp}"] = float(ratio[full.index.get_level_values("species") == sp].median())
        rows.append(row)
    s = pd.DataFrame(rows).set_index("arm")
    for sp in ("HUMAN", "YEAST", "ECOLI"):
        s[f"dev_{sp}"] = (s[f"log2AB_{sp}"] - s.loc["original", f"log2AB_{sp}"]).abs()
    return s


def main() -> None:
    t = table()
    t.round(4).to_csv(H / "check_c_arms.csv", index=False)
    pd.set_option("display.width", 220)
    au = t[t.arm == "auto"].set_index("label")
    de = t[t.arm == "default"].set_index("label")
    out = au[["group", "setting", "reduction", "lfq", "faithful", "lfq_line", "faithful_line"]].copy()
    out["default_reduction"] = de.reduction
    out["default_lfq"] = de.lfq
    out["default_faithful"] = de.faithful
    out["lfq_vs_default_pct"] = 100 * (out.lfq / out.default_lfq - 1)
    out["faithful_vs_default_pp"] = out.faithful - out.default_faithful
    out["lfq_vs_line_pct"] = 100 * (out.lfq / out.lfq_line - 1)
    out["faithful_vs_line_pp"] = out.faithful - out.faithful_line
    out.round(3).to_csv(H / "check_c_auto.csv")
    print(out.round(2).to_string())
    v = {}
    low = out.loc[LOW]
    v["low-input: auto LFQ >= default on every run"] = bool((low.lfq >= low.default_lfq).all())
    v["low-input: auto faithful >= default on every run"] = bool((low.faithful >= low.default_faithful).all())
    d5 = out[out.group == "dda5"]
    v["dda5: auto LFQ >= 99% of default on every run"] = bool((d5.lfq >= 0.99 * d5.default_lfq).all())
    s = dda5(t)
    s.round(4).to_csv(H / "check_c_dda5.csv")
    print(s.round(4).to_string())
    near = (s.loc[LINE].reduction - s.loc["auto"].reduction).abs().idxmin()
    v[f"dda5: species ratios no further from original than {near}"] = all(
        s.loc["auto", f"dev_{sp}"] <= s.loc[near, f"dev_{sp}"] for sp in ("HUMAN", "YEAST", "ECOLI"))
    v[f"dda5: protein CV within 0.005 of {near}"] = bool(s.loc["auto", "median_cv"] <= s.loc[near, "median_cv"] + 0.005)
    for k, x in v.items():
        print(("PASS " if x else "FAIL ") + k)
    print("CHECK C", "PASS" if all(v.values()) else "FAIL")
    pd.Series(v).to_csv(H / "check_c_verdict.csv", header=["pass"])


if __name__ == "__main__":
    main()
