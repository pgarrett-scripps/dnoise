"""Score the constant-background test (rule in README.md). Writes results.csv.

lfq: precursors quantified in the run, LFQ q-value <= 0.01, no decoys (as check C).
ids: distinct precursors (peptide, charge) of the run with a PSM at spectrum q <= 0.01.
shift: median log2 of the area against the original search's, over precursors
quantified in both.
"""
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parent
W = Path.home() / ".cache/dnoise_background"
ORIGINAL = {
    "ultra": Path.home() / ".cache/dnoise_learned_score/sage/ultra/original",
    "scp": Path("/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/results/platforms/lowinput_search/original"),
}
SCORED = ["scp_hela_156pg", "scp_hela_1ng", "scp_hela_10ng", "scp_tcell_1", "scp_tcell_40", "ultra_hye_5min"]
ARMS = ["auto", "auto_bg", "control"]


def search(d: Path) -> tuple[pd.DataFrame, pd.Series]:
    q = pd.read_csv(d / "lfq.tsv", sep="\t")
    q = q[(q.q_value <= 0.01) & ~q.proteins.str.contains("rev_")]
    q.columns = [Path(c).name if c.endswith(".d") else c for c in q.columns]
    r = pd.read_csv(d / "results.sage.tsv", sep="\t", usecols=["peptide", "charge", "filename", "label", "spectrum_q"])
    r = r[(r.label == 1) & (r.spectrum_q <= 0.01)].drop_duplicates(["peptide", "charge", "filename"])
    return q.set_index(["peptide", "charge"]), r.groupby(r.filename.map(lambda f: Path(f).name)).size()


sizes = pd.concat([pd.read_csv(f, sep="\t", header=None) for f in sorted((W / "sizes").glob("*.tsv"))])
sizes.columns = ["label", "group", "arm", "L", "gap", "ms1", "bytes"]
sizes = sizes.set_index(["label", "arm"])
rows = []
for group, g in pd.read_csv(H / "runs.tsv", sep="\t").groupby("group", sort=False):
    orig, orig_ids = search(ORIGINAL[group])
    for arm in ["original", *ARMS]:
        q, ids = (orig, orig_ids) if arm == "original" else search(W / "sage" / group / arm)
        for r in g.itertuples():
            d = Path(r.path).name
            o = orig[d][orig[d] > 0]
            x = q[d].reindex(o.index).fillna(0)
            row = {"label": r.label, "arm": arm, "scored": r.label in SCORED, "lfq": int((q[d] > 0).sum()),
                   "ids": int(ids.get(d, 0)), "shift": float(np.log2(x[x > 0] / o[x > 0]).median())}
            if arm != "original":
                s = sizes.loc[(r.label, arm)]
                row |= {"setting": f"L{s.L}g{s.gap}", "ms1": int(s.ms1), "bytes": int(s.bytes)}
            rows.append(row)
t = pd.DataFrame(rows)
t.round(4).to_csv(H / "results.csv", index=False)
v = t.pivot(index="label", columns="arm", values="lfq")
m = t.pivot(index="label", columns="arm", values="ms1")
o = pd.DataFrame({"scored": v.index.isin(SCORED), "removed_pct": 100 * (1 - m.auto_bg / m.auto),
                  "control_removed_pct": 100 * (1 - m.control / m.auto),
                  "lfq_vs_auto_pct": 100 * (v.auto_bg / v.auto - 1), "lfq_vs_control_pct": 100 * (v.auto_bg / v.control - 1)}, index=v.index)
# The comparison that decides: the count expected from filtering harder by exactly as many MS1
# points as background removes, on the straight line between auto and control.
share = (m.auto - m.auto_bg) / (m.auto - m.control)
o["lfq_line"] = v.auto + share * (v.control - v.auto)
o["lfq_vs_line_pct"] = 100 * (v.auto_bg / o.lfq_line - 1)
o["effect"] = o.removed_pct >= 1
o["not_worse"] = v.auto_bg >= 0.995 * v.auto
o["above_line"] = o.effect & (v.auto_bg > o.lfq_line)
o["above_control"] = o.effect & (v.auto_bg > v.control)  # information, does not decide
o.round(3).to_csv(H / "verdict.csv")
pd.set_option("display.width", 200)
print(t.to_string(index=False)); print(o.round(2).to_string())
s = o[o.scored]
assert len(s) == 6
print("not more than 0.5% below auto on every run:", bool(s.not_worse.all()))
print("above the auto-to-control line:", int(s.above_line.sum()), "of", int(s.effect.sum()), "with an effect, needs 4")
print("above control (information):", int(s.above_control.sum()))
print("PASS" if s.not_worse.all() and s.above_line.sum() >= 4 else "FAIL")
