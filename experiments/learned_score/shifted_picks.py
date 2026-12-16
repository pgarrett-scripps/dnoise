"""Report item for C: on the pilot's two failing SCP HeLa runs (156 pg, 1 ng), are
the instrument picks whose area the self arms shift mostly unidentified background?

A pick is identified when Sage's original low-input search (the paper's
results/platforms/lowinput_search/original, read only) has a target PSM at 1%
spectrum q on it (scannr + 1 = Precursors.Id, as the pilot's oracle code maps
it). A pick is shifted when its area falls by more than 0.5 log2 (or to zero)
in the arm. Compared with the line arm len3gap4 from experiment A is not
possible (no per-pick table there), so the shares are reported per arm against
all picks with area.

usage: python shifted_picks.py PILOT_AREAS_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ORIG = Path("/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/results/platforms/lowinput_search/original/results.sage.tsv")
RUNS = {"scp_hela_156pg": "HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d",
        "scp_hela_1ng": "HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d"}
r = pd.read_csv(ORIG, sep="\t", usecols=["filename", "label", "spectrum_q", "scannr"])
r = r[(r.label == 1) & (r.spectrum_q <= 0.01)]
rows = []
for lab, d in RUNS.items():
    ids = set(r[r.filename == d].scannr + 1)
    for arm in ("self_len3", "self_mid", "random_len3"):
        a = pd.read_csv(Path(sys.argv[1]) / arm / f"{lab}.csv")
        a = a[a.area_original > 0]
        lr = np.log2(a.area_denoised.clip(lower=1e-9) / a.area_original)
        shifted = lr < -0.5
        idd = a.precursor_id.isin(ids)
        rows.append({"label": lab, "arm": arm, "picks": len(a), "identified_share_all": 100 * idd.mean(),
                     "shifted": int(shifted.sum()), "identified_share_shifted": 100 * idd[shifted].mean(),
                     "median_shift_identified": float(np.median(lr[idd & (a.area_denoised > 0)])),
                     "median_shift_unidentified": float(np.median(lr[~idd & (a.area_denoised > 0)]))})
print(pd.DataFrame(rows).round(2).to_string(index=False))
