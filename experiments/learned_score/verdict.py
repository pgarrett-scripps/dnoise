"""Applies the coder's score.py trade-off line and rule to the pilot arms."""
import sys, pandas as pd, numpy as np, subprocess
from pathlib import Path
H=Path(__file__).resolve().parent; P=Path("/home/patrick-garrett/Repos/dnoise-iso-rescue/experiments/iso_rescue"); sys.path.insert(0,str(P)); import score as S
t=pd.read_csv(P/"results/iso_rescue_arms.csv"); z=pd.read_csv(H/"sizes.csv"); rows=[]
for a in z.arm.unique():
    if not (H/"sage"/a/"lfq.tsv").exists(): print("missing",a); continue
    q=S.sage_counts(H/"sage"/a)
    for r in z[z.arm==a].itertuples():
        d=S.SCP[r.label]; red=100*(1-r.bytes/S.raw_sizes(d)[1]); m=S.area_metrics(H/"areas"/a/f"{r.label}.csv"); g=t[(t.label==r.label)&t.arm.isin(S.TRADEOFF)]
        L,A=S.on_tradeoff(g,red,"lfq_quantified"),S.on_tradeoff(g,red,"median_log2_ratio"); l=q.loc[d].lfq_quantified
        rows.append(dict(arm=a,label=r.label,removed=red,lfq=l,line=L,diff_pct=100*(l/L-1),shift=m["median_log2_ratio"],shift_line=A,retained=m["retained_pct"],psms=q.loc[d].psms,ok=bool(l>L and m["median_log2_ratio"]>=A)))
o=pd.DataFrame(rows); o.to_csv(H/"verdict.csv",index=False); print(o.round(3).to_string(index=False)); print(o.groupby("arm",sort=False).agg(passes=("ok","sum"),n=("ok","size"),median_diff=("diff_pct","median")))
