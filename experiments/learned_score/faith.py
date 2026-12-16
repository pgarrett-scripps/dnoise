"""POST HOC: are the quantified values faithful? Per run, over precursors quantified in the original search:
% still quantified and within 0.5 log2 of the original area (raw, no centering); plus median/MAD of log2 ratio."""
import sys,pandas as pd,numpy as np
from pathlib import Path
H=Path(__file__).resolve().parent; P=Path("/home/patrick-garrett/Repos/dnoise-iso-rescue/experiments/iso_rescue"); sys.path.insert(0,str(P)); import score as S
arms={a:S.WORK/a/"sage" for a in S.TRADEOFF+["rescue"]}|{p.name:p for p in sorted((H/"sage").iterdir())}
def load(p):
    q=pd.read_csv(p/"lfq.tsv",sep="\t"); q=q[~q.proteins.str.contains("rev_")]; return q[q.q_value<=.01].set_index(["peptide","charge"])
O=load(S.ORIGINAL); v=pd.read_csv(H/"verdict.csv").set_index(["arm","label"]).removed; t=pd.read_csv(P/"results/iso_rescue_arms.csv").set_index(["arm","label"]).binary_removed_pct; R=[]
for a,p in arms.items():
    q=load(p)
    for l,d in S.SCP.items():
        o=O[d][O[d]>0]; x=q[d].reindex(o.index).fillna(0); r=np.log2(x[x>0]/o[x>0]); ok=r.abs()<=.5
        R.append(dict(arm=a,label=l,binary_removed_pct=v[a,l] if (a,l) in v.index else t[a,l],kept=100*(x>0).mean(),faithful=100*ok.sum()/len(o),med=r.median(),mad=(r-r.median()).abs().median(),new=int(((q[d]>0)&~q.index.isin(o.index)).sum())))
R=pd.DataFrame(R); out=[]
for x in R.itertuples():
    g=R[(R.label==x.label)&R.arm.isin(S.TRADEOFF)]; out.append((S.on_tradeoff(g,x.binary_removed_pct,"faithful"),-S.on_tradeoff(g.assign(m=-g.mad),x.binary_removed_pct,"m")))
R["faithful_line"],R["mad_line"]=zip(*out); R["gain_pp"]=R.faithful-R.faithful_line; R.to_csv(H/"faith.csv",index=False)
print(R.round(2).to_string(index=False)); g=R[~R.arm.isin(S.TRADEOFF)].groupby("arm",sort=False); print(g.agg(above=("gain_pp",lambda z:(z>0).sum()),min_gain=("gain_pp","min"),median_gain=("gain_pp","median"),max_gain=("gain_pp","max")).round(2))
