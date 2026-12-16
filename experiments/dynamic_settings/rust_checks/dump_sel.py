"""Prints the MS1 positions dyn.py sampled (its code up to `sel`, unchanged), for the Rust port check."""
"""Pilot: label-free estimate of real MS1 signal kept, per setting, vs kept at known precursors. DIA and DDA."""
import sys, sqlite3, time
A="/home/patrick-garrett/Repos/d_noise-paper/paper/analysis"; sys.path.insert(0,A+"/scripts")
import numpy as np, pandas as pd
from pathlib import Path
import _streak,_tdfbin
name,d,rep=sys.argv[1],Path(sys.argv[2]),sys.argv[3]; NF=40; OFFS=(211,333,-277); LS=(2,3,4,5,6,8,10,12); GS=(2,4)
def keys(s,t): return np.unique(s<<32|t)
def near(s,t,ks,ds=3,dt=2):
    out=np.zeros(len(s),bool)
    for a in range(-ds,ds+1):
        b=(s+a)<<32; out|=np.searchsorted(ks,b+t+dt,side="right")>np.searchsorted(ks,b+t-dt)
    return out
t0=time.time(); c=sqlite3.connect(f"file:{d}/analysis.tdf?mode=ro",uri=True)
F=pd.read_sql("select Id,Time,TimsId,NumScans from Frames where MsMsType=0 order by Id",c); T=F.Time.values
g=dict(c.execute("select Key,Value from GlobalMetadata")); lo,hi,ns=float(g["MzAcqRangeLower"]),float(g["MzAcqRangeUpper"]),int(g["DigitizerNumSamples"])
kl,kh=float(g["OneOverK0AcqRangeLower"]),float(g["OneOverK0AcqRangeUpper"])
if rep=="dda":
    P=pd.read_sql("select LargestPeakMz mz,ScanNumber sc,Parent p from Precursors",c).dropna(); ix={f:k for k,f in enumerate(F.Id)}; P["k"]=P.p.map(ix)
else:
    P=pd.read_parquet(rep,columns=["Run","RT","IM","Precursor.Mz","Q.Value"]); P=P[(P.Run==d.stem)&(P["Q.Value"]<.01)].rename(columns={"Precursor.Mz":"mz"})
    P["sc"]=(kh-P.IM)/(kh-kl)*F.NumScans.median(); x=P.RT.values*60; k=np.clip(np.searchsorted(T,x),1,len(T)-1); P["k"]=np.where(x-T[k-1]<T[k]-x,k-1,k)
P=P.dropna(); P["k"]=P.k.astype(int); P["tof"]=(np.sqrt(P.mz)-np.sqrt(lo))/(np.sqrt(hi)-np.sqrt(lo))*ns
cyc=np.median(np.diff(T)); far=max(3,int(round(40/cyc)))
cnt=P.k.value_counts(); cand=[k for k in cnt.index if far<k<len(T)-far-1]
sel=np.random.default_rng(1).choice(cand,min(NF,len(cand)),replace=False)
print(name+"\t"+",".join(str(int(x)) for x in sel)+"\t"+str(far)+"\t"+str(len(T)),flush=True)
