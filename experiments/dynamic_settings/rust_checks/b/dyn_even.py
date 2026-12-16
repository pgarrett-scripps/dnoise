"""Check B: dyn.py with even frame sampling (no precursor-driven frame choice). Pilot: label-free estimate of real MS1 signal kept, per setting, vs kept at known precursors. DIA and DDA."""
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
cand=list(range(far+1,len(T)-far-1)); c=len(cand)  # even sampling, same rule as dnoise_core::auto::sample_ms1
sel=np.array(cand if c<=NF else [cand[((2*i+1)*c)//(2*NF)] for i in range(NF)]); fh=open(d/"analysis.tdf_bin","rb")
def load(k): 
    n,s,t,i=_tdfbin.decode(_tdfbin.read_record(fh,int(F.TimsId[k]))); return s.astype(np.int64),t.astype(np.int64),i.astype(np.int64)
def sup_set(ks):
    o=[]
    for k in ks:
        a,b,e=load(k); m=_streak.kept_by_length(a,b,e,3,(3,),4,2)[3]; o.append(keys(a[m],b[m]))
    return np.unique(np.concatenate(o))
data={k:load(k) for k in sel}
# calibrate box centre (linear axes are approximate)
H=np.zeros((81,31))
for k in sel:
    s,t,i=data[k]; o=np.argsort(t,kind="stable"); ts=t[o]
    for tf,sc in P.loc[P.k==k,["tof","sc"]].values:
        q=o[np.searchsorted(ts,tf-15):np.searchsorted(ts,tf+15)]; q=q[np.abs(s[q]-sc)<=40]
        if len(q): np.add.at(H,(np.round(s[q]-sc).astype(int)+40,np.clip(np.round(t[q]-tf).astype(int)+15,0,30)),i[q]/i[q].sum())
Hs=sum(np.roll(H,(a,b),(0,1)) for a in range(-4,5) for b in (-2,-1,0,1,2)); ds_,dt_=np.unravel_index(Hs.argmax(),Hs.shape); ds_-=40; dt_-=15
cfg=[(L,G) for G in GS for L in LS]; est={m:np.zeros((len(cfg)+1,2)) for m in("shift","far")}; tot=0; kept=np.zeros(len(cfg)); boxes=[]
for k in sel:
    s,t,i=data[k]; tot+=len(s); nk=sup_set((k-1,k+1)); fk=sup_set((k-far,k+far))
    sup=near(s,t,nk).astype(float); ctl={"shift":np.mean([near(s,t+o,nk) for o in OFFS],axis=0),"far":near(s,t,fk).astype(float)}
    M=[]
    for G in GS:
        r=_streak.kept_by_length(s,t,i,3,LS,G,2); M+=[r[L] for L in LS]
    for j,m in enumerate(M): kept[j]+=m.sum()
    for n_,ct in ctl.items():
        e=sup-ct
        for j,m in enumerate(M+[np.ones(len(s),bool)]): est[n_][j]+=(e[m].sum(),(e[m]*i[m]).sum())
    o=np.argsort(t,kind="stable"); ts=t[o]
    for tf,sc in P.loc[P.k==k,["tof","sc"]].values:
        for sh in (0,)+OFFS:
            x=tf+dt_+sh; q=o[np.searchsorted(ts,x-4):np.searchsorted(ts,x+4,side="right")]; q=q[np.abs(s[q]-sc-ds_)<=8]
            boxes.append((sh,i[q].sum(),*[(i[q]*m[q]).sum() for m in M]))
B=np.array(boxes,float); re=B[(B[:,0]==0)&(B[:,1]>0)]; sh=B[B[:,0]!=0]; fr=re[:,2:]/re[:,1:2]; low=fr[re[:,1]<=np.quantile(re[:,1],.25)]
out=pd.DataFrame([(name,"dda" if rep=="dda" else "dia",L,G,100*kept[j]/tot,*[100*est[m][j,w]/est[m][-1,w] for m in("shift","far") for w in(0,1)],100*fr[:,j].mean(),100*low[:,j].mean(),100*(fr[:,j]>=2**-.5).mean(),100*sh[:,2+j].sum()/max(sh[:,1].sum(),1)) for j,(L,G) in enumerate(cfg)],
 columns=["run","mode","L","gap","pts","est_shift_n","est_shift_i","est_far_n","est_far_i","true_mean","true_low","true_faithful","shiftbox"])
out.to_csv(Path(__file__).parent/f"{name}.csv",index=False)
print(f"{name}: frames {len(sel)} cycle {cyc:.2f}s precursors {len(re)} nonempty real {100*(B[B[:,0]==0][:,1]>0).mean():.0f}% shifted {100*(sh[:,1]>0).mean():.0f}% offs scan {ds_} tof {dt_} {time.time()-t0:.0f}s",flush=True)
