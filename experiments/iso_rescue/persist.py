"""Pilot: does next-frame persistence separate weak real streaks from chance ones?"""
import sys, sqlite3, time
sys.path.insert(0, "/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/scripts")
import numpy as np, pandas as pd
from pathlib import Path
import _streak, _tdfbin
A = Path("/home/patrick-garrett/Repos/d_noise-paper/paper/analysis")
runs = {r.split("\t")[0]: r.rstrip("\n").split("\t") for r in open(A/"data/platforms/runs.tsv")}
hdr = open(A/"data/platforms/runs.tsv").readline().rstrip("\n").split("\t"); di = hdr.index("d")
OFFS = (211, 333, -277); NF = 40
def keys(s, t): return np.unique(s.astype(np.int64) << 32 | t.astype(np.int64))
def near(s, t, ks, ds=3, dt=2):
    """any (scan,tof) of ks within the box of each point"""
    out = np.zeros(len(s), bool)
    for a in range(-ds, ds+1):
        base = (s.astype(np.int64)+a) << 32
        lo = np.searchsorted(ks, base + t - dt); hi = np.searchsorted(ks, base + t + dt, side="right")
        out |= hi > lo
    return out
def load(fh, off):
    n, s, t, i = _tdfbin.decode(_tdfbin.read_record(fh, off)); return s.astype(np.int64), t.astype(np.int64), i.astype(np.int64)
for label in sys.argv[1:]:
    t0 = time.time(); d = A/"data/platforms/raw"/runs[label][di]
    c = sqlite3.connect(f"file:{d}/analysis.tdf?mode=ro", uri=True)
    ms1 = c.execute("select Id,Time,TimsId from Frames where MsMsType=0 order by Id").fetchall()
    ids = [x[0] for x in ms1]; pos = {f: k for k, f in enumerate(ids)}; off = {x[0]: x[2] for x in ms1}
    g = dict(c.execute("select Key,Value from GlobalMetadata"))
    lo, hi, ns = float(g["MzAcqRangeLower"]), float(g["MzAcqRangeUpper"]), int(g["DigitizerNumSamples"])
    pre = pd.read_sql("select LargestPeakMz mz, ScanNumber sc, Parent p from Precursors", c).dropna()
    pre["tof"] = (np.sqrt(pre.mz)-np.sqrt(lo))/(np.sqrt(hi)-np.sqrt(lo))*ns
    cand = [f for f in pre.p.unique() if f in pos and 0 < pos[f] < len(ids)-1]
    sel = np.random.default_rng(1).choice(cand, min(NF, len(cand)), replace=False)
    fh = open(d/"analysis.tdf_bin", "rb"); tot = 0
    rules = ["L5g2","L3g2","L3g4","rescue","sum3_L5g2"]; kept = dict.fromkeys(rules, 0)
    tiers = [(3,3),(4,4),(5,5),(6,7),(8,11),(12,999)]; T = {k: np.zeros(3) for k in tiers}; resc = np.zeros(2)
    boxes = []; LS = (3,4,5,6,8,12)
    for f in sel:
        k = pos[f]; s, t, i = load(fh, off[f]); tot += len(s)
        nb = [load(fh, off[ids[j]]) for j in (k-1, k+1)]
        nk = []
        for (a, b, e) in nb:
            m = _streak.kept_by_length(a, b, e, 3, (3,), 4, 2)[3]; nk.append(keys(a[m], b[m]))
        nk = np.unique(np.concatenate(nk))
        g2 = _streak.kept_by_length(s, t, i, 3, LS, 2, 2); g4 = _streak.kept_by_length(s, t, i, 3, (3,), 4, 2)[3]
        sup = near(s, t, nk); ctl = np.mean([near(s, t+o, nk) for o in OFFS], axis=0)
        for (a, b) in tiers:
            m = g2[a].copy()
            nx = next((q for q in LS if q > b), None)
            if nx: m &= ~g2[nx]
            T[(a, b)] += (m.sum(), sup[m].sum(), ctl[m].sum())
        # summed neighbourhood, existing feature
        S_ = np.concatenate([s, nb[0][0], nb[1][0]]); T_ = np.concatenate([t, nb[0][1], nb[1][1]]); I_ = np.concatenate([i, nb[0][2], nb[1][2]])
        sm = _streak.kept_by_length(S_, T_, I_, 3, (5,), 2, 2)[5][:len(s)]
        extra = g4 & ~g2[5]; resc += ((extra & sup).sum(), ctl[extra].sum())
        R = {"L5g2": g2[5], "L3g2": g2[3], "L3g4": g4, "rescue": g2[5] | (g4 & sup), "sum3_L5g2": sm}
        for r in rules: kept[r] += R[r].sum()
        o = np.argsort(t, kind="stable"); ts = t[o]
        for _, p in pre[pre.p == f].iterrows():
            for kind, sh in (("real", 0),) + tuple(("shift", x) for x in OFFS):
                a, b = np.searchsorted(ts, [p.tof+sh-4, p.tof+sh+4]); q = o[a:b]; q = q[np.abs(s[q]-p.sc) <= 8]
                boxes.append((kind, i[q].sum(), *[(i[q]*R[r][q]).sum() for r in rules]))
    B = pd.DataFrame(boxes, columns=["kind","raw",*rules]); re = B[(B.kind=="real")&(B.raw>0)]; sh = B[B.kind=="shift"]
    print(f"\n## {label}  frames {len(sel)}  pts/frame {tot/len(sel):,.0f}  precursors {len(re)}  boxes non-empty real {100*(B[B.kind=='real'].raw>0).mean():.0f}% shifted {100*(sh.raw>0).mean():.0f}%  {time.time()-t0:.0f}s")
    top = T[(12,999)]; rt, ct = top[1]/max(top[0],1), top[2]/max(top[0],1)
    print("run length : share of pts | supported | chance | est. persistent share")
    for kx, v in T.items():
        r, q = v[1]/max(v[0],1), v[2]/max(v[0],1)
        print(f"  {kx[0]:>2}-{kx[1]:<3} {100*v[0]/tot:5.1f}% | {100*r:5.1f}% | {100*q:5.1f}% | {100*(r-q)/(1-q):5.1f}%")
    low = re[re.raw <= re.raw.quantile(.25)]
    print(f"rescued pts: chance share {100*resc[1]/max(resc[0],1):.0f}%")
    print("rule        pts kept | precursors kept | low-quartile kept | box intensity kept | shifted-box kept")
    for r in rules:
        print(f"  {r:10} {100*kept[r]/tot:5.1f}% | {100*(re[r]>0).mean():5.1f}% | {100*(low[r]>0).mean():5.1f}% | {100*re[r].sum()/re.raw.sum():5.1f}% | {100*(sh[sh.raw>0][r]>0).mean():5.1f}%", flush=True)
