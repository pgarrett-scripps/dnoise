"""End-to-end pilot: constant-background filter and learned point score, judged by Sage LFQ.
Pass rule (fixed before any result), same as isotope rescue: LFQ-quantified above the
default/len3/gap4/len3gap4 line at the arm's own binary reduction on >=5/6 SCP runs,
median log2 area shift no worse than that line.
Base = dnoise 0.7.0 code, paper config, L3 gap4 (and L3 gap2 for bg_len3). Arms only DROP base points.
  bg_*     drop points whose (scan+-3,tof+-2) is occupied in all 4 reference frames minutes away
  self_*   gradient boosting per run; positives = points at that run's own instrument-picked precursors
           (monoisotopic..+2); trained on alternate 60 s blocks, 2-fold, scored out of fold
  oracle_* same features; positives = Sage-identified precursors of the OTHER five runs (ceiling, not deployable)
  random   drop random base points (sanity floor)
Cut-offs: keep as many MS1 points as len3 (_len3) or the mean of len3 and default (_mid)."""
import sys, sqlite3, shutil, subprocess, os, time, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P = Path("/home/patrick-garrett/Repos/d_noise-paper/paper/analysis"); sys.path.insert(0, str(P/"scripts"))
import numpy as np, pandas as pd
from numba import njit, prange, set_num_threads
import _streak, _tdfbin
from sklearn.ensemble import HistGradientBoostingClassifier
W = Path(__file__).resolve().parent; RAW = Path("/home/patrick-garrett/Data/dnoise/data/platforms/raw"); RES = Path("/home/patrick-garrett/Data/scratch/dnoise_iso_rescue/results")
BIN = "/home/patrick-garrett/.cache/dnoise_iso_target/release/dnoise"; AREA = "/home/patrick-garrett/.cache/dnoise_bins/precursor_area-0.7.0"
NT = int(os.environ.get("AJS_CPU", 8)); set_num_threads(NT)
RUNS = {"scp_tcell_1":"TCell_1C_20A_I50_L25_Slot1-48_1_2740.d","scp_tcell_5":"TCell_5C_22B_I50_L25_Slot1-37_1_2722.d","scp_tcell_40":"TCell_40C_23H_I50_L25_Slot1-41_1_2726.d",
 "scp_hela_10ng":"HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d","scp_hela_1ng":"HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d","scp_hela_156pg":"HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d"}
FE = ["run_g2","run_g4","log_int","log_col","sup_prev","sup_next","far_n","iso_n","iso_ratio","halo_ratio","density","log_colmax"]

@njit(nogil=True)
def box(K, I, s, t, ds, dt):
    """(count, sum, max) of points of a (scan<<32|tof)-sorted frame within the box"""
    n = 0; tot = 0.0; mx = 0.0
    for a in range(max(s-ds, 0), s+ds+1):
        j = np.searchsorted(K, (a << 32) + max(t-dt, 0)); hi = (a << 32) + t+dt
        while j < len(K) and K[j] <= hi:
            n += 1; tot += I[j]; mx = max(mx, I[j]); j += 1
    return n, tot, mx

@njit(parallel=True)
def feats(K, I, off, fr_prev, fr_next, far, n_fr, sl, dsq, ns, out):
    for f in prange(n_fr):
        a, b = off[f], off[f+1]; KK = K[a:b]; II = I[a:b]
        p, q = fr_prev[f], fr_next[f]
        for j in range(a, b):
            s = K[j] >> 32; t = K[j] & 0xFFFFFFFF; o = out[j]
            o[2] = np.log2(I[j]+1); n, tot, mx = box(KK, II, s, t, 5, 3); o[3] = np.log2(tot+1); o[11] = np.log2(mx+1)
            o[4] = np.log2(1+box(K[off[p]:off[p+1]], I[off[p]:off[p+1]], s, t, 4, 3)[1]) if p != f else np.nan
            o[5] = np.log2(1+box(K[off[q]:off[q+1]], I[off[q]:off[q+1]], s, t, 4, 3)[1]) if q != f else np.nan
            c = 0
            for x in far[f]:
                if box(K[off[x]:off[x+1]], I[off[x]:off[x+1]], s, t, 3, 2)[0] > 0: c += 1
            o[6] = c
            mz = (sl+t/ns*dsq)**2; k = 0; best = 0.0
            for z in (1, 2, 3, 4):
                for sg in (1, -1):
                    m2 = mz+sg*1.00336/z
                    tt = int(round((np.sqrt(m2)-sl)/dsq*ns)) if m2 > 0 else -100
                    if tt > 3:
                        r = box(KK, II, s, tt, 3, 2)
                        if r[0] > 0: k += 1; best = max(best, r[1])
            o[7] = k; o[8] = np.log2((best+1)/(tot+1)); nb = box(KK, II, s, t, 2, 80); o[9] = np.log2((nb[2]+1)/(I[j]+1)); o[10] = np.log2(nb[0])

def load(d):
    c = sqlite3.connect(f"file:{d}/analysis.tdf?mode=ro", uri=True); ms1 = c.execute("select Id,TimsId,Time from Frames where MsMsType=0 order by Id").fetchall(); c.close()
    fh = open(d/"analysis.tdf_bin", "rb"); recs = [_tdfbin.read_record(fh, x[1]) for x in ms1]
    with ThreadPoolExecutor(NT) as ex: D = list(ex.map(_tdfbin.decode, recs))
    K = []; I = []; R = []
    def one(x):
        _, s, t, i = x; s = s.astype(np.int64); t = t.astype(np.int64); o = np.lexsort((s, t)); out = []
        al = np.ones(len(s), bool)
        for g in (2, 4):
            r = np.zeros(len(s), np.int32); 
            if len(s): r[o] = _streak._runs(t[o], s[o], (i[o] > 0), al, 3, g)
            out.append(r)
        k = (s << 32) | t; assert (np.diff(k) > 0).all(); return k, i.astype(np.float64), out
    with ThreadPoolExecutor(NT) as ex: X = list(ex.map(one, D))
    off = np.concatenate([[0], np.cumsum([len(x[0]) for x in X])])
    return dict(ids=np.array([x[0] for x in ms1]), tm=np.array([x[2] for x in ms1]), off=off, K=np.concatenate([x[0] for x in X]), I=np.concatenate([x[1] for x in X]), r2=np.concatenate([x[2][0] for x in X]), r4=np.concatenate([x[2][1] for x in X]))

def far_idx(tm):
    out = np.zeros((len(tm), 4), np.int64)
    for f, t in enumerate(tm):
        c = sorted([x for x in (-120, 120, -240, 240, -360, 360, -480, 480, -600, 600) if tm[0] <= t+x <= tm[-1]], key=abs)[:4]
        out[f] = [np.argmin(abs(tm-t-x)) for x in c]
    return out

def meta(d):
    c = sqlite3.connect(f"file:{d}/analysis.tdf?mode=ro", uri=True); g = dict(c.execute("select Key,Value from GlobalMetadata"))
    sl, sh = np.sqrt(float(g["MzAcqRangeLower"])), np.sqrt(float(g["MzAcqRangeUpper"])); return sl, sh-sl, int(g["DigitizerNumSamples"])

@njit
def mark(K, off, f0, f1, s0, s1, t0, y):
    for i in range(len(t0)):
        for f in range(f0[i], f1[i]+1):
            for s in range(max(s0[i], 0), s1[i]+1):
                j = off[f]+np.searchsorted(K[off[f]:off[f+1]], (s << 32)+t0[i]-4); hi = (s << 32)+t0[i]+4
                while j < off[f+1] and K[j] <= hi: y[j] = 1; j += 1

def label(D, m, mz, z, frame, scan):
    sl, dsq, ns = m; y = np.zeros(len(D["K"]), np.uint8)
    for k in (0, 1, 2):
        t = np.rint((np.sqrt(mz+k*1.00336/z)-sl)/dsq*ns).astype(np.int64)
        mark(D["K"], D["off"], np.maximum(frame-1, 0), np.minimum(frame+1, len(D["ids"])-1), scan-12, scan+12, t, y)
    return y

def oracle_targets(lab):
    """(mz,z,frame,scan) in this run of precursors identified in the other five runs: matched on RT and 1/K0 scale via the same peptide's anchor fits"""
    r = pd.read_csv(P/"results/platforms/lowinput_search/original/results.sage.tsv", sep="\t", usecols=["peptide","filename","label","charge","calcmass","aligned_rt","rt","ion_mobility","spectrum_q","scannr"])
    r["scannr"] += 1  # Sage is 0-based, Precursors.Id is 1-based
    r = r[(r.label == 1) & (r.spectrum_q <= .01)]; me = r[r.filename == RUNS[lab]]; ot = r[r.filename != RUNS[lab]]
    ot = ot.groupby(["peptide", "charge"], as_index=False).agg(calcmass=("calcmass","first"), art=("aligned_rt","median"), im=("ion_mobility","median"))
    fit = np.polyfit(me.aligned_rt, me.rt*60, 3); return ot, np.polyval(fit, ot.art), me

def write(src, dst, D, keep):
    if dst.exists(): shutil.rmtree(dst)
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("analysis.tdf_bin")); c = sqlite3.connect(dst/"analysis.tdf")
    rows = c.execute("select Id,TimsId,MsMsType,NumScans from Frames order by Id").fetchall(); idx = {f: k for k, f in enumerate(D["ids"].tolist())}
    def enc(r):
        if r[2] != 0: return None
        a, b = D["off"][idx[r[0]]], D["off"][idx[r[0]]+1]; m = keep[a:b]; k = D["K"][a:b][m]; i = D["I"][a:b][m].astype(np.int64)
        return _tdfbin.encode(r[3], k >> 32, k & 0xFFFFFFFF, i), len(k), int(i.max()) if len(k) else 0, int(i.sum())
    with open(src/"analysis.tdf_bin", "rb") as fi, open(dst/"analysis.tdf_bin", "wb") as fo, ThreadPoolExecutor(NT) as ex:
        for r, e in zip(rows, ex.map(enc, rows)):
            o = fo.tell()
            if e is None: fo.write(_tdfbin.read_record(fi, r[1])); c.execute("update Frames set TimsId=? where Id=?", (o, r[0]))
            else: fo.write(e[0]); c.execute("update Frames set TimsId=?,NumPeaks=?,MaxIntensity=?,SummedIntensities=? where Id=?", (o, *e[1:], r[0]))
    c.commit(); c.close()

def main():
    tgt = {a: pd.read_csv(RES/a/"sizes.tsv", sep="\t").set_index("run") for a in ("default", "len3", "len3gap4")}; info = []
    for lab, d in sorted(RUNS.items(), key=lambda x: ["scp_hela_156pg","scp_hela_1ng","scp_tcell_1","scp_hela_10ng","scp_tcell_5","scp_tcell_40"].index(x[0])):
        t0 = time.time(); base = {}
        for a, ex in (("len3gap4", ["--min-feature-length","3","--max-internal-gap","4"]), ("len3", ["--min-feature-length","3"])):
            o = W/"base"/a/d; o.parent.mkdir(parents=True, exist_ok=True)
            if o.exists(): shutil.rmtree(o)
            subprocess.run([BIN, RAW/d, o, "--config", P/"config/dnoise.toml", "--ms1-polygon", "--threads", str(NT), *ex], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); base[a] = o
            assert (o/"analysis.tdf_bin").stat().st_size == tgt[a].binary_bytes[d], "base differs from the coder's arm"
        def emit(arm, src, D, keep):
            o = W/"den"/arm/d; o.parent.mkdir(parents=True, exist_ok=True); write(src, o, D, keep); ar = W/"areas"/arm; ar.mkdir(parents=True, exist_ok=True)
            subprocess.run([AREA, RAW/d, o, ar/f"{lab}.csv"], check=True, stdout=subprocess.DEVNULL)
            info.append(dict(label=lab, arm=arm, ms1=int(keep.sum()), bytes=(o/"analysis.tdf_bin").stat().st_size)); pd.DataFrame(info).to_csv(W/"sizes.csv", index=False)
        m = meta(RAW/d)
        for a in ("len3", "len3gap4"):
            D = load(base[a]); n = len(D["ids"]); X = np.full((len(D["K"]), len(FE)), np.nan, np.float32); ix = np.arange(n); far = far_idx(D["tm"])
            feats(D["K"], D["I"], D["off"], np.maximum(ix-1, 0), np.minimum(ix+1, n-1), far, n, *m, X); X[:, 0] = D["r2"]; X[:, 1] = D["r4"]
            emit("bg_"+a, base[a], D, X[:, 6] < 4)
        N3, ND = int(tgt["len3"].ms1_points[d]), int(tgt["default"].ms1_points[d]); cuts = {"len3": N3, "mid": (N3+ND)//2}
        c = sqlite3.connect(f"file:{RAW/d}/analysis.tdf?mode=ro", uri=True); pre = pd.read_sql("select Id,MonoisotopicMz mz,Charge z,ScanNumber sc,Parent p from Precursors", c).dropna()
        pre = pre[(pre.z >= 2) & pre.p.isin(D["ids"])]; fi = np.searchsorted(D["ids"], pre.p.to_numpy())
        Y = {"self": label(D, m, pre.mz.to_numpy(), pre.z.to_numpy(), fi, pre.sc.round().to_numpy().astype(np.int64))}
        ot, rt, me = oracle_targets(lab); ids_ = pre.set_index("Id"); j = me[me.scannr.isin(ids_.index)]
        cm = np.polyfit(j.ion_mobility, ids_.sc.loc[j.scannr].to_numpy(), 2)
        chk = float(np.median(np.abs((j.calcmass/j.charge+1.00728).to_numpy()-ids_.mz.loc[j.scannr].to_numpy()))); assert chk < .01, chk
        Y["oracle"] = label(D, m, (ot.calcmass/ot.charge+1.00728).to_numpy(), ot.charge.to_numpy(), np.searchsorted(D["tm"], rt).clip(0, n-1), np.polyval(cm, ot.im).round().astype(np.int64))
        blk = np.repeat((D["tm"]//60).astype(int) % 2, np.diff(D["off"])); rng = np.random.default_rng(0)
        for who, y in Y.items():
            sc = np.zeros(len(y), np.float32)
            for h in (0, 1):
                tr = np.flatnonzero(blk == h); pos = tr[y[tr] == 1]; neg = tr[y[tr] == 0]
                pos = rng.choice(pos, min(len(pos), 400000), replace=False); neg = rng.choice(neg, min(len(neg), 400000), replace=False); q = np.concatenate([pos, neg])
                clf = HistGradientBoostingClassifier(max_iter=150, learning_rate=.1, random_state=0).fit(X[q], y[q]); te = np.flatnonzero(blk != h)
                with ThreadPoolExecutor(4) as ex: sc[te] = np.concatenate(list(ex.map(lambda z: clf.predict_proba(X[z])[:, 1].astype(np.float32), np.array_split(te, 16))))
            sc += rng.random(len(sc)).astype(np.float32)*1e-6
            for nm, k in cuts.items(): emit(f"{who}_{nm}", base["len3gap4"], D, sc >= np.partition(sc, len(sc)-k)[len(sc)-k])
            print(lab, who, f"positive share {y.mean():.3f}", flush=True)
        r = rng.random(len(D["K"])); emit("random_len3", base["len3gap4"], D, r < N3/len(r))
        for b in base.values(): shutil.rmtree(b)
        print(lab, f"{time.time()-t0:.0f}s", flush=True)
main()
