"""Pilot 2: at equal points kept, does isotope or next-frame evidence beat just lowering min length?"""
import sys; src = open(__import__("pathlib").Path(__file__).with_name("persist.py")).read().split("for label in sys.argv[1:]:")[0]; exec(src)
GRID = [(L, g) for g in (2, 4) for L in (2, 3, 4, 5, 6)]
for label in sys.argv[1:]:
    d = A/"data/platforms/raw"/runs[label][di]; c = sqlite3.connect(f"file:{d}/analysis.tdf?mode=ro", uri=True)
    ms1 = c.execute("select Id,TimsId from Frames where MsMsType=0 order by Id").fetchall()
    ids = [x[0] for x in ms1]; pos = {f: k for k, f in enumerate(ids)}; off = dict(ms1)
    g = dict(c.execute("select Key,Value from GlobalMetadata"))
    lo, hi, ns = float(g["MzAcqRangeLower"]), float(g["MzAcqRangeUpper"]), int(g["DigitizerNumSamples"]); sl, sh_ = np.sqrt(lo), np.sqrt(hi)
    f_tof = lambda mz: np.rint((np.sqrt(mz)-sl)/(sh_-sl)*ns).astype(np.int64); f_mz = lambda t: (sl+t/ns*(sh_-sl))**2
    pre = pd.read_sql("select LargestPeakMz mz, ScanNumber sc, Parent p from Precursors", c).dropna(); pre["tof"] = f_tof(pre.mz.to_numpy())
    cand = [f for f in pre.p.unique() if f in pos and 0 < pos[f] < len(ids)-1]
    sel = np.random.default_rng(2).choice(cand, min(40, len(cand)), replace=False)  # different frames from pilot 1
    fh = open(d/"analysis.tdf_bin", "rb"); tot = 0; kept = {}; box = {}; raw = []; ex = np.zeros(3)
    for f in sel:
        k = pos[f]; s, t, i = load(fh, off[f]); tot += len(s)
        R = {}
        for gp in (2, 4):
            for L, m in _streak.kept_by_length(s, t, i, 3, (2, 3, 4, 5, 6), gp, 2).items(): R[f"L{L}g{gp}"] = m
        loose = R["L3g4"]; ks = keys(s[loose], t[loose]); mz = f_mz(t)
        def iso(extra):
            o = np.zeros(len(s), bool)
            for z in (2, 3):
                for sg in (1, -1): o |= near(s, f_tof(np.maximum(mz+sg*1.00336/z, 50))+extra, ks, 2, 2)
            return o
        I = iso(0); C = np.mean([iso(x) for x in (31, -43)], axis=0)
        nk = []
        for j in (k-1, k+1):
            a, b, e = load(fh, off[ids[j]]); m = _streak.kept_by_length(a, b, e, 3, (3,), 4, 2)[3]; nk.append(keys(a[m], b[m]))
        P = near(s, t, np.unique(np.concatenate(nk)))
        x = loose & ~R["L5g2"]; ex += (x.sum(), I[x].sum(), C[x].sum())
        R["iso"] = R["L5g2"] | (loose & I); R["persist"] = R["L5g2"] | (loose & P); R["iso&persist"] = R["L5g2"] | (loose & I & P)
        for r, m in R.items(): kept[r] = kept.get(r, 0)+m.sum()
        o = np.argsort(t, kind="stable"); ts = t[o]
        for p in pre[pre.p == f].itertuples():
            a, b = np.searchsorted(ts, [p.tof-4, p.tof+4]); q = o[a:b]; q = q[np.abs(s[q]-p.sc) <= 8]
            if not len(q): continue
            raw.append(i[q].sum())
            for r, m in R.items(): box.setdefault(r, []).append(m[q].any())
    raw = np.array(raw); lowq = raw <= np.quantile(raw, .25)
    pts = {r: 100*v/tot for r, v in kept.items()}; al = {r: 100*np.mean(v) for r, v in box.items()}; lq = {r: 100*np.array(v)[lowq].mean() for r, v in box.items()}
    print(f"\n## {label} n={len(raw)}  iso partner on short streaks {100*ex[1]/ex[0]:.0f}% vs chance {100*ex[2]/ex[0]:.0f}%")
    print("  length/gap grid (pts kept / precursors kept / low quartile):", "; ".join(f"{r} {pts[r]:.0f}/{al[r]:.0f}/{lq[r]:.0f}" for r in pts if r[0]=="L"))
    for gp in (2,):
        xs = sorted((pts[f"L{L}g{gp}"], al[f"L{L}g{gp}"], lq[f"L{L}g{gp}"]) for L in (2,3,4,5,6)); X = np.array(xs).T
        for r in ("iso", "persist", "iso&persist"):
            print(f"  {r:12} pts {pts[r]:.1f}%  precursors {al[r]:.1f} (length-only at same pts {np.interp(pts[r], X[0], X[1]):.1f})  low-q {lq[r]:.1f} ({np.interp(pts[r], X[0], X[2]):.1f})", flush=True)
