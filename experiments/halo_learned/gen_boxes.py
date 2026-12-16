"""Experiment B: precursor and shifted boxes for halo_v3, per run (stdlib only).

prec: every instrument-picked precursor (Precursors table): monoisotopic m/z
      (largest peak when no monoisotopic) and its next 2 isotopes at
      +k*1.00336/z, each +-15 ppm in TOF index on the linear acquisition-range
      map, scans ScanNumber +-10, frames from the parent MS1 frame's second MS1
      neighbour before to its second after.
shift: the same boxes with every m/z moved by +7.3 Th, a window of identical
      shape where this precursor has no isotope (a background control).
With --extra CSV (A1's decoy_scored boxes) those rows (kind id/rand) are added.

usage: python3 gen_boxes.py RUN.d OUT.csv [--extra boxes_A1.csv]
"""
import math
import sqlite3
import sys

ISO, PPM, SCAN_PAD, FRAME_PAD, SHIFT = 1.00336, 15e-6, 10, 2, 7.3


def main(run, out, extra=None):
    c = sqlite3.connect(f"file:{run}/analysis.tdf?mode=ro", uri=True)
    g = dict(c.execute("SELECT Key, Value FROM GlobalMetadata"))
    lo, hi, ns = float(g["MzAcqRangeLower"]), float(g["MzAcqRangeUpper"]), int(g["DigitizerNumSamples"])
    slope = (math.sqrt(hi) - math.sqrt(lo)) / ns
    tof = lambda mz: (math.sqrt(mz) - math.sqrt(lo)) / slope
    ms1 = [r[0] for r in c.execute("SELECT Id FROM Frames WHERE MsMsType = 0 ORDER BY Id")]
    pos = {f: k for k, f in enumerate(ms1)}
    rows = []
    q = "SELECT LargestPeakMz, MonoisotopicMz, Charge, ScanNumber, Parent FROM Precursors"
    for largest, mono, z, scan, parent in c.execute(q):
        if parent not in pos or scan is None:
            continue
        k = pos[parent]
        f0, f1 = ms1[max(k - FRAME_PAD, 0)], ms1[min(k + FRAME_PAD, len(ms1) - 1)]
        if mono and z:
            ladder = [mono + n * ISO / z for n in range(3)]
        elif largest:
            ladder = [largest]
        else:
            continue
        for kind, d in (("prec", 0.0), ("shift", SHIFT)):
            for mz in ladder:
                mz += d
                if not lo < mz < hi:
                    continue
                rows.append((kind, max(int(scan) - SCAN_PAD, 0), int(scan) + SCAN_PAD,
                             int(tof(mz * (1 - PPM))), int(math.ceil(tof(mz * (1 + PPM)))), f0, f1))
    with open(out, "w") as fh:
        fh.write("kind,scan_lo,scan_hi,tof_lo,tof_hi,frame_lo,frame_hi,peptide_q_ok\n")
        for r in rows:
            fh.write(",".join(map(str, r)) + ",True\n")
        if extra:
            with open(extra) as ex:
                head = ex.readline().rstrip("\n").split(",")
                ix = [head.index(n) for n in ("kind", "scan_lo", "scan_hi", "tof_lo", "tof_hi",
                                              "frame_lo", "frame_hi", "peptide_q_ok")]
                for line in ex:
                    f = line.rstrip("\n").split(",")
                    fh.write(",".join(f[i] for i in ix) + "\n")
    print(out, len(rows), "prec+shift boxes")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[3] if len(a) > 3 and a[2] == "--extra" else None)
