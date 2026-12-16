"""Experiment B verdict: learned halo v3 vs the box at matched removal, whole run.

Inputs per run under WHOLE/<label>/ (run_whole.sh): sizes.tsv, areas/<arm>.csv
(precursor_area, raw vs denoised MS1 area of every instrument-picked
precursor), <arm>.log, and the frame scores under SCORES/<label>.csv
(halo_v3: iso/off, ID boxes on A1, shifted boxes).

Removal is MS1 points removed by the halo stage over the whole run: points kept
at pf 0 (no halo removal) minus points kept by the arm. The box sweep is
interpolated linearly in that removal to each learned arm's removal, never
extrapolated (an arm outside the sweep is reported as unbracketed).

Signal, from precursor_area as 79i_lowinput_relaxed.py defines it:
  retained %     precursors with original area > 0 that keep area > 0
  q1 retained %  the same in the lowest quartile of original area
  log2 shift     median log2(denoised / original) of retained precursors
Bar (fixed by the lead before scoring), on every run: loss (100 - retained)
and q1 loss within 5% of the box's (relative) or lower, log2 shift no worse,
iso/off no higher (frame scores, interpolated the same way in frame removal),
learn time under 10% of the run's denoise time.

usage: python3 summarize_whole.py WHOLE SCORES OUT.csv
"""
import csv
import math
import re
import sys
from pathlib import Path

ORDER = ["A1", "A2", "B1", "pro2_hela_y12", "pro_a549", "ht_hela_50ng", "scp_hela_10ng"]
VARIANTS = ["v3a", "v3b", "v3c"]


def quantile(xs, q):
    xs = sorted(xs)
    pos = q * (len(xs) - 1)
    lo = math.floor(pos)
    return xs[lo] + (xs[min(lo + 1, len(xs) - 1)] - xs[lo]) * (pos - lo)


def area_metrics(path):
    rows = [(float(r["area_original"]), float(r["area_denoised"])) for r in csv.DictReader(open(path))]
    sig = [(o, d) for o, d in rows if o > 0]
    both = [(o, d) for o, d in sig if d > 0]
    q1 = quantile([o for o, _ in sig], 0.25)
    low = [(o, d) for o, d in sig if o <= q1]
    shifts = sorted(math.log2(d / o) for o, d in both)
    return {"retained": 100 * len(both) / len(sig),
            "q1_retained": 100 * sum(d > 0 for _, d in low) / len(low),
            "log2_shift": shifts[len(shifts) // 2] if len(shifts) % 2 else
            (shifts[len(shifts) // 2 - 1] + shifts[len(shifts) // 2]) / 2}


def interp(curve, x, key):
    pts = sorted((c["removal"], c[key]) for c in curve)
    if not pts[0][0] <= x <= pts[-1][0]:
        return float("nan")
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return y0 if x1 == x0 else y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return float("nan")


def frame_iso_off(scores, label):
    """Box (frame removal, iso/off) curve and per-variant points from halo_v3."""
    path = Path(scores) / f"{label}.csv"
    if not path.exists():
        return [], {}
    curve, var = [], {}
    for r in csv.DictReader(open(path)):
        if r["variant"] == "agree":
            continue
        iso = float(r["iso_removed"]) / max(float(r["iso_base"]), 1)
        off = float(r["off_removed"]) / max(float(r["off_base"]), 1)
        m = {"removal": float(r["removed"]), "iso_off": iso / off if off else float("nan"),
             "shift_loss": float(r["shift_lost"]) / max(float(r["shift_int"]), 1),
             "id_loss": float(r["id_lost"]) / max(float(r["id_int"]), 1)}
        if r["variant"] == "box" and float(r["param"]) > 0:
            curve.append(m)
        elif r["variant"] in VARIANTS:
            var[r["variant"]] = m
    return curve, var


def learn_log(path):
    m = re.search(r"parents=(\d+).*?pairs=(\d+).*?skipped_present=(\d+).*?fallback=(\w+).*?seconds=([\d.]+)",
                  re.sub(r"\x1b\[[0-9;]*m", "", path.read_text())) if path.exists() else None
    return dict(zip(["parents", "pairs", "skipped_present", "fallback", "learn_s"], m.groups())) if m else {}


def main(whole, scores, out):
    rows = []
    for label in ORDER:
        d = Path(whole) / label
        if not (d / "sizes.tsv").exists():
            continue
        sizes = {r["arm"]: r for r in csv.DictReader(open(d / "sizes.tsv"), delimiter="\t")}
        if "pf_0" not in sizes:
            continue
        base = int(sizes["pf_0"]["ms1_points"])
        arms = {}
        for arm, r in sizes.items():
            arms[arm] = {"removal": base - int(r["ms1_points"]), "seconds": float(r["seconds"]),
                         **area_metrics(d / "areas" / f"{arm}.csv")}
        curve = [m for a, m in arms.items() if a.startswith("pf_")]
        fcurve, fvar = frame_iso_off(scores, label)
        for v in VARIANTS:
            if v not in arms:
                continue
            m = arms[v]
            b = {k: interp(curve, m["removal"], k) for k in ("retained", "q1_retained", "log2_shift")}
            fv = fvar.get(v, {})
            fb = {k: interp(fcurve, fv["removal"], k) for k in ("iso_off", "shift_loss", "id_loss")} if fv else {}
            lg = learn_log(d / f"{v}.log") if v == "v3c" else {}
            loss, bloss = 100 - m["retained"], 100 - b["retained"]
            q1, bq1 = 100 - m["q1_retained"], 100 - b["q1_retained"]
            learn_share = float(lg["learn_s"]) / m["seconds"] if lg else float("nan")
            row = {"label": label, "variant": v, "removal": m["removal"],
                   "bracketed": not math.isnan(b["retained"]),
                   "retained": m["retained"], "box_retained": b["retained"],
                   "loss_vs_box": loss / bloss if bloss else float("nan"),
                   "q1_retained": m["q1_retained"], "box_q1_retained": b["q1_retained"],
                   "q1_loss_vs_box": q1 / bq1 if bq1 else float("nan"),
                   "log2_shift": m["log2_shift"], "box_log2_shift": b["log2_shift"],
                   "iso_off": fv.get("iso_off", float("nan")), "box_iso_off": fb.get("iso_off", float("nan")),
                   "shift_box_loss": fv.get("shift_loss", float("nan")), "box_shift_box_loss": fb.get("shift_loss", float("nan")),
                   "id_loss": fv.get("id_loss", float("nan")), "box_id_loss": fb.get("id_loss", float("nan")),
                   "denoise_s": m["seconds"], "learn_s": float(lg["learn_s"]) if lg else float("nan"),
                   "learn_share": learn_share, "pairs": lg.get("pairs", ""),
                   "parents": lg.get("parents", ""), "skipped_present": lg.get("skipped_present", ""),
                   "fallback": lg.get("fallback", "")}
            row["pass"] = bool(row["bracketed"] and loss <= 1.05 * bloss and q1 <= 1.05 * bq1
                               and m["log2_shift"] >= b["log2_shift"]
                               and row["iso_off"] <= row["box_iso_off"]
                               and (v != "v3c" or learn_share < 0.10))
            rows.append(row)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{'run':14} {'var':4} {'removed':>9} {'ret':>6} {'box':>6} {'q1':>6} {'box':>6} {'shift':>6} {'box':>6} {'iso/off':>7} {'box':>6} pass")
    for r in rows:
        print(f"{r['label']:14} {r['variant']:4} {r['removal']:9d} {r['retained']:6.2f} {r['box_retained']:6.2f} "
              f"{r['q1_retained']:6.2f} {r['box_q1_retained']:6.2f} {r['log2_shift']:6.3f} {r['box_log2_shift']:6.3f} "
              f"{r['iso_off']:7.3f} {r['box_iso_off']:6.3f} {'PASS' if r['pass'] else 'fail'}"
              f"{'' if r['bracketed'] else ' (unbracketed)'}")
    for r in rows:
        if r["variant"] == "v3c":
            print(f"{r['label']:14} v3c learn {r['learn_s']:.2f}s of {r['denoise_s']:.1f}s ({100*r['learn_share']:.1f}%), "
                  f"pairs {r['pairs']}, parents {r['parents']}, skipped present {r['skipped_present']}, fallback {r['fallback']}")
    v3c = [r for r in rows if r["variant"] == "v3c"]
    print(f"v3c: {sum(r['pass'] for r in v3c)}/{len(v3c)} runs pass -> "
          f"{'PASS' if v3c and all(r['pass'] for r in v3c) else 'FAIL'}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
