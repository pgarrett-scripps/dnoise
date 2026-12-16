"""Experiment B: learned halo v3 against the box at matched removal (stdlib only).

Reads halo_v3's per-run CSVs. For each learned variant (v3a, v3b, v3c) the box
sweep on the same run and score frames is interpolated linearly in points
removed to the variant's removal, and compared on:
  signal loss  intensity removed from ID boxes (A1) or instrument-picked
               precursor boxes (other runs), as a share of their intensity;
  shifted loss the same for the +7.3 Th shifted boxes (background control);
  iso/off      isotope-position removal rate over random-offset removal rate.
Bar (fixed by the lead before the run): on every run, signal loss within 5% of
the box or lower, iso/off no higher than the box, replicate agreement
reported, learn time under 10% of denoise time.

usage: python3 summarize.py SCORES_DIR OUT.csv
"""
import csv
import sys
from pathlib import Path

ORDER = ["A1", "A2", "B1", "pro2_hela_y12", "pro_a549", "ht_hela_50ng", "scp_hela_10ng"]


def f(r, k):
    return float(r[k])


def metrics(r, signal):
    sig = f(r, f"{signal}_lost") / max(f(r, f"{signal}_int"), 1)
    shift = f(r, "shift_lost") / max(f(r, "shift_int"), 1)
    iso = f(r, "iso_removed") / max(f(r, "iso_base"), 1)
    off = f(r, "off_removed") / max(f(r, "off_base"), 1)
    return {"removed": f(r, "removed"), "signal_loss": sig, "shift_loss": shift,
            "iso_off": iso / off if off else float("nan")}


def interp(curve, x, key):
    pts = sorted((c["removed"], c[key]) for c in curve)
    if not pts[0][0] <= x <= pts[-1][0]:
        return float("nan")
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return y0 if x1 == x0 else y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return float("nan")


def main(scores, out):
    rows, agree = [], []
    for label in ORDER:
        path = Path(scores) / f"{label}.csv"
        if not path.exists():
            continue
        data = list(csv.DictReader(open(path)))
        signal = "id" if label == "A1" else "prec"
        curve = [metrics(r, signal) for r in data if r["variant"] == "box"]
        for r in data:
            if r["variant"] == "agree":
                agree.append((label, r["param"]))
                continue
            if r["variant"] == "box":
                continue
            m = metrics(r, signal)
            b = {k: interp(curve, m["removed"], k) for k in ("signal_loss", "shift_loss", "iso_off")}
            learn, den = f(r, "learn_s"), f(r, "denoise_s")
            rows.append({
                "label": label, "variant": r["variant"], "signal": signal,
                "removed": int(m["removed"]), "fallback": r["fallback"], "parents": r["parents"],
                "signal_loss": m["signal_loss"], "box_signal_loss": b["signal_loss"],
                "signal_vs_box": m["signal_loss"] / b["signal_loss"] if b["signal_loss"] else float("nan"),
                "shift_loss": m["shift_loss"], "box_shift_loss": b["shift_loss"],
                "iso_off": m["iso_off"], "box_iso_off": b["iso_off"],
                "learn_s": learn, "denoise_s": den, "learn_share": learn / den,
                "pass_signal": m["signal_loss"] <= 1.05 * b["signal_loss"],
                "pass_iso": m["iso_off"] <= b["iso_off"],
                "pass_time": learn / den < 0.10,
            })
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{'run':15} {'var':4} {'removed':>8} {'sig':>7} {'box':>7} {'x box':>6} {'iso/off':>7} {'box':>6} {'learn%':>6}  pass")
    for r in rows:
        ok = r["pass_signal"] and r["pass_iso"] and r["pass_time"]
        print(f"{r['label']:15} {r['variant']:4} {r['removed']:8d} {100*r['signal_loss']:6.3f}% {100*r['box_signal_loss']:6.3f}% "
              f"{r['signal_vs_box']:6.2f} {r['iso_off']:7.3f} {r['box_iso_off']:6.3f} {100*r['learn_share']:5.1f}%  "
              f"{'PASS' if ok else 'fail'}{' (fallback)' if r['fallback'] == 'true' else ''}")
    for label, a in agree:
        print("agreement", label, a)
    for v in ("v3a", "v3b", "v3c"):
        sel = [r for r in rows if r["variant"] == v]
        n = sum(r["pass_signal"] and r["pass_iso"] and r["pass_time"] for r in sel)
        print(f"{v}: {n}/{len(sel)} runs pass -> {'PASS' if sel and n == len(sel) else 'FAIL'}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
