"""Score the local-density pilot (README.md). Reads results/tally_*.tsv, writes results/gain.csv."""
import csv
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parent / "results"
FILES = [line.split("\t")[0] for line in open(R.parent / "runs.tsv")]


def hull(x, y):
    """Upper concave hull of the points, by ascending x."""
    out = []
    for p in sorted(zip(x, y)):
        while out and out[-1][0] == p[0]:
            out.pop()
        while len(out) > 1 and (out[-1][1] - out[-2][1]) * (p[0] - out[-2][0]) <= (p[1] - out[-2][1]) * (out[-1][0] - out[-2][0]):
            out.pop()
        out.append(p)
    return np.array(out).T


def front(x, y):
    """Settings that no other setting beats with fewer or equal points."""
    out = []
    for p in sorted(zip(x, y), key=lambda q: (q[0], -q[1])):
        if not out or p[1] > out[-1][1]:
            out.append(p)
    return np.array(out).T


def at(line, x):
    return float(np.interp(x, *line)) if line[0][0] <= x <= line[0][-1] else float("nan")


rows = []
for name in FILES:
    data = list(csv.DictReader(open(R / f"tally_{name}.tsv"), delimiter="\t"))
    settings = list(dict.fromkeys((int(r["L"]), int(r["gap"])) for r in data if r["L"] != "0"))
    assert len(settings) == 16

    def table(labels, fit, half):
        """Percent of all points and of all repeated signal, setting x class."""
        d = {(int(r["L"]), int(r["gap"]), int(r["class"])): (float(r["kept"]), float(r["signal"]))
             for r in data if (r["labels"], r["fit_half"], r["half"]) == (labels, str(fit), str(half))}
        total = np.sum([d[0, 0, c] for c in range(4)], axis=0)
        raw = np.array([[d[(*s, c)] for c in range(4)] for s in settings])
        return 100 * raw / total, raw.sum(axis=1), total

    both = [table("density", 0, h) for h in (0, 1)]
    pooled = 100 * (both[0][1] + both[1][1]) / (both[0][2] + both[1][2])
    ok = [i for i in range(16) if pooled[i, 1] >= 90]
    auto = min(ok, key=lambda i: pooled[i, 0]) if ok else int(np.argmax(pooled[:, 1]))
    for labels in ("density", "shuffled"):
        for fit in (0, 1):
            f, s = table(labels, fit, fit)[0], table(labels, fit, 1 - fit)[0]
            grid = np.indices((16,) * 4).reshape(4, -1)
            kept, signal = (sum(f[grid[c], c, k] for c in range(4)) for k in (0, 1))
            fixed = s.sum(axis=1)
            for ref, i in (("default", settings.index((5, 2))), ("auto", auto)):
                allowed = kept <= f[i, :, 0].sum() + 1e-9
                best = grid[:, np.argmax(np.where(allowed, signal, -np.inf))]
                x, y = (sum(s[best[c], c, k] for c in range(4)) for k in (0, 1))
                rows.append({
                    "file": name, "labels": labels, "fit": "even" if fit == 0 else "odd", "reference": ref,
                    "ref_setting": "L{}g{}".format(*settings[i]),
                    "classes": " ".join("L{}g{}".format(*settings[b]) for b in best),
                    "ref_kept": fixed[i, 0], "ref_signal": fixed[i, 1], "kept": x, "signal": y,
                    "gain_hull": y - at(hull(*fixed.T), x), "gain_front": y - at(front(*fixed.T), x),
                    "gain_ref": y - fixed[i, 1],
                })
with open(R / "gain.csv", "w", newline="") as out:
    w = csv.DictWriter(out, rows[0].keys())
    w.writeheader()
    w.writerows({k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()} for r in rows)
for r in rows:
    print("{file:15} {labels:8} fit {fit:4} {reference:7} {ref_setting:5} kept {ref_kept:6.2f} -> {kept:6.2f}  signal {ref_signal:6.2f} -> {signal:6.2f}  "
          "gain hull {gain_hull:+.2f} front {gain_front:+.2f} ref {gain_ref:+.2f}  [{classes}]".format(**r))
g = [r["gain_hull"] for r in rows if (r["labels"], r["fit"], r["reference"]) == ("density", "even", "default")]
assert len(g) == 5 and not np.isnan(g).any()
print("PASS" if sum(v >= 3 for v in g) >= 3 and min(g) >= -1 else "FAIL", "gains", " ".join(f"{v:+.2f}" for v in g))
