"""Exit nonzero unless two .d outputs hold the same frames, tables and provenance.

The frame binary must match byte for byte (same build of zstd on both sides).
Every analysis.tdf table must hold the same rows. Provenance must match once
fields that differ between any two runs (timings, timestamps, thread count,
host) are dropped.
"""
import json
import sqlite3
import sys
from pathlib import Path

VOLATILE = {"elapsed_seconds", "timestamp", "started", "finished", "worker_threads",
            "host", "hostname", "created", "time", "date", "threads", "duration_seconds",
            "build_revision", "completed_unix_seconds"}


def tables(d: Path) -> dict:
    c = sqlite3.connect(f"file:{d / 'analysis.tdf'}?mode=ro", uri=True)
    names = [r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
    return {n: sorted(map(repr, c.execute(f'SELECT * FROM "{n}"'))) for n in names}


def scrub(x):
    if isinstance(x, dict):
        return {k: scrub(v) for k, v in x.items() if k not in VOLATILE}
    if isinstance(x, list):
        return [scrub(v) for v in x]
    return x


def main(a: Path, b: Path) -> None:
    bad = []
    if (a / "analysis.tdf_bin").read_bytes() != (b / "analysis.tdf_bin").read_bytes():
        bad.append("analysis.tdf_bin bytes differ")
    ta, tb = tables(a), tables(b)
    if ta.keys() != tb.keys():
        bad.append(f"table lists differ: {sorted(ta.keys() ^ tb.keys())}")
    for n in sorted(ta.keys() & tb.keys()):
        if ta[n] != tb[n]:
            bad.append(f"table {n} differs")
    pa = scrub(json.loads((a / "dnoise.provenance.json").read_text()))
    pb = scrub(json.loads((b / "dnoise.provenance.json").read_text()))
    if pa != pb:
        bad.append("provenance differs: " + json.dumps(pa)[:400] + " vs " + json.dumps(pb)[:400])
    others = sorted({p.name for p in a.iterdir()} ^ {p.name for p in b.iterdir()})
    if others:
        bad.append(f"file lists differ: {others}")
    print(a.name, "IDENTICAL" if not bad else "DIFFERENT", *bad, sep="\n  ")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
