"""Exit nonzero unless two .d outputs hold the same data.

Every analysis.tdf table must hold the same rows, leaving out Frames.TimsId.
Provenance must match once run-specific fields and the binary's size are
dropped. The frames' points are compared by examples/frame_digest.
"""
import json
import sqlite3
import sys
from pathlib import Path

VOLATILE = {"elapsed_seconds", "worker_threads", "threads", "build_revision",
            "completed_unix_seconds", "output_binary_bytes"}


def tables(d):
    c = sqlite3.connect(f"file:{d / 'analysis.tdf'}?mode=ro", uri=True)
    names = [r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
    out = {}
    for n in names:
        cols = [r[1] for r in c.execute(f'PRAGMA table_info("{n}")')]
        if n == "Frames":
            assert "TimsId" in cols
            cols.remove("TimsId")
        sel = ", ".join(f'"{x}"' for x in cols)
        out[n] = (cols, sorted(map(repr, c.execute(f'SELECT {sel} FROM "{n}"'))))
    return out


def scrub(x):
    if isinstance(x, dict):
        return {k: scrub(v) for k, v in x.items() if k not in VOLATILE}
    return [scrub(v) for v in x] if isinstance(x, list) else x


a, b = map(Path, sys.argv[1:3])
ta, tb = tables(a), tables(b)
bad = [f"table {n}" for n in sorted(ta.keys() | tb.keys()) if ta.get(n) != tb.get(n)]
pa, pb = (scrub(json.loads((d / "dnoise.provenance.json").read_text())) for d in (a, b))
if pa != pb:
    bad.append("provenance")
if (a / "dnoise.config.toml").read_bytes() != (b / "dnoise.config.toml").read_bytes():
    bad.append("config")
if {p.name for p in a.iterdir()} != {p.name for p in b.iterdir()}:
    bad.append("file list")
size = [(d / "analysis.tdf_bin").stat().st_size for d in (a, b)]
print(a.name, "tables+provenance", "IDENTICAL" if not bad else f"DIFFERENT {bad}", "bin bytes", *size)
sys.exit(bool(bad))
