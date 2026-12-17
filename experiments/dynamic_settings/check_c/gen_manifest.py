"""Batch manifest for the dda5 auto arm: auto.toml + ms1_polygon + auto, one job per run."""
import json
import sys
import tomllib

toml, out, den, threads = sys.argv[1:5]
cfg = tomllib.load(open(toml, "rb")) | {"ms1_polygon": True, "auto": True, "threads": int(threads)}
jobs = []
for ln in sys.stdin.read().splitlines():
    label, path = ln.split("\t")
    jobs.append({"input": path, "output": f"{den}/{path.rsplit('/', 1)[1]}", "config": cfg})
json.dump({"schema_version": 1, "jobs": jobs}, open(out, "w"), indent=1)
