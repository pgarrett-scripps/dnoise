# Auto mode: exact speedup (commit 20a1d32)

Rule: same estimates, kept counts and picks as 2e2d8cf, default output
byte-identical to v0.7.0, no fewer frames or settings.

## Profile before (2e2d8cf, ajs job 4303, exclusive, 20 threads)

Share of thread-seconds in the 40-frame loop (mean of 2 reps). The profiler ran
the first grid pass once more on its own, so idle is a little high.

| part | dia5_A1 | dda5_A1 |
|---|---|---|
| frame decode (5 frames per sample) | 5% | 4% |
| support filter on the 4 neighbour frames | 36% | 32% |
| near() matching | 12% | 6% |
| shared first grid pass | 9% | 7% |
| 16 second passes | 19% | 27% |
| idle threads | 19% | 25% |

## Changes, in order (CPU user seconds, auto_estimate on dda5_A1, 4 threads)

| build | user s |
|---|---|
| 2e2d8cf | 38.2 |
| sliding-window span kernel, sweep near(), four parallel parts per frame | 27.9 |
| word-level bit search for runs (v3) | 19.8 |
| final (packed sort, outputs only for visited points) | about 17.5 |

Tried and dropped: radix sort of frames (about 4%, under the 10% stop line).

## Identity

- `identity.sh` (job 4343): auto_estimate output byte-identical to 2e2d8cf on
  all 30 counted runs, check A frames and even frames (60 of 60).
- `../identity/identity.sh` (job 4344): default output identical to v0.7.0 on
  one DDA and one DIA run.

## Timing (ajs exclusive, 20 threads, 3 reps, mean seconds)

`time_split.sh` (job 4347): `chosen` is the auto-picked setting given as plain
flags (dia5_A1 L4 gap 2, dda5_A1 L3 gap 4), so `chosen - default` is the cost of
the setting and `auto - chosen` the cost of the estimator.

| run | default | chosen | auto | estimator | setting | total |
|---|---|---|---|---|---|---|
| dia5_A1 | 26.34 | 27.89 | 30.45 | +2.6 s (+9.7%) | +1.5 s | +15.6% |
| dda5_A1 | 10.27 | 14.43 | 16.26 | +1.8 s (+18%) | +4.2 s | +58% |

Before (Check D, 2e2d8cf): auto total +26% DIA, +72% DDA. `time.sh` runs
(timing_v1.tsv after the first changes, timing_final.tsv final) agree with the
split above.
