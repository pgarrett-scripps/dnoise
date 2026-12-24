# Ghost halo: FAIL on steps a and b

A halo filter learned as a list of fixed TOF-index distances ("ghosts"), against the
box halo (peak fraction 0.10). Rule fixed by the lead before any score. Failed after the
one allowed tuning round, so no Sage search was run, step d (time) was not measured, and
the filter (`dnoise-core/src/ghost.rs`) is not connected to the pipeline. The box stays
the default.

- **a** Real signal lost: share of MS1 intensity in precursor boxes that the filter
  removes, on every fifth MS1 frame (never learned from). Must not exceed the box's on
  any run and be lower on most. A1 uses identified precursors, the others the
  instrument's precursor picks.
- **b** Ghosts left: extra points per ion at the run's 8 strongest distances, each
  floored at 0. Must not exceed the box's by more than 0.1. The distances come from the
  learning frames and were written down before scoring.

Default setting, then the setting auto mode picks (box / ghost):

| run | a, % lost, default | a, auto | b, left per ion, default | b, auto | result |
|---|---|---|---|---|---|
| A1 | 0.046 / 0.011 | 0.052 / 0.011 | 1.67 / 1.48 | 1.74 / 1.52 | pass |
| A2 | 0.093 / 0.054 | 0.110 / 0.053 | 1.57 / 1.23 | 1.64 / 1.28 | pass |
| B1 | 0.085 / 0.039 | 0.104 / 0.039 | 1.32 / 1.54 | 1.40 / 1.64 | fails b |
| ht_hela_50ng | 0.153 / 0.119 | 0.151 / 0.111 | 0.75 / 2.35 | 0.83 / 2.81 | fails b |
| pro2_hela_y12 | 0.105 / 0.105 | 0.124 / 0.124 | 0.04 / 0.04 | 0.04 / 0.04 | box ran, 223 parents |
| scp_hela_10ng | 0.158 / 0.185 | 0.161 / 0.181 | 1.38 / 2.33 | 1.39 / 2.49 | fails a and b |
| scp_tcell_40 | 0.155 / 0.172 | 0.158 / 0.167 | 2.36 / 2.83 | 2.40 / 3.06 | fails a and b |

A1, scp_hela_10ng and scp_tcell_40 were part of the lead's measurement of ghost
distances, so they are held out by frame, not by run.

Where the ghosts left on the failing runs sit (per ion, default setting). Learning is
per m/z band, two bands to each side of m/z 650; a distance is known when a learned
ghost lies within 1 TOF index of it:

| run | known in both bands | known in one | never learned |
|---|---|---|---|
| B1 | 1.36 | 0.18 | 0.00 |
| ht_hela_50ng | 1.50 | 0.83 | 0.02 |
| scp_hela_10ng | 1.03 | 0.75 | 0.55 (+100 above m/z 650) |
| scp_tcell_40 | 1.79 | 1.04 | 0.00 |

So most of what is left was at tested distances and spared, not missed in learning. The
tuning round says which test spares it: without the mobility-position test few ghosts are
left, but more real signal is lost than with the box on the Pro 2 and SCP tuning runs
(`results/tune_grid.tsv`). No variant met both a and b on the four tuning runs.

The list is not short either: 82 to 136 entries per run. Limits that cut it to 18 to 21
entries on two of the tuning runs left more ghosts there.
