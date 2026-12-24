# Length and gap by local point density, a pilot

Question: at the same number of points kept, does choosing length and gap by local
noise density keep more repeated MS1 signal than one setting for the whole run?

Method and rule fixed by the lead on 2026-12-23, scripts committed before any score.
Tool: `examples/local_density.rs`. No filter code or flag changes.

- **Frames and signal.** The 40 MS1 frames `--auto` samples and its estimator (support in
  the neighbour frames minus support about 40 s away, weighted by intensity). Fit on the
  even sampled frames, score on the odd ones.
- **Density** of a point: raw points in a window around it, without the 7 TOF columns
  (3 on each side) of its own streak. Per point, so a streak that crosses a class
  boundary can be kept in part. Isotopes and the halo of a bright ion still count.
- **Window**, one for all files: the smallest of +-10 scans x +-250 TOF indices, 20 x 500,
  25 x 1000, 50 x 2000, 50 x 4000 whose median count is at least 10 on every file, else the
  largest. Chosen from raw counts only (`results/counts.tsv`).
- **Classes.** 4, cut at the quartiles of the density of the fit frames' points.
- **Fit.** One of the 16 `--auto` settings per class (all 65,536 combinations), the most
  repeated signal with no more points than the reference on the fit frames.
- **Baseline.** The upper concave hull of the 16 fixed settings on the score frames, at the
  points the density result keeps there. Settings per class are a mixture, and random
  classes already reach the hull.

PASS: at the default's point count (L5 gap 2), a gain of at least 3 percentage points of
repeated signal on at least 3 of 5 files, and no file below -1. Otherwise FAIL, with no
retuning.

Information only: the `--auto` pick as reference, the gain over the default and over plain
interpolation, halves swapped, and class labels shuffled among the points of each half
(seed fixed), whose gain should be about 0 or slightly below.

Window chosen before any score: +-20 scans x +-500 TOF indices. Median counts 39
(scp_hela_156pg) to 236 (dda5_A1). At 10 x 250 the median on scp_hela_156pg is 6.

## Result: FAIL

Scored once on 2026-12-23 (jobs 8212 and 8233). Largest gain 0.51 percentage points, 3 were
needed on 3 of 5 files. Fit on the even sampled frames, scored on the odd ones. Full
numbers, halves swapped included, in `results/gain.csv`.

Gain in percentage points of repeated MS1 signal over the hull of fixed settings:

| file | at the default's points | shuffled labels | at the `--auto` pick's points | settings at the default's points, sparsest to densest class |
|---|---|---|---|---|
| scp_hela_156pg | -0.18 | -0.12 | 0.00 | L8g4 L6g4 L8g4 L12g2 |
| scp_tcell_5 | +0.11 | -0.11 | 0.00 | L8g4 L8g4 L8g4 L10g2 |
| ht_k562_100ng | +0.17 | 0.00 | +0.07 | L5g4 L5g2 L6g2 L8g2 |
| dda5_A1 | +0.51 | 0.00 | +0.25 | L5g2 L8g4 L6g4 L8g2 |
| dia5_A1 | 0.00 | 0.00 | -0.02 | L5g2 L5g2 L5g2 L5g2 |

With the halves swapped the gains at the default's points are -0.72 to +0.16. The shuffled
control is never above 0, so the comparison is sound. The density count alone takes 23 to
44% as long as the streak filter (single thread, 5 frames per file, not an exclusive timing).
