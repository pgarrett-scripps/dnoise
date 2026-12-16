# Dynamic setting picker, confirm on 17 unseen runs: FAIL

Rules fixed by the lead before the runs (brief 2026-12-16 15:16). Method frozen: confirm/dyn.py is byte-identical to pilot/dyn.py.

| thr | mean kept pts % | picker worst | fixed worst | d worst (need >= +5) | picker avg | fixed avg | d avg (need >= -1) | result |
|---|---|---|---|---|---|---|---|---|
| 85 | 35.6 | 78.6 (dia5_B2) | 73.2 (gap 2) | +5.48 | 87.8 | 88.8 (gap 2) | -0.98 | pass |
| 90 | 43.1 | 85.7 (dia5_B2) | 80.9 (gap 4) | +4.79 | 92.5 | 92.8 (gap 4) | -0.31 | fail |

Fixed comparator: per gap line, each run's true_mean interpolated over L to the picker's mean kept points, better gap line per criterion.

Answer key (non-empty real boxes >= 1.5 x shifted): 16 of 17 counted. Excluded: pro_k562 (29% vs 28%, calibration offset scan 10 tof 12).
pro_k562 and pilot pro_a549 are the two timsTOF Pro runs (otof 6.2, identical MzCalibration). Every counted DDA run calibrates to within scan 1, tof 3 of the linear axes, these two land at tof 12 and 15 (search range +-15). Likely cause: the linear m/z to TOF and 1/K0 to scan approximation in dyn.py is off for these files by more than the box half-width and not by one constant offset, so the boxes sit on background. Not proven.

est_far_i vs true_mean (counted runs): DDA MAE 6.9 all settings (largest miss -26.7), 6.4 at thr 85 picks (-12.8), 4.0 at thr 90 picks (-8.4). DIA MAE 3.5 all settings (+9.1), 3.5 at thr 85 (+7.0), 3.0 at thr 90 (+4.6).

Files: picks.csv, verdict.csv, key.csv, est_error.csv, per-run CSVs, logs/. Run: ./run.sh LABEL (ajs jobs 4235-4251), then eval_dyn.py.
