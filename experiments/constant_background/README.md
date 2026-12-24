# Constant background with auto mode, one Sage DDA test

Question: does `--constant-background` on top of `--auto` help label-free quantification
more than simply filtering a bit harder? Rule and arms fixed by the lead on 2026-12-23,
scripts committed before the first run. One scoring, no tuning.

Setup of auto mode's check C (results/auto-mode, experiments/dynamic_settings/check_c):
paper config without length and gap (`auto.toml`), `--ms1-polygon`, Sage 0.15.0-beta.1,
paper `sage.json`, `hybrid.fasta`, one search per group and arm. Binary: c4491e6.

Arms:
- `auto`: `--auto`, per run.
- `auto_bg`: `--auto --constant-background`.
- `control`: auto's gap with the shortest length that keeps no more MS1 points than
  `auto_bg`.
- `original`: raw files. Searches reused from check C and the paper, which have the same
  Sage version, parameters, database and run list. The auto search of check C is not
  reused, because an older binary made its input.

Scored runs: scp_hela_156pg, scp_hela_1ng, scp_hela_10ng, scp_tcell_1, scp_tcell_40,
ultra_hye_5min. scp_tcell_5 and ultra_hye_15min are searched with their groups, so that the
searches match the cached originals. They are reported but do not count.

Rule: PASS if (1) the LFQ count of `auto_bg` is not more than 0.5% below `auto` on any of
the 6 scored runs, and (2) it is above the straight line between `auto` and `control`, at
the number of MS1 points `auto_bg` keeps, on at least 4 of the runs where background
removes 1% or more of auto's MS1 points. `auto_bg` against `control` itself is reported as
information.

The lead changed (2) on 2026-12-23, after the denoising and before any search result
existed. It read "above `control` on at least 4 of 6". The control is a coarse step: one more
scan of length removes 7.6 to 38% of auto's MS1 points on the seven runs denoised by then,
background 0.3 to 11.4%, so a control that removes much more was easy to beat.

## Result: FAIL on both parts

Scored once on 2026-12-23, jobs 8100 to 8114. Full numbers in `results.csv` and `verdict.csv`.

| run | MS1 points removed from auto, % | bytes saved, % | LFQ auto / background / control | background vs auto, % | vs line, % |
|---|---|---|---|---|---|
| scp_hela_156pg | 10.0 | 5.4 | 4168 / 4146 / 3614 | -0.53 | +5.2 |
| scp_hela_1ng | 11.4 | 5.4 | 10025 / 9974 / 9652 | -0.51 | +1.6 |
| scp_hela_10ng | 3.2 | 1.3 | 18349 / 18259 / 18205 | -0.49 | -0.16 |
| scp_tcell_1 | 5.3 | 1.8 | 7256 / 7205 / 6663 | -0.70 | +1.9 |
| scp_tcell_40 | 1.8 | 0.6 | 18057 / 17966 / 17644 | -0.50 (0.504) | -0.05 |
| ultra_hye_5min | 0.3 | 0.2 | 2579 / 2579 / 2469 | 0.00 | no effect |

1. More than 0.5% below auto on 4 of 6 runs. Three of the four miss by under 0.03 points.
2. Above the line on 3 of the 5 runs with an effect, 4 needed.

Identifications at 1% are the same in every arm, because MS/MS is not touched. Background
never quantified more than auto on a scored run.
