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

Rule: PASS if the LFQ count of `auto_bg` is not more than 0.5% below `auto` on any scored
run AND above `control` on at least 4 of 6. A run where background removes under 1% of
auto's MS1 points has no effect: it does not count toward the 4.

Added after the denoising and before the first search: the control is a coarse step. One
more scan of length removes 7.6 to 38% of auto's MS1 points on the seven runs denoised so
far, background 0.3 to 11.4%. A control that removes much more is easy to beat. The rule is
unchanged, and `verdict.csv` also gives, as a side comparison that does not decide, the
count on the straight line between auto and control at the number of points background keeps
(`lfq_line`).
