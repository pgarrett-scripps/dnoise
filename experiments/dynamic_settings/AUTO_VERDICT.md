# Auto mode (Rust, --auto, limit 90): checks A to D

Rules fixed by the lead (brief 2026-12-16 15:26). Result: A, B, C pass. D fails. Stopped at D as the brief says, no optimisation or retuning after it.

| Check | Result | Numbers |
|---|---|---|
| A port (dyn.py frames, 30 runs) | PASS | Rust vs Python est_far_i max diff 0.0, same pick 30/30 (also 0.0 on the presorted build, a2/) |
| B even frames, limit 90 | PASS | worst true_mean 87.3 (dia5_A1), average 93.0. Pilot/confirm picks 84.5 / 92.3, default 40.4 / 82.4. Worst DIA vs default +2.1 |
| C Sage, DDA | PASS | see check_c/check_c_auto.csv |
| D time, exclusive | FAIL | DIA dia5_A1 27.1 s to 34.1 s (+26%), DDA dda5_A1 10.4 s to 17.9 s (+72%), limit 25% |

Check C, auto vs default (low-input runs, per-run auto):

| run | auto | LFQ vs default | faithful vs default | vs line |
|---|---|---|---|---|
| ultra_hye_5min | L2g4 | +18.0% | +14.8 pp | outside line range (keeps more than len3gap4) |
| ultra_hye_15min | L2g4 | +6.4% | +17.7 pp | outside line range |
| scp_hela_156pg | L2g4 | +85.7% | +52.5 pp | outside line range |
| scp_hela_1ng | L2g4 | +23.1% | +54.8 pp | outside line range |
| scp_tcell_1 | L3g4 | +42.2% | +28.3 pp | LFQ -0.1%, faithful -0.4 pp (tie) |
| ht_hela_10ng | L4g4 | +21.4% | +22.2 pp | LFQ +0.5%, faithful -0.1 pp (tie) |

dda_5min (batch, one setting for six runs): auto chose L3g4, the same setting as the cached len3gap4 arm, so it ties that arm exactly. LFQ -0.56 to -0.90% vs default (rule: no more than 1% fewer), 0.9 to 1.45% below the line's LFQ envelope, faithful +0.2 to +1.4 pp vs default. Species ratios and protein CV equal len3gap4's (inside the earlier rule).

Check D: exclusive, not contended, clocks not flagged as throttled (peak 100 C). Auto costs about 7 s on both runs (40 sampled MS1 frames, 20 filter passes each plus support), so the share is largest on fast DDA runs.

Default output: byte-identical to v0.7.0 on one DDA and one DIA run (identity/identity.sh, IDENTITY_OK). Tests and workspace clippy green.
