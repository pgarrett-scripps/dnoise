# Five fixes after 923566d: checks

Commits: 153d4da (Ctrl-C, lock), docs, d37d129 (auto robustness), 4a661a5
(record copy), then the shared streak kernel.

## Identity with v0.7.0 (`identity.sh`, ajs job 5967)

dia5_A1, dda5_A1 and HeLa 156 pg at default settings, dda5_A1 and dia5_A1 with
`--denoise-msms`: the points of every frame, every `analysis.tdf` column except
`Frames.TimsId`, the recipe and the provenance are identical. The provenance
comparison leaves out times, thread count, build revision and
`output_binary_bytes`.

Copied records change the size of `analysis.tdf_bin` (bytes, v0.7.0 to new):
dia5_A1 1,973,948,219 to 1,979,785,785 (+0.30%), dda5_A1 335,299,116 to
335,637,790 (+0.10%), HeLa 156 pg 61,004,738 to 60,960,879 (-0.07%). With
`--denoise-msms` nothing is copied and the size is the same.

Auto estimates: byte-identical to 2e2d8cf on the 30 runs, both frame sets
(`../dynamic_settings/speed/identity.sh`, ajs job 5968).

## Timing (ajs exclusive, 20 threads, not contended, not throttled)

Seconds, median of 3 (`time.sh`, job 5969, all values in `timing.tsv`):

| build | dia5_A1 | dda5_A1 |
|---|---|---|
| v0.7.0 | 29.45 | 11.70 |
| d37d129 (items 1 to 3) | 30.43 | 11.48 |
| 4a661a5 (plus record copy) | 29.41 | 11.55 |
| final (plus kernel) | 24.15 | 8.98 |

Record copy alone on top of the kernel, median of 5 (`time_copy.sh`, job 6133,
`timing_copy.tsv`):

| | dia5_A1 wall | dia5_A1 CPU | dda5_A1 wall | dda5_A1 CPU |
|---|---|---|---|---|
| encode again | 25.09 | 270 | 8.92 | 111 |
| copy | 23.41 | 247 | 8.70 | 109 |

On dia5_A1 the two sets of five do not overlap. On dda5_A1 they do.

## Why untouched frames are still decoded

`MaxIntensity` and `SummedIntensities` in the raw `Frames` table differ from
the values v0.7.0 computes on every MS/MS frame of these three runs, so they
cannot be taken over. The decode also finds damaged frames.
