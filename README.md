# dnoise

[![CI](https://github.com/pgarrett-scripps/dnoise/actions/workflows/ci.yml/badge.svg)](https://github.com/pgarrett-scripps/dnoise/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/dnoise.svg)](https://crates.io/crates/dnoise)
[![Docs.rs](https://docs.rs/dnoise/badge.svg)](https://docs.rs/dnoise)
[![License](https://img.shields.io/crates/l/dnoise.svg)](#license)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21959649.svg)](https://doi.org/10.5281/zenodo.21959649)

Denoise Bruker timsTOF `.d` folders. Real ions form vertical streaks along the
ion-mobility axis. Chemical and electronic noise is short, isolated, or
scattered. dnoise keeps the streaks and drops the rest, writing a cleaned `.d`
that stays drop-in compatible with the Bruker SDK and existing search tools.

![A real timsTOF MS1 frame: kept signal forms streaks, discarded noise is scattered](docs/graphical_abstract.png)

Across 72 ddaPASEF + diaPASEF benchmark runs: **35-53% smaller** native
binaries, LFQ accuracy preserved, and at most a 2.3% change in
identifications. Those numbers were measured with **v0.4.0** at its defaults,
with no per-run tuning. The defaults changed in 0.5.0
([what differs](#defaults-and-the-benchmarked-configuration)), and the 72 runs
have not been repeated with them. They come from one instrument and two
gradients, though, so other instruments and sample types are untested. Validate
on your own data before committing: `--dry-run` reports the reduction without
writing anything. MS1-only mode (the default) preserves MS/MS spectra.
Validate downstream identification and quantification results for your workflow.

## Install

```bash
cargo install dnoise
```

Or download a prebuilt binary (CLI + GUI, Linux/macOS/Windows) from the
[releases page](https://github.com/pgarrett-scripps/dnoise/releases).

## Usage

No flags are needed:

```bash
dnoise input.d output.d
```

```text
INFO dnoise::writer: denoise: frame inventory scheme="ddaPASEF" frames=8639 ms1=786 msms=7853
INFO dnoise::writer: MS1 selection-polygon gate active
INFO dnoise::writer: denoise: complete frames=8639 raw_points=300509979 kept_points=110092035 kept_pct=36.64
```

By default only **MS1** frames are filtered, so MS/MS spectra are
untouched. Acquisition-aware gates detect whether the
run is ddaPASEF or diaPASEF and apply the matching geometry automatically. On
runs where a gate's geometry is absent it is a silent no-op.

Useful variations:

| Command | What it does |
|---|---|
| `dnoise in.d --in-place` | Replace input after validation, with recovery on installation failure. |
| `dnoise in.d out.d --dry-run` | Report the reduction without writing anything. |
| `dnoise in.d out.d --denoise-msms` | Also denoise MS/MS spectra (changes IDs, re-search to measure). |
| `dnoise in.d out.d --config my.toml` | Load parameters from a TOML file ([example](dnoise.toml)). |
| `dnoise in.d out.d --report run.json` | Write effective config + reduction stats as JSON. |
| `dnoise in.d out.d --skip-validation` | Skip full input/output decoding checks; keep structural and file-safety checks. |
| `dnoise validate out.d` | Check metadata and decode every output frame. |
| `dnoise metadata out.d` | Read the processing history stored inside the folder. |
| `dnoise batch jobs.json` | Process a portable batch manifest. |

Every completed output includes **`dnoise.provenance.json`** (version, exact
settings, statistics, and processing history) and **`dnoise.config.toml`** (a
reusable recipe). These files travel with the `.d` folder. See
[processing metadata](docs/provenance.md) and [batch workflows](docs/batch.md).

Every knob (filter parameters, per-gate control, region-of-interest cropping,
smoothing and centroiding stages, logging) is documented in the
**[full reference](docs/reference.md)** and in `dnoise --help`. `dnoise -h` lists
only the everyday options. The method
itself is described in [ALGORITHM.md](ALGORITHM.md).

## Library usage

dnoise is also a Rust library ([docs.rs](https://docs.rs/dnoise)). Depend on it
without the CLI's dependencies:

```toml
[dependencies]
dnoise = { version = "0.7", default-features = false }
```

```rust,no_run
use dnoise::{FilterParams, Stages, denoise};
use std::path::Path;

let stats = denoise(
    Path::new("input.d"),
    Path::new("output.d"),
    &FilterParams::default(),
    &Stages::default(), // optional stages (halo, gates, smoothing, centroiders); all off
    false,              // don't overwrite an existing output
)?;
println!("{} -> {} points", stats.raw_points, stats.kept_points);
# Ok::<(), dnoise::DnoiseError>(())
```

A lower-level API exposes the filter on in-memory frames (`FlatFrame`,
`filter_iterated`) and the type-2 codec directly. See
[docs.rs](https://docs.rs/dnoise) and [docs/reference.md](docs/reference.md).

## Neighbor support (experimental)

Use nearby matching observations to support weak signals during filtering:

```bash
dnoise input.d output.d --denoise-msms \
  --prm-neighbor-radius 1 --dia-neighbor-radius 1 --ms1-neighbor-radius 1
```

Each radius defaults to **0** (off). `1` uses the previous and next compatible
observation, within **5 seconds** of the current frame. PRM matches targets; DIA
matches isolation windows; MS1 skips fragment frames. The combined spectrum only
informs filtering: output retains native points and intensities unless optional
smoothing/centroiding is enabled. Quantitative accuracy remains unvalidated.
See [neighbor options, boundaries, and validation](docs/neighbors.md).

## Auto settings (experimental)

`--auto` chooses `--min-feature-length` and `--max-internal-gap` from the data
instead of using the fixed defaults:

```bash
dnoise input.d output.d --auto                 # limit 90
dnoise input.d output.d --auto --auto-limit 85
```

What it measures: on 40 MS1 frames spaced evenly over the run, a point counts as
supported when a point of a loose streak (length 3, gap 4) sits within 3 scans
and 2 TOF indices of it in the previous or next MS1 frame. The same test against
MS1 frames about 40 s away gives the rate of chance support. Supported minus
chance-supported intensity estimates the real, repeated MS1 signal. For each
setting on the grid (length 2, 3, 4, 5, 6, 8, 10, 12 by gap 2, 4) auto mode
computes the share of that estimate the setting keeps, and picks the setting that
keeps the fewest points while keeping at least the limit (default 90%). If no
setting reaches it, the one with the highest estimate is used. No precursor
table or search result is read, so DDA and DIA runs are treated the same.

- **One setting per dataset.** In `dnoise batch`, every job with
  `"auto": true` shares one setting: the fewest mean kept points among settings
  that reach the limit in every run (else the highest worst-run estimate). Those
  jobs must share `auto_limit` and the other filter settings. With `mz_ppm` each
  run is estimated with the TOF width of its own calibration.
- **Reproducible with plain flags.** The chosen length and gap are written to
  `dnoise.config.toml` and `dnoise.provenance.json` like any explicit setting,
  and logged with every run's estimates. `--report` adds an `auto` section.
- **Conflicts and fallbacks.** An explicit length or gap together with `--auto`
  is an error, so remove both from a config file (the example
  [dnoise.toml](dnoise.toml) sets them) before turning auto on. A run that
  cannot be read, has too few MS1 frames or no repeated MS1 signal is left out of
  the estimate with a warning. If no run can be estimated, the defaults are used.
- **Validation.** Checked against precursor positions on DDA and DIA runs, and
  against Sage identifications and label-free quantification on DDA runs only.
  Identifications on DIA after auto mode are untested. Scripts and results are on
  the [results/auto-mode](https://github.com/pgarrett-scripps/dnoise/tree/results/auto-mode/experiments)
  branch.
- **What the estimate covers.** The streak filter only. The MS1 gates, the halo
  filter and any m/z, mobility or intensity crop are not part of it. With a
  retention-time crop only frames inside it are sampled.

Config-file keys: `auto = true`, `auto_limit = 90`.

**Low-signal warning.** With neither a length, a gap nor `--auto` set, dnoise runs the
same estimate for the default settings first and warns when they would keep less than
76% of a file's repeated MS1 signal, as happens with low-input samples:

```text
the default settings would keep only about 50% of this file's repeated MS1 signal. This often happens with low-input samples. Try --auto (it would pick length 2, gap 4).
```

It only warns. The output is the same with and without it. Dense files (a median above
270,000 raw points per MS1 frame) are not checked, because the estimate is slow there, so
they get no warning. Both limits were chosen on the same 30 runs. 6 of them are flagged,
and none of the 13 dense ones was. Neither limit has been tested on other runs. Turn the
check off with `--no-signal-check` or `signal_check = false`.

## Optional filters (experimental)

Two further MS1 filters, both **off by default**. Neither beat the plain
streak filter in our tests, so use them to explore, not as an upgrade:

```bash
dnoise input.d output.d --halo-learned --constant-background
```

| Flag | What it does | Measured (Sage label-free quantification, DDA runs) |
|---|---|---|
| `--halo-learned` | Learns from the run how bright the halo around an ion is, instead of using the fixed `--halo-*` box. | Within 0.13 percentage points of the box. |
| `--constant-background` | Drops points whose position is also occupied minutes before and after. | With `--auto` on 6 low-input runs: 0 to 11% fewer points, but 0 to 0.7% fewer quantified precursors. Not recommended by default. |

Neither was tested on DIA. They can be combined with each other, the MS1 gates and the
crop. `--halo-learned` cannot be combined with `--ms1-neighbor-radius`. `--auto` works
with both, but its estimate covers the streak filter only: it picks the same length and
gap with and without them. Rules and limits:
[docs/reference.md](docs/reference.md#learned-halo-and-constant-background).

## Compatibility

Type-2 synchro-PASEF, midia-PASEF, and Slice-PASEF examples are supported through
the DIA path, including experimental MS/MS and neighbor filtering. See
[downloaded examples, geometry handling, and validation](docs/acquisition-examples.md).

prm-PASEF type-2 `.d` files support automatic detection and checked target/event
metadata. By default, only MS1 is denoised and PRM fragments are preserved unless
explicitly cropped. **`--denoise-msms` enables experimental PRM fragment filtering
within each isolation event**; validate quantitative results before routine use.
Discovery acquisition gates stay disabled. `--all-frames` is rejected for PRM;
mixed/unknown acquisitions reject all fragment denoising. See
[targeted proteomics support and validation](docs/targeted.md).

dnoise reads compression **type 2** `.d` input and always
writes type 2, byte-layout compatible with the Bruker SDK / `timsdata` DLL.
Validate any output with
`cargo run --release --example validate -- <PATH.d>`.

## Defaults and the benchmarked configuration

The streak filter defaults are the ones benchmarked in the paper. The other MS1
defaults changed in 0.5.0, so the current version keeps a slightly different set
of points than the benchmarked v0.4.0:

| | v0.4.0 (benchmarked) | 0.5.0 and later |
|---|---|---|
| Halo `peak_fraction` | 0.15 | 0.10 |
| MS1 gate pads (each side) | none | 3 Th and 0.015 1/K0 |
| MS1 stage order | streak, halo, gate | streak, gate, halo |
| Extent of a feature kept by a gate | up to 0.1 1/K0 beyond its inside points | whole feature |

The first two can be set back with `--halo-peak-fraction 0.15
--ms1-polygon-mz-pad 0 --ms1-polygon-im-pad 0 --dia-ms1-mz-pad 0
--dia-ms1-im-pad 0`. The last two cannot, so use v0.4.0 for the exact benchmarked
output.

## Reproducing the paper

The accompanying manuscript's results were produced with the
[dnoise v0.4.0 release](https://github.com/pgarrett-scripps/dnoise/releases/tag/v0.4.0).
The original submission used v0.1.0, archived on Zenodo under
[10.5281/zenodo.21959650](https://doi.org/10.5281/zenodo.21959650); 0.4.0
changes the default MS1 gates, so its output differs (see the 0.4.0 entry in
[CHANGELOG.md](CHANGELOG.md)). The raw
benchmark `.d` files are public on PRIDE
([PXD070049](https://www.ebi.ac.uk/pride/archive/projects/PXD070049)); the
manuscript and Supporting Information report the complete dnoise parameters
and downstream search settings.

## Citing this work

If you use dnoise in your research, please cite it. Machine-readable metadata is
in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button reads it),
and each tagged release is archived on Zenodo.

> Garrett, P., Diedrich, J. K., & Yates, J. R. III. dnoise (version 0.7.0) [Software].
> Zenodo. https://doi.org/10.5281/zenodo.21959649

The accompanying paper has been submitted to the *Journal of
the American Society for Mass Spectrometry*. Its preprint and journal citation
will be added here when available.

Planned maintenance, usability improvements, and research extensions are in the
[project roadmap](ROADMAP.md).

## License

Licensed under the [MIT License](LICENSE).
