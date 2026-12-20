# CHL2 whitepaper — v2.0.0

**[Current manuscript](whitepaper.tex)** · [Supplement](SUPPLEMENT.md)

The build produces `docs/whitepaper.pdf` locally. Earlier manuscripts and
PNG figures are in the [historical archive](archive/README.md).

## Build from the GitHub repository

Start with the [repository instructions](../README.md) to generate DS1 and
the scientific CSVs locally. If you already have the audited CSVs, reuse them.
The checkout contains the manuscript and build scripts. Run
`python docs/build_figures.py` from the repository root to draw all twelve
figures from the audited inputs and conceptual definitions, then run
`python docs/build_paper.py` to produce `docs/whitepaper.pdf`.
The [E02 summaries](AST_019_E02.md) needed to check table 11 are in the repository.

This document build has four maintained files:

```text
docs/
  build_figures.py
  whitepaper.tex
  build_paper.py
  README.md
```

`whitepaper.tex` contains the complete manuscript, eleven inline tables, and the
bibliography. Its only external document assets are the twelve generated
illustrations. There are no external table fragments, helper modules, wrappers,
manifest files, or intermediate manuscript PDFs to manage.

## Requirements

Use the project Python environment described in the root README. The figure
builder requires Matplotlib (and its NumPy dependency). It uses mathematical
text rendering without invoking LaTeX. To install this plotting dependency in
an existing environment:

```bash
python -m pip install matplotlib==3.11.1
```

The compilation script uses the Python standard library and `pdflatex`, from
TeX Live or MiKTeX. It does not require `latexmk`, Perl, or BibTeX. Install the
LaTeX packages declared at the top of `whitepaper.tex`, including `lmodern`,
`mathtools`, `booktabs`, `enumitem`, `microtype`, `adjustbox`, and `placeins`.

## Verify the v2.0.0 tables

See [the RC4 editorial report](RC4_EDITORIAL_AUDIT.md), [claims](RC4_CLAIM_MATRIX.md),
[supplement](SUPPLEMENT.md) and [historical Holt matrix](RC3_EDITORIAL_AUDIT.md).
To check the ten historical tables against the eleven original CSVs, use the
existing table generator from the repository root before building the figures.

```bash
python docs/build_tables.py --strict --verify-manuscript
python -m pytest -q tests/test_release_paper_build.py -k w19
```

The second check reads the committed E02 summaries to verify table 11 and
the abstract. It never opens the prime stream. The first check uses
`release_assets.py` and writes comparison
fragments under `outputs/`. It leaves the manuscript unchanged. Pass the same
`--outputs-root` to both table and figure generators when using external data.
A mismatch in a header, row, CSV path or file hash requires review.

## Redraw the figures and build the whitepaper

After completing the research-data instructions in the root README, run these
**two commands in order**, from the repository root:

```bash
python docs/build_figures.py
python docs/build_paper.py
```

These commands work unchanged in PowerShell, Command Prompt, and Bash. When
already inside `docs/`, use `python build_figures.py` and
`python build_paper.py` instead. Both scripts resolve their default paths from
their own location, not from the current working directory.

The outputs are:

```text
docs/
  figures/             # Twelve generated vector PDF illustrations
  whitepaper.pdf       # The compiled manuscript
```

The PDF files in `figures/` are the illustrations used by LaTeX, not intermediate
versions of the whitepaper. The compiler performs the necessary internal TeX
passes automatically and removes its temporary files. Only a successful build
replaces `whitepaper.pdf`.

## Required research CSVs

The figure builder reads these six files, relative to the repository's
`outputs/` directory:

| Input | Relative path below `outputs/` |
|---|---|
| A02 | `v2_release_chl2_main/chl2_metrics_by_block.csv` |
| A04 | `v2_release_chl2_y_sweep/chl2_y_sweep_gains.csv` |
| A05 | `v2_release_chl4d2_gap_population_bias/chl4d2_scale_wave_summary.csv` |
| A08 | `v2_release_chl4d5_orientation_lift_os_replacement/chl2_os_old_direct_vs_oriented.csv` |
| A10 models | `v2_release_chl2_factor_compatibility/chl2_factor_model_summary.csv` |
| A10 effects | `v2_release_chl2_factor_compatibility/chl2_factorial_effects_summary.csv` |

A06a and A07 are upstream dependencies of A08. Reproduction of the full
research evidence also produces CSVs for the ten historical manuscript tables and the
other numerical diagnostics; the six files above are just the direct inputs to
the quantitative figures, not the full scientific dataset.

For research outputs stored elsewhere, supply their common parent directory:

```powershell
python docs/build_figures.py --outputs-root "../audit-results/outputs"
python docs/build_paper.py
```

A relative `--outputs-root` path is resolved from the repository root. It must
contain the same `v2_release_*` subdirectories. This option changes input
locations only; generated illustrations still go to `docs/figures/`.

## What each figure represents

The figure script contains the filenames, LaTeX labels, axes, legends, and
conceptual-diagram text. Captions, numbering, and cross-references live only in
`whitepaper.tex`. Their order and labels are checked before drawing.

| Figure | Filename below `figures/` | LaTeX label | Input or definition |
|---|---|---|---|
| 1 | `fig_construction_chain.pdf` | `fig:construction_chain` | Kernel construction diagram |
| 2 | `fig_tuple_anatomy.pdf` | `fig:tuple_anatomy` | Endpoint/interior geometry |
| 3 | `fig_kernel_anatomy.pdf` | `fig:kernel_anatomy` | Multiplicative kernel definition |
| 4 | `fig_chl2_chl1_gain.pdf` | `fig:chl2-gain` | A02: paired block gains |
| 5 | `fig_y_sweep_heatmap.pdf` | `fig:y-sweep` | A04: CHL2 minus CHL1 |
| 6 | `fig_scale_wave_d3.pdf` | `fig:scale-wave-d3` | A05: gap-population statistics |
| 7 | `fig_scale_wave_residual.pdf` | `fig:scale-wave-residual` | A05: stored residual column |
| 8 | `fig_orientation_lift_diagonal.pdf` | `fig:orientation-diag` | A08: pooled `block=ALL` rows |
| 9 | `fig_orientation_lift_kl.pdf` | `fig:orientation-kl` | A08: pooled `block=ALL` rows |
| 10 | `fig_hrp_model_ranking.pdf` | `fig:hrp-ranking` | A10 models: `filter=ALL` |
| 11 | `fig_hrp_factorial_effects.pdf` | `fig:hrp-effects` | A10 effects: `filter=ALL` |
| 12 | `fig_repro_pipeline.pdf` | `fig:repro-pipeline` | Research-to-manuscript dependency |

Numerical values are read at their stored CSV precision, with no prior display
rounding. Figure 4 first computes `(loglik_sum_CHL2 - loglik_sum_CHL1)/n_events`
within each matched block and stratum. Its bars are unweighted block means and
its whiskers are sample standard deviations, not confidence intervals.
Figures 8–9 use the pooled matrices, not averages of per-block KL divergences.
Figure 10 computes loss from the best vertex using full-precision CSV scores.

Likelihood strata depend on `max(g1,g2)`. The A05 filters depend on `g2` alone;
they are shown as `B^(g2)` filters, not likelihood strata. The A05 statistic is
`D3_gap`; it is distinct from the transition-matrix statistic `D3_trans`.
The gap-length scale wave and the fixed-height Y sweep are not experiments on
bias evolution at increasing prime heights.

## Validation and failures

The figure builder checks required columns, finite numbers, duplicate keys,
ten-block paired coverage, the four specified truncation horizons, all five
pooled moduli, the identity of both A08 controls, and the complete eight-vertex
H/R/P design. No expected sign or winning model is imposed. Missing or
incompatible research data stop the build before figures are rendered.
There is no fallback to rounded tables, old images, or reconstructed values.

The first ten inline tables retain the reported RC2 numerical results. The figure
builder neither reads their numerical cells nor rewrites them. If new research
outputs differ from the published experiment, review the tables and scientific
claims before treating the resulting PDF as the same release. Source/hash
comments in the LaTeX record the table snapshot; they are not an extra build
stage or a guarantee that an arbitrary new CSV has matching values.

The compilation script checks figure presence, unified-source structure,
references, citations, duplicate labels, missing glyphs, and overfull boxes.
It checks the figure title and subject written by Matplotlib to reject swapped
images and old RC2 plots drawn from rounded tables. These metadata cannot
detect every stale plot. After changing CSVs or figure code, run **both**
commands again. Add `--keep-log` to the compiler to retain the final pass.
It uses a clean directory, so auxiliary files from a manual build stay untouched.
After textual changes only, recompilation is sufficient. Inspect the resulting
PDF visually as well as checking the console output.

On compilation failure, the previous PDF is preserved and `docs/whitepaper.log`
is retained for diagnosis. If `pdflatex` is not on `PATH`, specify it directly:

```powershell
python docs/build_paper.py --pdflatex "../tex/bin/pdflatex.exe"
```

Close a PDF viewer that locks `whitepaper.pdf` before rebuilding on Windows.
Install any missing LaTeX packages reported by the log, then rerun the compiler.

Timestamps are suppressed where supported. Identical bytes across different
Matplotlib, font, or TeX installations are not promised. Building the document
is distinct from independently validating the research results.

## Previous build interfaces

The current document build does not call `build_tables.py`, `release_assets.py`,
`figure_scripts/`, or the previous editorial package. Options such as
`--build-assets` and `--strict-assets` are no longer part of this interface.
Use the two editorial test files in the reproduction guide to check this interface.
