# CHL-prime-gaps

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20368548.svg)](https://doi.org/10.5281/zenodo.20368548)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**CHL-prime-gaps** contains finite-window conditional Hardy–Littlewood models
of consecutive prime gaps. CHL2 combines a conditional singular-series ratio
with first-order no-interior-prime survival; admissibility, a terminal mean
anchor, and row normalization complete the finite kernel.

```math
R_Y(g_2\mid g_1)=\frac{\mathfrak{S}_Y(\{0,g_1,g_1+g_2\})}{\mathfrak{S}_Y(\{0,g_1\})},\qquad W_{\mathrm{CHL2}}(g_2\mid g_1;x)=R_Y(g_2\mid g_1)\exp[-\Omega_Y^{\mathrm{path}}(g_1,g_2;x)].
```

The orientation lift is a separate diagnostic: it assigns each gap-residue
population to valid directed reduced-residue edges and then normalizes rows.
The research claims concern the audited finite window, not an asymptotic theorem.

The current manuscript source is [`docs/whitepaper.tex`](docs/whitepaper.tex),
labelled **v2.0.0**. The existing concept DOI identifies the project record.
Its presence here does not assert that this version has been archived or
endorsed. [Earlier manuscript versions and figures](docs/archive/README.md)
are preserved separately for comparison.

The [supplement](docs/SUPPLEMENT.md) separates historical same-block
calibration from the [W19 evaluation](docs/AST_019_E02.md). On the prespecified
support covering 45.0091% of complete within-block transitions, CHL2 achieved lower log loss
than CHL1 and higher log loss than the untuned hybrid. W19 is consumed.
See the [claim matrix](docs/RC4_CLAIM_MATRIX.md) and [editorial report](docs/RC4_EDITORIAL_AUDIT.md).

## Reproduction order

**Scientific reproduction starts in this GitHub repository.** For a fresh
checkout, run

```bash
git clone https://github.com/mathematical-concepts/CHL-prime-gaps.git
cd CHL-prime-gaps
```

For a published version, check out the tag listed on its GitHub release.
From the repository root, install the environment below, [generate DS1
locally](data_generation/README.md) and run the numerical producers in order.
The [full procedure](docs/REPRODUCE_V2_0_0.md) lists the expected checks.
Keep `data/`, `.prime_cache/` and `outputs/` local.

If you already have the audited CSVs, go straight to the
[whitepaper guide](docs/README.md) to generate the figures and compile the
manuscript. Table 11 uses the [E02 summaries](docs/AST_019_E02.md) committed
here. W19 has been consumed. Its prime stream is outside the build.

```text
DS1 prime stream and chronological pair counts
    -> numerical audits and scientific CSV results
    -> quantitative figures
    -> whitepaper
```

Research outputs are required inputs to figure generation. Building a PDF from
previous images or from rounded manuscript tables is not a substitute for
reproducing the research. The inline manuscript tables retain the reported
results; a changed experiment requires an explicit review of those tables.

The numerical producers and their canonical paths below retain the public
v2.0.0 audit interface. The document build is simplified; the underlying
scientific evaluations are not replaced by new estimators or synthetic data.

## Installation

Use Python 3.11 or later and a virtual environment:

```bash
python -m venv .venv
```

Activate with `.venv\Scripts\Activate.ps1` in PowerShell, or
`source .venv/bin/activate` in Bash. Then run:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
```

A pinned project environment can instead be restored with `uv sync --frozen --python 3.13`
using the committed lockfile. Activate this environment before using the commands
below. The reference build used CPython 3.13.13. LaTeX is needed only for the final document build;
its requirements are in `docs/README.md`.

All research commands below are run from the **repository root**. They are
written as single lines so they work without changing continuation syntax
between PowerShell and Bash. Allow sufficient disk space and memory for the
prime stream, block files, and audit outputs. Runtime depends on hardware.

## Repository layout and generated files

```text
chl_kernel/         Mathematical kernels
configs/            Research configuration examples
data_generation/    Prime stream and pair-count generation
paper_audits/       Scientific evaluation producers
research_tools/     Additional candidate-prioritization tools
docs/               Unified manuscript and its two build scripts
tests/              Kernel, audit and manuscript regression tests
```

`data/` and `outputs/` are local generated research directories, not committed
scientific inputs. The current document build additionally generates
`docs/figures/` and `docs/whitepaper.pdf`; these are build outputs. Keep them out
of source commits according to the repository's artifact policy. Configuration
and telemetry files should be retained with each research run.

## DS1: prime stream and chronological counts

DS1 is the interval `[100000000000, 102000000000]`, with recorded gap support
up to `2400` and ten chronological blocks, B01–B10. Generate it with:

```bash
python data_generation/generate_prime_gap_blocks.py --start 100000000000 --end 102000000000 --context-margin 1000000 --segment-size 50000000 --gmax 2400 --num-blocks 10 --workers 16 --output-dir data/ds1_1e11_w2e9_g2400
```

Expected research-data layout:

```text
data/ds1_1e11_w2e9_g2400/
  config.generated.json
  segment_manifest.csv
  data_generation_telemetry.json
  real_primes.csv.gz
  blocks/
    parent_wide_B01.csv.gz
    ...
    parent_wide_B10.csv.gz
```

Check the 41 segments, 78,934,825 window primes and the same number of
middle-prime-owned pairs as described in the [data guide](data_generation/README.md).
The pair-count files support likelihood evaluation. The unaggregated prime
stream is additionally needed for absolute prime-residue transitions; it cannot
be reconstructed from the pair counts alone.

A small installation check is available with
`python data_generation/generate_prime_gap_blocks.py --quick-test --output-dir data/quick_test`.
It is not DS1 and does not reproduce the release numbers.

## A02: conditional likelihood and reusable path cache

```bash
python paper_audits/chl2_consecutive_exclusion_audit.py --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --path-exclusion --workers 0 --parallel-mode auto --path-chunk-size 0 --path-target-tasks-per-worker 6 --output-dir outputs/v2_release_chl2_main
```

This produces `chl2_conditional_summary.csv`, `chl2_metrics_by_block.csv`,
`chl2_pairwise_gains.csv`, `chl2_memory_irreducibility.csv`, and exclusion
diagnostics. It also produces the cache used below:

```text
outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz
```

A03 chronological-block stability is derived from `chl2_metrics_by_block.csv`;
no separate kernel execution is required for it.

## A04: finite truncation-horizon sweep

```bash
python paper_audits/chl2_y_sweep.py --script paper_audits/chl2_consecutive_exclusion_audit.py --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --y-values 31,47,61,73 --path-exclusion --workers 0 --parallel-mode auto --path-chunk-size 0 --output-dir outputs/v2_release_chl2_y_sweep
```

The principal comparison input is `chl2_y_sweep_gains.csv`. The audit also
writes run, summary, stability, memory, and telemetry outputs. This varies the
finite truncation horizon at a fixed prime height; it is not sieve-stage or
prime-height evolution.

## A05: gap-residue populations and gap-length filters

Requires the A02 path cache.

```bash
python paper_audits/chl4d2_gap_population_bias_audit.py --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --Y 47 --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz --output-dir outputs/v2_release_chl4d2_gap_population_bias
```

Outputs include `chl4d2_gap_population_by_filter.csv`,
`chl4d2_gap_population_by_residue.csv`,
`chl4d2_gap_population_block_stability.csv`,
`chl4d2_scale_wave_summary.csv`, and `chl4d2_offdiag_symmetry.csv`.
These filters act on the candidate gap `g2` alone, not on `max(g1,g2)`.

## A06a: absolute-prime previous-gap-conditioned control

Requires DS1 and the A02 path cache.

```bash
python paper_audits/chl2_consecutive_exclusion_audit.py --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --path-exclusion --workers 0 --parallel-mode auto --path-chunk-size 0 --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz --reuse-path-cache --prime-csv AUTO --os-prime-mods 3,5,7,11,13 --os-model CHL2_path_excl_cond_eta --os-residue-mode reduced --os-max-transitions 0 --os-prime-chunksize 1000000 --output-dir outputs/v2_release_chl2_os
```

The key outputs are `chl2_os_prime_residue_transition_by_mod.csv` and
`chl2_os_prime_residue_summary.csv`. Retain the associated configuration and
runtime telemetry.

## A07: block-aligned modular residuals

Requires the A06a transition CSV and the DS1 stream and pair-count configuration.

```bash
python paper_audits/chl4_modular_transfer_residual_audit.py --mode from-prime-csv --os-csv outputs/v2_release_chl2_os/chl2_os_prime_residue_transition_by_mod.csv --model CHL2_path_excl_cond_eta --mods 3,5,7,11,13 --prime-csv data/ds1_1e11_w2e9_g2400/real_primes.csv.gz --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --block-boundary-mode parent-wide --block-count-col H --drop-partial-blocks --skip-first-transition --chunksize 1000000 --workers 0 --max-pending-factor 2 --hash-inputs --output-dir outputs/v2_release_chl4_residual_blocks_aligned
```

Outputs include the empirical and control matrices,
`chl4_transfer_residual_logratio.csv`, `chl4_q3_diagonal_scalar.csv`,
`chl4_character_spectrum.csv`, and `chl4_block_stability.csv`.
The parent-wide alignment check expects one omitted endpoint in B01 and one in
B10, without displacement of the internal block boundaries.

All requested moduli and reduced-residue cells must be present. Missing moduli,
nonfinite probabilities, and zero-mass model rows are errors, not invitations
to insert uniform rows.

## A08: orientation-lifted modular replacement

Requires both A07 matrices, DS1, and the A02 cache. This canonical route
recomputes the gap-residue populations from the blocks rather than importing
already-oriented model matrices.

```bash
python paper_audits/chl4d5_orientation_lift_os_replacement.py --mode from-blocks --empirical-matrix-csv outputs/v2_release_chl4_residual_blocks_aligned/chl4_transfer_empirical_matrices.csv --old-model-matrix-csv outputs/v2_release_chl4_residual_blocks_aligned/chl4_transfer_chl2_matrices.csv --old-model-label absolute_prime_os_previous_gap_conditioned --oriented-model-label orientation_lift_chl2_gap_population --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --mods 3,5,7,11,13 --Y 47 --log-x 25.328436022934504 --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz --hash-inputs --output-dir outputs/v2_release_chl4d5_orientation_lift_os_replacement
```

The comparison CSV is `chl2_os_old_direct_vs_oriented.csv`; its `block=ALL`
rows provide the pooled modular comparisons for the paper. Other outputs
include oriented populations, matrices, transition tables, summaries,
configuration, and telemetry. Pooled KL is not the mean of block KL values.

The valid control is `absolute_prime_os_previous_gap_conditioned`. It is
neither the historical `naive_table4_legacy` artifact nor the separate Lab v2
control `naive_row_conditioned`. The legacy q=11,13 values arose from missing
upstream moduli and zero model rows. The resulting uniform diagonal was
`1/(q-1)` (missing-modulus/zero-row fallback). That
object is withdrawn as a scientific baseline; the manuscript retains its
provenance discussion. The independent D4 parity route is optional, not a
required step in this reconstruction.

## A10: common-support H/R/P compatibility

Requires DS1 and the A02 path cache.

```bash
python paper_audits/chl2_factor_compatibility_audit.py --config data/ds1_1e11_w2e9_g2400/config.generated.json --root . --blocks 1-10 --filters ALL,LOW_ONLY_LE58,MID_59_120,MID_121_240,MID_121_400,NO_58,NO_120,NO_240 --Y 47 --log-x 25.328436022934504 --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz --workers 0 --anchor-tolerance 1e-10 --hash-inputs --output-dir outputs/v2_release_chl2_factor_compatibility
```

The eight conditional vertices are `ROW_MASK_ETA`, `H2_COND_ETA`, `CHL1`,
`PATH_ONLY_ETA`, `CG_MARKOV_ETA`, `CG_PATH_ETA`, `CHL2`, and
`CG_MARKOV_PATH_ETA`. They share the same support and target mean within each
block/filter cell, with a separately solved terminal multiplier for each model.

Retain the following outputs:

```text
chl2_factor_model_metrics_by_block.csv
chl2_factor_model_summary.csv
chl2_factorial_effects_by_block.csv
chl2_factorial_effects_summary.csv
chl2_factor_context_effects_by_block.csv
chl2_factor_context_effects_summary.csv
chl2_factor_support_audit.csv
chl2_factor_missing_cells.csv
chl2_factor_compatibility_config.json
chl2_factor_compatibility_telemetry.json
```

The audit must contain a complete factorial cube, common-support/target checks,
finite anchored scores, and complete contextual and factorial contrasts. A
negative interaction is not by itself proof that every contextual addition is
negative; consult the contextual contrasts separately.

## Strata and CSV names

Likelihood strata use `G_max = max(g1,g2)`:

| Paper notation | CSV label | Definition |
|---|---|---|
| $S_{\mathrm{all}}$ | `ALL` | All evaluated pairs |
| $S_{\mathrm{dense}}$ | `LOW_ONLY_LE58` | `G_max <= 58` |
| $S_{\mathrm{trans}}$ | `MID_59_120` | `59 <= G_max <= 120` |
| $S_{121:240}$ | `MID_121_240` | `121 <= G_max <= 240` |
| $S_{121:400}$ | `MID_121_400` | `121 <= G_max <= 400` |
| $S_{>58}$ | `NO_58` | `G_max > 58` |
| $S_{>120}$ | `NO_120` | `G_max > 120` |
| $S_{>240}$ | `NO_240` | `G_max > 240`; sparse stress diagnostic |

A05 reuses these CSV labels but filters only `g2`. Its figures use the notation
$B^{(g_2)}$. Do not equate these filters with the likelihood strata. The sparse
`NO_240` stress diagnostic remains excluded from headline conclusions.

## Research results supporting historical tables 1–10

All paths here are relative to `outputs/`:

| Table(s) | Scientific source |
|---|---|
| 1 | `v2_release_chl2_main/chl2_conditional_summary.csv` |
| 2 | `v2_release_chl2_main/chl2_metrics_by_block.csv` |
| 3 | `v2_release_chl2_main/chl2_memory_irreducibility.csv` |
| 4 | `v2_release_chl2_y_sweep/chl2_y_sweep_gains.csv` |
| 5 | `v2_release_chl4d2_gap_population_bias/chl4d2_scale_wave_summary.csv` |
| 6 | `v2_release_chl4d5_orientation_lift_os_replacement/chl2_os_old_direct_vs_oriented.csv` |
| 7 | `v2_release_chl4_residual_blocks_aligned/chl4_q3_diagonal_scalar.csv` and `chl4_block_stability.csv` |
| 8 | `v2_release_chl2_factor_compatibility/chl2_factor_model_summary.csv` |
| 9 | `v2_release_chl2_factor_compatibility/chl2_factorial_effects_summary.csv` |
| 10 | `v2_release_chl2_factor_compatibility/chl2_factor_context_effects_summary.csv` |

Table 11 uses the [frozen E02 records](docs/ast019_e02/uncertainty.json).
The current manuscript contains these tables inline. There is no separate table
fragment generation step in the document build. Compare reproduced scientific
outputs with the reported experiment before updating any table or claim; do
not infer unreported CSV digits from the printed values.

## Redraw figures and compile from research results

Proceed to [`docs/README.md`](docs/README.md). It documents the two commands:

```bash
python docs/build_figures.py
python docs/build_paper.py
```

The first requires the research CSVs above and draws all twelve illustrations.
The second compiles `docs/whitepaper.tex` into `docs/whitepaper.pdf`. Neither
command regenerates DS1 or runs the scientific audits. This is the whole
manuscript-build interface; do not run the old table/asset/manifest pipeline.

## Scope and provenance

The [historical Holt follow-up](supplemental_audits/holt_followup/README.md)
is preserved separately from the document reproduction steps. Read the
[revised interpretation](supplemental_audits/holt_survival_interval_revised_interpretation.md)
alongside the original diagnostics. Gap length confounds the raw residue
comparison. See the [editorial review](docs/RC3_EDITORIAL_AUDIT.md) for
the manuscript changes and verification record.

Retain each audit's configuration and telemetry. A07, A08, and A10 can record
input hashes and source/Git provenance. These records accompany research
outputs; they do not introduce additional document-build commands.

The manuscript distinguishes gap-population evolution from a fixed geometric
lift. It incorporates Holt's discussion of different transient gap-population
trajectories and asymptotic inter-class bias attenuation, with the limits of
that comparison stated explicitly. DS1 is not a multi-height or asymptotic
validation. In particular, unbiased gap-residue populations are proportional
to valid-edge multiplicities, not generally uniform across gap residues.

The release does not claim a proof of RH, Goldbach, the twin-prime conjecture,
or asymptotic residue-pair equidistribution. Feedback on the manuscript is not
an arXiv endorsement or acceptance.

The additional `research_tools/chl2_hitk_oracle.py` utility remains a
candidate-prioritization tool, not a primality test and not a required part of
whitepaper reproduction.

## License and citation

The project uses the MIT license. Consult `CITATION.cff` for citation metadata,
`CHANGELOG.md` for released version history, and the version-specific archive
for a particular published artifact. The conceptual DOI remains in the
whitepaper. Record any assigned version DOI externally alongside the release tag.
