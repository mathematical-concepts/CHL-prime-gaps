# Reproducing CHL2 v2.0.0

Start with the [GitHub checkout instructions](../README.md#reproduction-order).
The repository contains the full procedure. Steps 3–10 generate DS1 and the
historical audit outputs locally. If the audited CSVs are already available,
go directly from environment setup to step 11. Steps 11–13 verify the tables,
generate the figures and compile and check the paper. Table 11 uses the
committed E02 summaries described below.

Keep datasets, segment caches, generated research CSVs and PDFs outside
source commits. The chronological DS1 stream and aggregate block counts
have different uses. See the [generation and acceptance checks](../data_generation/README.md).

## 1. Checkout and environment

Run from the repository root. Use Python 3.13 for
the recorded environment. The reference run used CPython 3.13.13, NumPy
2.4.6, pandas 3.0.3, SciPy 1.17.1, Matplotlib 3.11.1, tabulate 0.10.0,
pytest 9.0.3 and MiKTeX 26.5 with pdfTeX 1.40.29. The full source tree is
required for research reproduction. Installing the kernel alone omits the
standalone audit sources and documents. Prefer the locked environment below
for matching versions. The following pip route permits compatible alternatives.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pip install -e .
```

Windows PowerShell activation:

```powershell
.venv\Scripts\Activate.ps1
```

The paper figures are byte-reproducible under the frozen release environment. For Python 3.11 and later, `uv.lock` resolves Matplotlib `3.11.1`, the version used for the historical and final document builds.

```bash
uv sync --frozen --python 3.13
uv pip check
```

Activate the resulting environment for the remaining commands. Install
`pdflatex` and the [required packages](README.md) for the final PDF.
The manuscript has an inline bibliography. Multiline commands below use
Bash continuation. See the [single-line commands](../README.md) for PowerShell.

## 2. Check the installation

```bash
python -m compileall -q chl_kernel data_generation paper_audits supplemental_audits tests
python -m pytest -q tests/test_kernel_smoke.py
```

The smoke check needs no DS1. Leave AST019 opt-in environment variables unset.

## 3. Generate DS1

```bash
python data_generation/generate_prime_gap_blocks.py \
  --start 100000000000 \
  --end 102000000000 \
  --context-margin 1000000 \
  --segment-size 50000000 \
  --gmax 2400 \
  --num-blocks 10 \
  --workers 16 \
  --output-dir data/ds1_1e11_w2e9_g2400
```

Expected structure:

```text
data/ds1_1e11_w2e9_g2400/
  config.generated.json
  segment_manifest.csv
  data_generation_telemetry.json
  real_primes.csv.gz
  blocks/parent_wide_B01.csv.gz
  ...
  blocks/parent_wide_B10.csv.gz
```

Use an empty output directory and a cache matching both the interval and the
segment size. Expect 41 sieve segments including context and ten chronological
blocks with a combined pair count of 78,934,825. Keep the generated configuration
beside its blocks. A portable example in `configs/` documents the layout.
Do not treat a sample configuration as proof of data generation.

## 4. A02 — main conditional likelihood audit

```bash
python paper_audits/chl2_consecutive_exclusion_audit.py \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --path-exclusion \
  --workers 0 \
  --parallel-mode auto \
  --path-chunk-size 0 \
  --path-target-tasks-per-worker 6 \
  --output-dir outputs/v2_release_chl2_main
```

This produces the likelihood tables, per-block metrics, comparisons with the tested order-zero controls, and the reusable cache:

```text
outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz
```

Principal gate:

```text
CHL2 - CHL1 in S_all > 0
positive blocks in S_all = 10/10
```

## 5. A04 — truncation-horizon sweep

```bash
python paper_audits/chl2_y_sweep.py \
  --script paper_audits/chl2_consecutive_exclusion_audit.py \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --y-values 31,47,61,73 \
  --path-exclusion \
  --workers 0 \
  --parallel-mode auto \
  --path-chunk-size 0 \
  --output-dir outputs/v2_release_chl2_y_sweep
```

Principal gate:

```text
CHL2 - CHL1 positive for 4/4 Y values in every principal stratum
S_>240 retained only as a stress diagnostic
```

## 6. A06a — five-modulus previous-gap-conditioned control

```bash
python paper_audits/chl2_consecutive_exclusion_audit.py \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --path-exclusion \
  --workers 0 \
  --parallel-mode auto \
  --path-chunk-size 0 \
  --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz \
  --reuse-path-cache \
  --prime-csv AUTO \
  --os-prime-mods 3,5,7,11,13 \
  --os-model CHL2_path_excl_cond_eta \
  --os-residue-mode reduced \
  --os-max-transitions 0 \
  --os-prime-chunksize 1000000 \
  --output-dir outputs/v2_release_chl2_os
```

All five moduli are mandatory. The v2.0.0 downstream audit rejects missing moduli, incomplete reduced-residue support, and zero-sum rows. The historical `naive_table4_legacy` fallback is not part of this chain.

## 7. A05 — gap-population scale wave

```bash
python paper_audits/chl4d2_gap_population_bias_audit.py \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --Y 47 \
  --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz \
  --output-dir outputs/v2_release_chl4d2_gap_population_bias
```

The A05 filters act on `g2` alone. They are not the likelihood strata based on `max(g1,g2)`.

## 8. A07 — block-aligned direct modular residual

```bash
python paper_audits/chl4_modular_transfer_residual_audit.py \
  --mode from-prime-csv \
  --os-csv outputs/v2_release_chl2_os/chl2_os_prime_residue_transition_by_mod.csv \
  --model CHL2_path_excl_cond_eta \
  --mods 3,5,7,11,13 \
  --prime-csv data/ds1_1e11_w2e9_g2400/real_primes.csv.gz \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --block-boundary-mode parent-wide \
  --block-count-col H \
  --drop-partial-blocks \
  --skip-first-transition \
  --chunksize 1000000 \
  --workers 0 \
  --max-pending-factor 2 \
  --hash-inputs \
  --output-dir outputs/v2_release_chl4_residual_blocks_aligned
```

Release gates:

```text
model_support_gate_pass = true
missing_requested_mods = []
zero_sum_model_rows = []
block_alignment_matches_endpoint_adjusted_plan = true
counted_transitions = 78,934,823
block_plan_count_deltas = -1,0,0,0,0,0,0,0,0,-1
```

## 9. A08 — orientation-lifted replacement

```bash
python paper_audits/chl4d5_orientation_lift_os_replacement.py \
  --mode from-blocks \
  --empirical-matrix-csv outputs/v2_release_chl4_residual_blocks_aligned/chl4_transfer_empirical_matrices.csv \
  --old-model-matrix-csv outputs/v2_release_chl4_residual_blocks_aligned/chl4_transfer_chl2_matrices.csv \
  --old-model-label absolute_prime_os_previous_gap_conditioned \
  --oriented-model-label orientation_lift_chl2_gap_population \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --mods 3,5,7,11,13 \
  --Y 47 \
  --log-x 25.328436022934504 \
  --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz \
  --hash-inputs \
  --output-dir outputs/v2_release_chl4d5_orientation_lift_os_replacement
```

Release gates:

```text
old_model_support_gate_pass = true
replacement_gate_pass = true
KL improvements = 55/55
L1 improvements = 55/55
q=3 old wrong sign = 11/11
q=3 oriented wrong sign = 0/11
legacy Table 4 provenance = closed
```

## 10. A10 — common-support H/R/P factorial audit

```bash
python paper_audits/chl2_factor_compatibility_audit.py \
  --config data/ds1_1e11_w2e9_g2400/config.generated.json \
  --root . \
  --blocks 1-10 \
  --filters ALL,LOW_ONLY_LE58,MID_59_120,MID_121_240,MID_121_400,NO_58,NO_120,NO_240 \
  --Y 47 \
  --log-x 25.328436022934504 \
  --path-cache-file outputs/v2_release_chl2_main/chl2_path_exclusion_cache_Y47_logx25328436.csv.gz \
  --workers 0 \
  --anchor-tolerance 1e-10 \
  --hash-inputs \
  --output-dir outputs/v2_release_chl2_factor_compatibility
```

Release gates:

```text
complete_factorial_cube_gate_pass = true
common_support_gate_pass = true
terminal_anchor_gate_pass = true
factorial_effects_complete_gate_pass = true
context_effects_complete_gate_pass = true
finite_metrics_gate_pass = true
a10_release_gate_pass = true
```

## AST-019 and E02 evidence

The [supplement](SUPPLEMENT.md) maps the separate fixed and hybrid audits to
their proofs and compact certificates. The historical tests in
`tests/test_ast019_*.py` and functions in `supplemental_audits/ast019/` identify
the producers. For the prospective result use [E02 §5](AST_019_E02.md).
The independent verification there reads only `ast019_e02/blocks.csv` and
`ast019_e02/uncertainty.json` under `docs/`. It replays the original three
PCG64 streams from archived block sums. Use counts as denominators.
The data phases depended on private inputs and exact historical Git states.
They are excluded from document reproduction. W19 cannot be used as fresh
independent evidence for changes informed by its scores.

## 11. Check the frozen tables and generate figures

Reuse existing audited CSVs when available. Run these commands from the repository root.
Both generators accept `--outputs-root PATH` for an external audit directory.

```bash
python docs/build_tables.py --strict --verify-manuscript
python docs/build_figures.py
```

The first command independently reconstructs historical tables 1–10 under
`outputs/v2_release_paper_assets/tables/` and checks their headers, rows, CSV paths
and SHA-256 values against the manuscript. A byte difference in a CSV, including
line endings, requires review. The fragments are verification artifacts.
The second command draws twelve PDF figures in `docs/figures/` from six of
those CSVs and four conceptual definitions.

For table 11 run `python -m pytest -q tests/test_release_paper_build.py -k w19`.
This compares the paired contrasts, interval endpoints, coverage and means
with the committed [E02 summaries](AST_019_E02.md). The [supplement](SUPPLEMENT.md)
identifies the mathematical certificates. Keep the E02 data phases disabled.
W19 has already been used.

## 12. Compile the paper

```bash
python docs/build_paper.py --keep-log
```

Inspect `docs/whitepaper.pdf` and the final pass in `docs/whitepaper.log`.
For a repeatability check, repeat steps 11 and 12 and compare SHA-256 values of
the PDF and all twelve figures under the same Python, fonts and TeX installation.
See [the build guide](README.md) for requirements and troubleshooting. RC1 digests,
SVGs, wrappers and paper manifests belong to the historical procedure at commit
`7ebb1c7`.

## 13. Final editorial checks

```bash
python -m pytest -q tests/test_release_documentation_builders.py tests/test_release_paper_build.py
```

Check the working tree after the build.

```bash
git status --short
git diff --check
```

Review the rendered figures, equations, tables, links and page breaks.
Editorial verification alone does not authorize publication.

## Historical Table 4 note

The v1.8 `q=11` and `q=13` values `0.100000` and `0.083333...` arose from missing upstream moduli, zero model rows, and a downstream uniform-row fallback. v2.0.0 uses `absolute_prime_os_previous_gap_conditioned` for all five moduli and treats the legacy object only as historical provenance. See `docs/NAIVE_TABLE4_LEGACY_PROVENANCE.md`.
