# DS1 generation and verification · CHL2 v2.0.0

The [GitHub repository](../README.md) supplies the producer and configuration
examples. Run the commands below from the repository root in the
[project environment](../docs/REPRODUCE_V2_0_0.md). Generate `data/` locally.
Keep this directory, the sieve cache and all experimental outputs out of Git.

This directory contains the theory-free segmented-sieve generator used to create
empirical consecutive-prime-gap blocks.

The generator exports:

- `real_primes.csv.gz` — chronological primes inside the requested window.
- `blocks/parent_wide_BXX.csv.gz` — observed counts `H` for consecutive gap pairs `(g1,g2)`.
- `config.generated.json` — an audit configuration compatible with `paper_audits/`.

An optional small generator check uses its own directory, support and block count.
It cannot reproduce the DS1 numbers.

```bash
python data_generation/generate_prime_gap_blocks.py --quick-test --output-dir data/quick_test
```

## Historical DS1 window

Use an empty output directory and a fresh cache on a first run. The generator
can reuse existing segment files by index. The default cache key uses the
sieve limits, so a change of segment size requires a separate `--cache-dir`.
The historical producer materializes the contextual prime stream and pair
list in memory. Allow substantial memory and disk space before starting.
The [root guide](../README.md) provides the same commands on single lines for PowerShell.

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

## Acceptance checks before A02

1. Inspect `segment_manifest.csv` in the output directory. Its 41 segments
   cover the inclusive range [99999000000, 102001000000] in order, without
   overlap or holes. The context provides both neighbors at window edges.
2. Check `config.generated.json` and `data_generation_telemetry.json`.
   The inclusive middle-prime window is [100000000000, 102000000000].
   The window prime count and `n_pairs_middle_prime_window` are both
   78,934,825. The chronological prime file has one column named `p`.
   It contains only window primes, in strictly increasing order.
3. Check ten files `blocks/parent_wide_B01.csv.gz` through
   `blocks/parent_wide_B10.csv.gz`. The middle prime owns each pair.
   Partition cuts are floor(i × 78,934,825 / 10). Raw counts alternate
   7,893,482 and 7,893,483, starting with the smaller value. The generator
   keeps pairs with both gaps at most 2400. Sum the `H` column over rows,
   not the number of distinct pairs. For DS1 the pooled mass is 78,934,825.
4. Use this generated configuration and its matching blocks for
   [A02 through A10](../docs/REPRODUCE_V2_0_0.md). Keep the prime stream
   for the residue-transition audits. Stop on a count or boundary mismatch.

The generator writes the two manifests of configuration and segment ownership
described above and the telemetry. The historical SHA-256 inventory used for
E02 was a separate provenance record. A regenerated gzip container can differ
in timestamp or serialization even for the same prime sequence. Preserve
the original checksums, compare decompressed content and report discrepancies
separately. Never replace a locked input with a newly generated file.

E02 used different cuts on the DS1 training stream and required all three
primes inside one block. Its separate prospective window W19 is consumed.
For its results use the [archived summary checks](../docs/AST_019_E02.md).

## Runtime telemetry

Every successful run writes `data_generation_telemetry.json` in the output directory.  The file records wall-clock runtime, command-line arguments, CPU count, segment count, prime counts, block counts, and output paths.  It is a reproducibility aid only; it is not used by any CHL kernel or audit metric.
