# CHL-prime-gaps v2.0.0

Version 2.0.0 is the minimal academic release of the CHL2 finite-window conditional Hardy--Littlewood Markov kernel. It starts from the public v1.8.1 code line, preserves the production kernel, and closes the principal reproducibility, modular-diagnostic, and factorial-compatibility audits needed for a new preprint.

## Production kernel

The release keeps:

```text
CHL1 = R
CHL2 = R * P
```

with

```text
R = conditional singular-series ratio
P = exp(-Omega_path), the first-order no-interior survival factor
```

Likelihood is an evaluation metric, not a factor of the kernel.

## Historical finite-window result

The DS1 window is:

```text
[10^11, 10^11 + 2*10^9]
10 chronological blocks
78,934,825 pair-count transitions
finite support g <= 2400
```

In `S_all`, CHL2 improves CHL1 by approximately `8.376322e-4` nats per event, positive in 10/10 chronological blocks. The sign remains positive in all principal strata for `Y = 31,47,61,73`. The sparse `S_>240` cell is retained only as a stress diagnostic.

The anchored models use the same historical block and stratum for calibration
and scoring. The prospective comparison below uses a different support and
training-only calibration.

## Prospective conditional comparison

With the previously frozen mask and DS1-only CHL slopes, the W19 comparison
retained 8,839,019 of 19,638,279 complete within-block transitions (45.0091%).
The paired loss differences in nats per eligible event were

| Contrast | Difference | Individual 97.5% circular block bootstrap interval |
|---|---:|---:|
| CHL2 minus CHL1 | −0.000354901266 | [−0.000375920197, −0.000335048351] |
| CHL2 minus untuned hybrid | +0.000141371926 | [+0.000133457364, +0.000149277467] |

CHL2 had lower loss than CHL1. The hybrid had lower loss than CHL2.
This comparison is restricted to the common support and subject to the
[dependence, calibration and provenance limitations](docs/AST_019_E02.md).
W19 is consumed.

## Modular diagnostic replacement

Version 2.0.0 uses:

```text
absolute_prime_os_previous_gap_conditioned
```

as the reproducible five-modulus direct control and compares it with:

```text
orientation_lift_chl2_gap_population
```

The orientation lift improves weighted KL and L1 in all 50 block--modulus and five pooled-modulus comparisons and changes the `q=3` wrong-sign flag from 11/11 to 0/11.

## Historical Table 4 correction

The v1.8 Table 4 values:

```text
q=11 -> 0.100000
q=13 -> 0.083333...
```

were produced by a mixed implementation artifact:

```text
upstream OS CSV omitted q=11,13
-> residual audit emitted zero rows
-> downstream normalizer used a uniform-row fallback
-> diagonal = 1/(q-1)
```

The provenance is now closed and documented in `docs/NAIVE_TABLE4_LEGACY_PROVENANCE.md`. The legacy object is not used as a scientific baseline in v2.0.0. Strict gates now reject absent moduli, incomplete support, non-finite values, non-normalized rows, and zero-sum rows.

## H/R/P compatibility

The public A10 audit evaluates all eight vertices of the common-support `2^3` cube:

```text
H = marginal two-point singular-series factor
R = conditional singular-series ratio
P = path survival
```

The full-window ranking retains CHL2 as the best vertex. The `H:R` interaction is stably negative, and adding `H` when `R` is already present reduces likelihood both with and without `P`. Adding `P` to CHL1 produces the positive CHL2 gain.

## Paper and reproducibility chain

The source `docs/whitepaper.tex` contains
ten unchanged historical tables, one prospective table and the bibliography.
The [supplement](docs/SUPPLEMENT.md) links the mathematical certificates
and restricted W19 results. CHL2 improved on CHL1 and lost to the untuned
hybrid on 8,839,019 eligible events. For the ten historical tables and audited
CSVs, run `python docs/build_tables.py --verify-manuscript`. Generate the twelve
PDF figures with `python docs/build_figures.py` and compile with
`python docs/build_paper.py`. See [the reproduction guide](docs/REPRODUCE_V2_0_0.md).

The generated PDF is a GitHub/Zenodo/arXiv release artifact
only upon authorization and stays outside source commits.

The [GitHub repository](https://github.com/mathematical-concepts/CHL-prime-gaps)
is the source for scientific reproduction. Its [README](README.md) gives
the commands to [generate DS1 locally](data_generation/README.md) and run
the numerical producers. The [paper guide](docs/README.md) uses those
results to build the figures and manuscript. Datasets, experimental caches
and bulk outputs stay local.

## Scope and exclusions

The v2.0.0 reproduction chain excludes the following items.

```text
chl_lab/
full Lab v2 DAGs
DS1 or caches
scientific output directories
CHL-Z
Lockstep/IE experiments
the historical Holt supplement (preserved separately in supplemental_audits/)
quantitative low-wheel or local LOS claims without public producers
```

The release also withdraws the interpretation of `Omega_path` as an autonomous modular mechanism. It remains the first-order consecutive-gap survival factor and contributes to likelihood; residue-conditioned raw averages are length-confounded.

## Citation

Use the conceptual Zenodo DOI:

```text
10.5281/zenodo.20368548
```

Record the version-specific DOI externally with the actual tag after the archive assigns it. The manuscript, source and tag remain unchanged.
