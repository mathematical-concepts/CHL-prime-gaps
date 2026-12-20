# CHL2 v2.0.0 · Mathematical and empirical supplement

This index accompanies the [unified manuscript](whitepaper.tex) and the [claim matrix](RC4_CLAIM_MATRIX.md). The [editorial report](RC4_EDITORIAL_AUDIT.md) identifies the historical review build. The [reproduction guide](REPRODUCE_V2_0_0.md) covers the final version. The linked phase records remain as written at each checkpoint. Their earlier prospective language records the decision sequence. The accepted [E02 report](AST_019_E02.md) closes the experimental work.

## 1 · Attribution and interpretation

Banks, Ford and Tao, [Large prime gaps and probabilistic models](https://doi.org/10.1007/s00222-023-01199-0), *Inventiones Mathematicae* **233** (2023), 1471–1518. The source for definitions and equation numbers is [arXiv:1908.08613v3, §1.3](https://arxiv.org/pdf/1908.08613v3#page=4). The [bibliographic comparison](AST_019_BIBLIOGRAPHY.md) records revisions including Lemma 6.3. The audit uses no exceptional-zero or extreme-gap argument.

| Object | Construction | Role in v2.0.0 |
|---|---|---|
| BFT random set | One shared residue choice per prime, cutoff varying with the integer tested | Published antecedent. No empirical score assigned to that varying-cutoff model. |
| Fixed sieve | Same random residue mechanism up to a common Y | Exact conditional reference at its own density. Descriptive control in E02. |
| Density-matched hybrid | Independent Bernoulli retention of each fixed-sieve survivor with probability c | AST-019's descriptive “BFT–Granville” control. No joint authorship or published model name is implied. |
| CHL2 | Conditional ratio times an exponential path approximation, then a terminal tilt and restricted normalization | Tractable weighted kernel. Only DS1 training events set the prospective tilt. |

The historical Cramér–Granville order-zero weight in §5 is another object. The [Holt review](RC3_EDITORIAL_AUDIT.md) and [corrected interpretation](../supplemental_audits/holt_survival_interval_revised_interpretation.md) remain in force. Population evolution, interval survival and the intra-class orientation assignment answer different questions. Neither gap length nor a fixed-height cutoff sweep substitutes for height evolution.

## 2 · Formula and certificate map

| Manuscript location | Supporting material | What to check |
|---|---|---|
| §§4.1 and 4.4 | [C01–C05](AST_019_BFT_CHL2_MATH.md), [fixed-sieve audit](AST_019_FIXED_SIEVE_AUDIT.md) | Positive conditioning event, the two void intervals, reflection, normalized odds and the fixed-law obstruction. |
| §4.4 | [D08 §§1–3](AST_019_D08_HYBRID.md) | The four local counts, thinning identity, historical update above one and incompatible slope requirements. |
| §12, D08 square | [D08 controls](AST_019_D08_HYBRID.md), [E01b §3](AST_019_E01b.md) | Six preceding rows at Y = 47. D08 is a numerical comparison. E01b supplies the interval-based regression on the same square. |
| §12, triangles | [E01](AST_019_E01.md), [span 32 certificates](AST_019_E01_CERTIFICATES.md), [E01b](AST_019_E01b.md), [span 40 certificates](AST_019_E01b_CERTIFICATES.md) | Use the same 13 informative rows to measure widening. Separate the changing row mix, the old odds and the normalizer. |
| §13, table 11 | [Protocol](AST_019_E02_PROTOCOL.md), [provenance](AST_019_E02_PROVENANCE.md), [windows](AST_019_E02_WINDOWS.md), [draw](AST_019_E02_DRAW.md), [transcript](AST_019_E02_DRAW.jsonl) | The prespecified span mask uses a sum of gaps. Historical likelihood filters use their maximum. |
| §13, inference | [Input and training lock](ast019_e02/lock.json), [technical amendment](ast019_e02/preflight.json), [consumption](ast019_e02/consumed.json), [manifest](ast019_e02/manifest.json) | W19 was released for evaluation only after the lock. The JSON repair preserved all numerical values and the original budget. |

For a retained endpoint set H and disjoint interior I, let $d_j(H,I)$ count choices of forbidden classes that preserve H and leave j interior sites before thinning. For a common cutoff the choices have the same weight. With $L_{H,I}(t)=\sum_j d_j(H,I)(1-t)^j$, the conditional probability of an empty retained interior is $L_{H,I}(c)/L_{H,I}(0)$ whenever the denominator is positive. At one, the numerator equals $d_0$. The coefficient of $(-t)^k$ is $\sum_j {j\choose k}d_j$. This yields the binomial moments after division by the total endpoint count.

The [mask calculation](../supplemental_audits/ast019/pilot.py) groups equal survivor masks by exact integer multiplicity. Products of local densities provide independent inclusion–exclusion checks, with alternating Bonferroni bounds when truncated. The annexes distinguish these checks from full enumeration. E01b §5 separates the log discrepancy into the exponential approximation, arithmetic dependence, future exclusion conditioned on the past, and updating the past evidence. The reported mean absolute components cannot be added to recover an absolute total because signed contributions can offset.

## 3 · Reproduction without re-exposure

[Integrity](ast019_e02/integrity.csv), [coverage](ast019_e02/coverage.json), [pairs](ast019_e02/pairs.csv), [tail calibration](ast019_e02/tails.csv), [model scores](ast019_e02/scores.json), [block sums](ast019_e02/blocks.csv) and [numerical envelopes](ast019_e02/uncertainty.json) are the compact evidence for W19. In the block file, D1 and D2 are paired **sums** with outward bounds. P1 and P2 are block means. Use the ratio of summed differences to summed eligible counts, including in resamples. The [independent summary replay](AST_019_E02.md) needs only the block file and uncertainty summary. No prime generation, solver, new split or scientific rerun belongs to the document build.

W19 is consumed for any future change informed by E02. The unknown possibility of undocumented prior exposure remains. The paired comparisons apply only to the common retained events. Neither the absolute tail of a CHL model nor unconditional superiority follows from these results.

## 4 · Deferred topics for Lab v2

These entries record possibilities for a future, separately authorized project. None was implemented in phase F.

- Use the density-matched hybrid as a predictive reference and compare computational costs across representations.
- Examine higher moments, updates of past evidence and longer conditional memory.
- Consider survival polynomials and stage-dependent observables for comparison with Holt.
- Retain AST-H01 as an exploratory hypothesis that Holt, BFT and CHL may preserve different information about a common arithmetic object. No identity has been established.
- Revisit V44 only in a future review using normalization invariants.

The CHL2 v2.0.0 investigation ends at E02. No larger support, additional assessment window or revised kernel is part of this version.
