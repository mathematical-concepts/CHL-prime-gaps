# AST-019 · E02 prospective validation protocol for review

Revision 2 · 2026-12-20 · [E01b findings](AST_019_E01b.md) · **Window selection and E02 execution pending authorization**

**Scope of revision.** Only the evaluation coordinates will be supplied by the [prospective window manifest](AST_019_E02_WINDOWS.md). Freeze this document, the implementation version, input manifest and training-only choices before generating, accessing or summarizing any evaluation observation. No additional support expansion is proposed. This protocol alone authorizes no data access, fit or change to a released model.

## 1 · Population and evidence of separation

| Role | Integer interval | Allocation |
|---|---|---|
| Development and training | [100,000,000,000, 102,000,000,000] | Existing DS1 prime sequence, training only |
| Unused separation | Above DS1 and below the selected start L | No fitting, tuning or scoring |
| Prospective evaluation | [L, U), with U = L + 500,000,000 | 50 adjacent blocks of 10,000,000 integers |

**Coordinates.** L and U remain unset until the authorized draw under the frozen manifest. All eligible windows are disjoint from the [documented DS1 range](../configs/ds1.example.json) and generation context ending at 102,001,000,000. Holding the model height fixed at $10^{11}$ tests transfer to a later interval and may introduce a small height mismatch. Do not select or shift the window after inspecting outcomes.

The [accepted provenance review](AST_019_E02_PROVENANCE.md) is closed. The original proposal and all overlapping windows are excluded as a precaution. No contamination was established. Prospective sampling is independent of outcomes and separated from known historical exposures. Undocumented prior experiments remain possible.

**Approval condition.** Freeze the manifest and protocol in Git before seed acquisition. Obtain authorization for the draw, then record its provenance and the selected coordinates before any separately authorized E02 execution. If prior exposure is discovered, stop and return for review before any scoring. No automatic substitution. Consecutive prime triples remain dependent.

**Sample size.** Use the census of all complete within-block consecutive prime triples in those 500,000,000 integer positions. This fixes exposure, without stopping on a realized count. The planning expression $500,000,000/\log((L+U)/2)$ and historical 45.2833% coverage are for post-selection planning only. Neither is an observation or a power guarantee. Report realized counts by block and never lengthen the sample in response.

## 2 · Partition, cache and parameter lock

1. **Training input.** Use `data/ds1_1e11_w2e9_g2400/real_primes.csv.gz`. The existing DS1 manifest records SHA-256 `c44ed68254796ddd069abf9cf80518481a7e1834e3ab225de12d3fc4848e0cb8`. Verify it before training. Partition DS1 into ten equal coordinate spans of 200,000,000 integers starting at the training lower endpoint, including the final endpoint in the last span. These are protocol-specific cuts. Discard cross-boundary triples and never reuse an old block label as evidence of independence.
2. **Triple rule.** For consecutive primes $p_i<p_{i+1}<p_{i+2}$ define $g=p_{i+1}-p_i,\ h=p_{i+2}-p_{i+1}$. Retain a triple for a partition only when all three primes belong to the same block in that partition. Evaluation block b is $[L+10^7 b,L+10^7(b+1))$ for $0\le b<50$. Reconstruct consecutive triples from the ordered stream before applying any mask. Count excluded block crossings once by the middle prime. No rejoining around a discarded observation. For a sequence of N primes wholly inside the outer window, reconcile its $\max(0,N-2)$ internal triples to assigned and excluded counts. No neighboring context prime enters a score.
3. **Fixed kernel inputs.** Lock $Y=47$, $x=10^{11}$, the original CHL1 ratio, original CHL2 path intensity, and $c=1/(\Theta_{47}\log x)$ for the hybrid. Use unmodified production code. Freeze exact candidate lists and the corresponding E01b certified reference laws before accessing evaluation data. Do not adapt cutoff, height, eta, support or tail policy to the new observations.
4. **Training-only eta.** After separate approval, estimate one new *validation-only* slope per CHL comparator on the same restricted pooled training triples. It is never written to production or to a historical parameter table. With base weights $w_1=R$ and $w_2=R\exp(-\Omega_{\rm path})$, solve
   $$
   \sum_g n_g^{\rm train}\bigl(E_{m,\eta}[h\mid g,A_g]-\bar h_g^{\rm train}\bigr)=0
   $$
   over rows with positive training counts. Include even the unobserved admitted successors in the normalizer. Use the existing conditional solver with training counts only, require a finite interior solution and a pooled mean residual below $10^{-10}$. Require a verified bracket width below $10^{-12}$ for each fitted slope via monotone mean checks. Stop if the target is unreachable or the checks fail. Record slope bounds, counts, log height, masks and hashes before evaluation generation. Use no test-specific, block-specific or per-row estimates. The historical ALL slopes used in E01b were fitted within each historical scoring frame by the [original evaluator](../paper_audits/chl2_consecutive_exclusion_audit.py#L599-L617). They are excluded from both primary contrasts.
5. **Isolation.** Archive the approved Git hash, locked environment, parameter manifest, code and training hashes, and the E01b certificate digest. Use new ignored folders under `outputs/ast019/e02/` with separate training and evaluation inputs, outputs and cache keys. Read only deterministic reference artifacts whose cutoff, height, candidate list, precision and code version are verified. No cached DS1 labels, probabilities on observed-only lists, block fits or test-derived features may enter the evaluation model.
6. **After the lock only.** Reuse the existing [segmented sieve functions](../data_generation/generate_prime_gap_blocks.py) with one fresh cache segment per evaluation block, zero context margin and a single worker. Use inclusive bounds from the block start through the next boundary minus one (first start $L$, last inclusive end $U-1$). Stream the ordered prime segments. Skip the generator’s legacy equal-count block builder, which uses middle-prime ownership and materializes all pairs. Keep the final two primes across chunks to recognize and count crossing triples once. Apply the same chunk accounting to training. Verify generation metadata, checksums, ordering, unique segment ownership, boundaries and triple reconciliation before viewing comparative scores. A technical failure is logged and corrected on the same frozen interval, with no scientific retuning.

## 3 · Definitive support and tail handling

For every g use exactly $A_g=\{h>0:\ g,h\text{ even},\ g+h\le40,\ V_{47}(\{0,g,g+h\})>0\}$. This fixes 190 geometric cells, 141 admitted ordered pairs and 18 positive rows. The [E01b table](AST_019_E01b_CERTIFICATES.md) specifies all pairs, including those absent in any training or evaluation block. There are no singleton rows. If $g=38$ the eligible row is empty.

Classify each within-block transition before any model-specific computation.

- If a purported in-mask triple is structurally impossible, halt for arithmetic and input verification. Never assign a smoothed probability.
- If the preceding gap has no eligible successor list, count it separately as an unavailable row. Otherwise count h outside the mask as an omitted successor. Report both counts, the retained count and coverage over all complete triples, globally and by block. Also report conditional omitted fractions by preceding gap.
- **Primary estimand.** Expected paired log loss conditional on membership of the complete pair in the fixed mask, aggregated by eligible events. Normalize each model on the identical $A_g$. Report the conditioning prominently.
- **Outside mass.** For the fixed and hybrid generative laws report the certified absolute tail $1-\sum_{h\in A_g}K(h\mid g)$ on audited rows. It is one on the empty audited row. Outside the audited first-gap domain give empirical counts only. There is no CHL absolute tail in this protocol. Do not attach omitted observations to a CHL probability, renormalize them into a score, or claim unconditional superiority. An unconditional comparison would require a separately approved mathematical extension with valid total mass.

## 4 · Models, contrasts and uncertainty

The primary models are the two training-only tilted CHL comparators and the undistorted restricted hybrid. Fixed BFT and the two neutral CHL models are descriptive controls. No model selection, diagnostic factors, common-rate tuning or extra subgroup tests are planned.

With loss $\ell_m=-\log p_m(h\mid g,A_g)$ in nats, predeclare two paired contrasts on exactly the same observations.

| Contrast | Per-event difference | Interpretation of a negative value |
|---|---|---|
| P1 | CHL2 minus CHL1 | Lower restricted loss for training-calibrated CHL2 |
| P2 | CHL2 minus hybrid | Lower restricted loss for training-calibrated CHL2 than for the parameter-free hybrid |

P2 compares complete prediction procedures with different fitting privileges. It cannot isolate a causal effect of the path term. Mean log loss, signed paired differences and bits per eligible event are the main outputs. Report mean successor error, coverage, per-block differences and reference tail calibration as descriptive checks.

- Aggregate a count $n_b$ and paired loss sums $D_{b,j}$ for each block. The point estimate is $\sum_b D_{b,j}/\sum_b n_b$. Retain zero-count blocks and report them. Use cell counts with locked probabilities to avoid storing individual loss vectors. A positive observation with zero predicted mass produces infinite loss and a separate failure report. Do not smooth or silently exclude it.
- Carry interval bounds through normalizers, logarithms, slope uncertainty, weighted sums and endpoint quantiles. Require strictly positive lower probabilities and a numerical width below $10^{-8}$ nats for each mean contrast before directional claims. Report any wider result as unresolved. Keep numerical uncertainty distinct from block variation.
- Use 20,000 paired **circular moving-block bootstrap** replicates, NumPy PCG64 seed 190840. Each replicate draws ten starting positions uniformly with replacement from 0 through 49 and takes five consecutive blocks per start modulo 50. Use identical indices for counts and both contrasts. Recompute the ratio of sums, keeping the trained slopes fixed. This targets evaluation variability conditional on the frozen training set.
- For each contrast report two-sided 97.5% percentile intervals (quantiles 0.0125 and 0.9875 with linear interpolation). The two prespecified contrasts use a Bonferroni family target of 95% under the bootstrap approximation. Use outward lower and upper numerical envelopes. As descriptive dependence checks repeat at lengths 1 and 10 (50 and five starts, seeds 190841 and 190842). Report all 50 block rates, lag-one correlation and first-half versus second-half estimates. Do not change the primary length after seeing outcomes.
- If fewer than 40 blocks have eligible observations, any replicate lacks a positive denominator, or the sensitivity conclusions reverse direction, restrict interpretation to descriptive results. Otherwise claim a directional difference only when the corresponding primary interval excludes zero after numerical uncertainty. An interval crossing zero leaves the direction unresolved. This protocol defines no equivalence margin. These uncertainty estimates assume adequate local stability and weak dependence, and do not imply independent triples or a theorem about the primes.

## 5 · Proposed budget and end condition

| Item | Proposed cap for a separately authorized E02 |
|---|---|
| CPU and time | One logical CPU, one worker, single-thread numerical libraries, 3,600 s total wall time including training, generation, evaluation and resampling |
| Process memory and storage | 4 GiB working memory, 8 GiB new local files, chunks of at most 1,000,000 prime records, generation segments of 10,000,000 integers |
| Reference calculations | Reuse the locked E01b scope. If verification needs a rebuild, allow one within the E01b caps and the overall E02 budget |
| Statistical work | Two training-only scalar fits, 50 evaluation blocks, three fixed resampling designs with 20,000 replicates each. No additional tuning rounds |

Record elapsed time, memory, disk, checksums, exclusions and pending work at every phase. Stop at the first exhausted cap, integrity failure or protocol conflict. No wider range, replacement split or automatic resource increase. Return one paired, restricted-scope report including null or adverse outcomes. Request an editorial decision at that point. No publication or production modification is implied.
