# AST-019 · Prime gaps and probabilistic models

Phase B bibliographic record, 2026-12-19. CHL2 base `64d88fc`, editorial
checkpoint `6497d49`. Publication remains on hold pending the P0 review.
This record leaves the RC3 manuscript and scientific code unchanged.

## Primary source and version control

William Banks, Kevin Ford and Terence Tao, *Large prime gaps and probabilistic
models*, [Inventiones Mathematicae 233 (2023), 1471–1518](https://doi.org/10.1007/s00222-023-01199-0).
Use the [versioned v3 PDF](https://arxiv.org/pdf/1908.08613v3) for the audit.
The [submission record](https://arxiv.org/abs/1908.08613v3) dates v3 to
12 August 2025. The PDF title page carries 13 August 2025.

Local copy in the Lab-math collection `lab`, `1908.08613v3.pdf`, SHA-256
`a8663873f2090f7a7433330f8f6b26222775fbd83285f349401be1d6615dbaba`.
This fingerprint identifies the local file. The section references below
were checked against arXiv.

| Version | Relevant change | Consequence for review |
|---|---|---|
| [v1, 22 August 2019](https://arxiv.org/abs/1908.08613v1) | Original 38-page version. | Use for chronology. |
| [v2, 17 April 2023](https://arxiv.org/abs/1908.08613v2) | The authors added Lemma 3.5 and extensively revised §4, especially the proof of Proposition 4.1. | Use the revised arguments when checking correlations. |
| [v3, 12 August 2025](https://arxiv.org/abs/1908.08613v3) | The authors corrected Lemma 6.3 and updated references. They report that all theorem statements stand. | Check hypotheses and errors against v3, even when citing the 2023 article. |

In [v2, p. 30](https://arxiv.org/pdf/1908.08613v2#page=30) the relative error
in Lemma 6.3 is expressed as O(y²/w). In [v3, p. 30](https://arxiv.org/pdf/1908.08613v3#page=30)
it is O(y³/w). The revised statement specifies y⁴ ≤ w < z, y ≥ √(log x)
and a set of primes in (w,z]. The other hypotheses of the lemma still need
to be checked in any application. This is a targeted comparison of the
revisions relevant to the audit.

## Reading map

| Question | Source and locator | Relevance to CHL2 |
|---|---|---|
| How are individual integers selected? | [Cramér, Acta Arithmetica 2 (1936), 23–46](https://doi.org/10.4064/aa-2-1-23-46) and [BFT §1.1, p. 2](https://arxiv.org/pdf/1908.08613v3#page=2) | Independent inclusion with probability 1/log n for n ≥ 3. RC3 §5.4 uses an exponential gap weight on finite admissible support. |
| How does small-prime sieving enter? | [Granville, Scandinavian Actuarial Journal (1995), 12–28](https://doi.org/10.1080/03461238.1995.10413946) and [BFT §1.2, pp. 3–4](https://arxiv.org/pdf/1908.08613v3#page=3) | Granville screens candidates before random selection. The finite Cramér–Granville control in RC3 multiplies the exponential weight by a pair singular series. |
| Where do arithmetic dependencies enter? | [BFT §1.3, pp. 4–5](https://arxiv.org/pdf/1908.08613v3#page=4) | A residue class is drawn independently for each prime and shared across candidates. Keep the finite sieve and the height-dependent random set distinct. |
| What does an exponential gap law describe? | [BFT §2.6, p. 12, (2.3)–(2.5)](https://arxiv.org/pdf/1908.08613v3#page=12) | Separate Poisson counts in the independent model, a conjectural tail for individual prime gaps, and Gallagher's implication under uniform Hardy–Littlewood hypotheses. None of these statements supplies a finite transition law conditional on the previous gap. |
| What is known about extreme gaps? | [Ford, Green, Konyagin, Maynard and Tao, *Long gaps between primes*, Theorem 1 and §1.1](https://arxiv.org/pdf/1412.5029v3#page=2) and [Maynard, *Large gaps between primes*](https://arxiv.org/abs/1408.5110) | Rigorous lower bounds on maximal gaps among primes. Reserve the proofs for later review. The maximum over an interval and the conditional likelihood on DS1 measure different quantities. |
| What is the connection with Holt? | [Holt, *Expected gaps between prime numbers*](https://arxiv.org/abs/0706.0889) and [RC3 editorial review](RC3_EDITORIAL_AUDIT.md) | Track populations at sieve stages separately from the sampling step and the CHL2 path factor. |

## Retrieval record

The read-only Lab-math search used each query below separately in `chl`
and `lab`, with k = 12 and no reliability filter. The eight calls returned
96 passages, with 12 distinct filenames in `chl` and 19 in `lab`.
Counts can overlap across collections. Ranking and catalogue labels were
used for discovery only.

1. Gaps between consecutive primes, distribution of prime gaps, large prime gaps and maximal gaps between primes
2. Cramér's random model for the primes, independent Bernoulli random variables probability 1/log n, Cramér's conjecture on prime gaps, Granville's refinement
3. Distribution of consecutive prime gaps in short intervals, Hardy–Littlewood prime tuples, Poisson distribution of primes and singular series, consecutive spacings
4. Harald Cramer and the distribution of prime numbers Granville probabilistic models random sieve large gaps

The most direct leads came from `lab`, particularly `1908.08613v3.pdf`
(pp. 3 and 12) and `1412.5029v3.pdf` (pp. 1 and 3). The leading hits in
`chl` included reference lists and work on zeta-zero spacings. Search rank
alone does not establish a gap law. The unreviewed `large_gaps_between_primes.pdf`
(pp. 20–21) served only as a pointer to primary sources.

RC3 already cites Cramér and Granville as `cramer1936` and `granville1995`.
Lab-math's `literature/refs.bib` contains `ford2018`. No entry for the BFT
arXiv identifier was found there at review time. This record supplies source
links for review without adding formal citations to either project.

**Open for Phase C.** Determine which endpoint and empty-interior events
each model conditions on, and how the support and normalization affect the
comparison. No equivalence, numerical result or change to CHL2 is inferred here.
