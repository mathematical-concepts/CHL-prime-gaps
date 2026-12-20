# CHL2 v2.0.0 RC4 · Phase F editorial report

2026-12-20 · **Research closed for this version. Candidate for investigator review only.**

## Review trail and changes

- RC3 is preserved at `6497d490e57f257e3b82c5110bfd868c713b46c7`. The [RC3 review](RC3_EDITORIAL_AUDIT.md) identifies its production inputs and Holt corrections. Its PDF matched SHA-256 `ea000ffbe18f0e81e013c3dca8f90a15f689685ba767ba782a0f88213567e380` before editing. The RC3 source remained unchanged through acceptance of E02 at `482a708d0448fadac063c7a403708feea1664fa2`.
- The [17-entry claim matrix](RC4_CLAIM_MATRIX.md) was committed at `fe0194b28b0e5efbec4cbc5aee02621798cbde67` before the first manuscript change. The [change log](../CHANGELOG.md) and [supplement](SUPPLEMENT.md) accompany the candidate.
- The [unified TeX](whitepaper.tex) contains all equations, references and tables. The local review package includes the compiled PDF, its twelve figure PDFs, the TeX diff against RC3 and the editorial diff since E02. The PDF, log, patches and review archive are generated artifacts excluded from source commits.

| RC4 location | Editorial outcome |
|---|---|
| Abstract and §1, pp. 1 and 4 | Distinguish the three types of evidence. Present the favorable and adverse contrasts together. Scope the contribution to representation, implementation and evaluation. |
| §§2–4, pp. 5–9 | Preserve Holt's stage and survival interpretation. Cite [BFT in Inventiones](https://doi.org/10.1007/s00222-023-01199-0) and [v3](https://arxiv.org/abs/1908.08613v3). Distinguish variable cutoff, fixed cutoff and the independently thinned control. Give the endpoint identity, Proposition 1, the exact history correction and the two-row obstruction. |
| §§5–11, pp. 10–20 | Identify same-cell calibration, replace the broad irreducibility claim with a comparison against tested controls, and keep the original ten numerical table bodies. |
| §12, pp. 20–21 | Distinguish finite-law proximity, support composition, widening fixed rows, changes in normalization and slope sensitivity. |
| §13, pp. 21–22 | Table 11 gives both differences, individual intervals and the lower-loss comparator. Text records selection, training split, coverage, height transfer, sensitivity, exterior mass and inferential limits. |
| §§14–16 and appendices, pp. 22–25 | State scope and provenance limitations, separate the historical pipeline from E02, update execution disclosure and retain the conditional orientation result. |

**Reading the main result.** On 8,839,019 eligible W19 events, the CHL2 loss difference was −0.000354901266 nats versus CHL1 and +0.000141371926 versus the untuned hybrid. The hybrid attained the lowest restricted log loss of the three. The manuscript gives both results in the abstract, prospective section and conclusion. Historical DS1 gains compare different fits and supports.

## Documentary reproduction

Use [the build guide](README.md) with the existing historical CSVs. The review used Windows, Python 3.13.13, Matplotlib 3.11.1, MiKTeX 26.5 and pdfTeX 1.40.29. The two data-dependent builders used the same external `--outputs-root <external-outputs>`. The table check used `--output-dir outputs/rc4/tables`. With the usual local outputs root the equivalent commands are

~~~text
python docs/build_tables.py --strict --verify-manuscript
python docs/build_figures.py
python docs/build_paper.py --keep-log
python -m pytest -p no:cacheprovider -q tests/test_release_documentation_builders.py tests/test_release_paper_build.py
git diff --check
~~~

The initial figure check stopped on its RC3 assumption of ten tables. The existing builder now requires eleven with W19 last. The original table validator still checks all ten historical tables against eleven CSVs. The additional editorial regression reads the committed E02 summaries to check both signed point values, outward-rounded endpoints, model means, coverage and event counts. There is no separate publication runner.

### Results

| Check | Result |
|---|---|
| Two full documentary builds | Identical PDF and twelve figure SHA-256 values across builds. Three pdfLaTeX passes each. |
| Final PDF | 25 pages, 861,698 bytes. SHA-256 `118cf79793b62639ac30e049c36546a31afe0a1beddcfb3309750acfdaa6be7d` |
| Unified source | SHA-256 `ebca8397b99fe0f3307cfc62a18f6d4a7f1744f40727289855b3e2eaa2cc4dbc` |
| Editorial tests | 18 passed. No scientific test suite or dataset generator invoked. |
| Final log | No errors, unresolved citations or references, duplicate labels, missing glyphs, warnings or overfull or underfull boxes. |
| Structure | 45 unique labels, 33 explicit references, 13 bibliography entries all cited. Figures 1–12, tables 1–11 and numbered equation (1) in Appendix A. |
| PDF inspection | All pages rendered and visually reviewed. No unresolved internal destinations, visible unresolved markers or Type 3 font markers. |
| Historical consistency | Ten marked table bodies unchanged, figures identical to the existing audited assets. CHL1 and CHL2 definitions and the path equation match RC3, allowing the added definition label. Holt discussion and orientation appendix retained. |
| AST-019 consistency | The 14 reported TV distances agree with E01b. Aggregating the archived block sums reproduces both displayed differences and confirms their signs in every block. The published E02 intervals were read from the frozen files without resampling. |

## Remaining limits and decisions

1. The proof is for the finite shared sieve and the specified thinning. The first moment and the full consecutive-gap law answer different questions. Neither establishes the corresponding law for actual primes.
2. The W19 comparison covers 45.0091% of complete within-block triples. CHL has no absolute tail here. Terminal calibration differs across procedures. The block intervals depend on local stability and dependence assumptions.
3. The residual possibility of undocumented historical exposure remains. W19 is consumed. The [technical verification incident](ast019_e02/preflight.json) preceded exposure and left the fits unchanged.
4. Byte identity was tested in the stated environment only. The manuscript's GitHub links target main. Availability of the new files on a remote has not been tested or asserted. The concept DOI identifies the project. It does not designate a published RC4.
5. The investigator retains the final editorial and publication decision. The [Lab v2 handoff](SUPPLEMENT.md) is a list of deferred questions only. No additional experiment, recalibration, production edit, public upload, tag or release followed E02.
