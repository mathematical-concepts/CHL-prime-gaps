# CHL2 v2.0.0 RC3 · Phase A editorial review

Reviewed 2026-12-19. Editorial checkpoint `6497d490e57f257e3b82c5110bfd868c713b46c7`.
This review covers manuscript production and source attribution. Publication
remains on hold. AST-019 remains a separate P0 review.

## Which version was built

The clean Git base `7ebb1c7` contained RC1. The main worktree had RC2 staged
and the unified RC3 files in the working tree. All five files matched the
RC3 archive byte for byte before editing. The archive SHA-256 was
`c94a8285bcd156b2ec2403b6db0368e97e4005cf65fc53c42eaef202f2ae6b58`.
The original TeX SHA-256 was
`6e17a814097362b97e107becad4e3fd83a3117aab3a802184381cb73941a752f`.
No later source was identified. The later PDF timestamp indicated a rebuild.
The working copy and index on the main branch were left intact.

## Findings and fixes

* RC3 compiled on its own. The old local log recorded a successful manual
  build. All twelve existing figure PDFs carried RC2 metadata identifying
  rounded inline tables as their source. Identical filenames let the original
  check accept them. Regenerating from the six audit CSVs and four conceptual
  definitions removed the ambiguity. The new check rejected the old set at
  figure 1 and verifies each figure's title and source description.
* The compiler works in a clean directory, excludes stale auxiliary files,
  keeps shell escape disabled and optionally saves the final log. The PDF-only
  preamble avoids loading an unnecessary EPS converter. The previous PDF
  survives a failed compile. These checks do not authenticate PDF content.
  Always regenerate the figures when the data or plotting code change.
* Eight of twelve original editorial tests failed against RC3. They expected
  the historical interface, including wrappers, SVG options and Perl discovery,
  or older README wording. The current tests exercise the unified manuscript,
  PDF output and error handling. The former interface is available at the base
  commit. No additional build runner was introduced.
* All ten table bodies already agreed numerically. The generator now reproduces
  the RC3 headings for tables 5–7, distinguishing gap and transition statistics
  and specifying KL units. The optional comparison checks each complete tabular
  block and its source paths and hashes. The manuscript retains its frozen rows.
* Figure 1 describes the approximation to exclusion. Section 8 clarifies
  the gap-length axis and fixes an unmatched quotation. Section 9.2 uses
  “moduli” consistently. The kernel definitions and scale-anchoring appendix
  match the supplied RC3 source. No scientific parameters or audit results changed.

## Holt traceability

The June technical clarification and the September requests were checked
separately. The following entries refer to public evidence. They express no
endorsement or finding of experimental equivalence.

| Item | Status on intake | Verification in the revised manuscript |
|---|---|---|
| June 13 · exact cycle populations | General description only | §2.2, p. 5 specifies initial gap and driving-term counts, the local successor prime, the bound g ≤ 2p₁ and later stages. See [Holt §1.1](https://arxiv.org/pdf/2405.03540#page=2). |
| June 13 · interval of survival | Interval missing | §2.2 gives ΔH(p) = [p²,q²] for consecutive primes. It separates [Holt’s sampling interval](https://www.primegaps.info/survival) from exact cycle counts and CHL2 path survival. |
| September 14 · a, different rates | Present in RC3 | §2.2 explicitly relates the observed biases to populations at the corresponding stage and explains why height evolution matters. See [Holt §§1–2](https://arxiv.org/pdf/2405.03540). |
| September 14 · b, asymptotic fading | Present in RC3 | §§2.1–2.2 and 14 distinguish normalized attenuation from equal gap frequencies. See [Holt §§3–4](https://arxiv.org/pdf/2405.03540#page=17) and the [Lemke Oliver–Soundararajan conjectures](https://arxiv.org/pdf/1603.03720#page=2). |
| Diagnostic scope | Present in RC3 | §§2.2–2.3 and Appendix A, Eq. (1), separate inter-class mass from the null assignment within classes. Uniform ordered pairs induce multiplicity-weighted masses. The convergence implication assumes convergence of the input populations. See [Holt §4](https://arxiv.org/pdf/2405.03540#page=18). |
| Empirical limits | Present in RC3 | §§7–8, 12 and 14 distinguish the fixed-height horizon sweep, gap bands and chronological blocks from height evolution. DS1 cannot establish asymptotic fading. The length confound remains explicit. |

No outstanding editorial request was identified in the two messages. Implementing
the sieve recurrence, testing survival intervals and comparing multiple heights
would require separate scientific work.

## Reproduction and evidence

Use the locked project environment. On Windows the check used Python 3.13.13,
NumPy 2.4.6, Matplotlib 3.11.1 and MiKTeX 26.5 with pdfTeX 1.40.29. Run from
the repository root with the audited output directories under `outputs/`, or
pass the same external `--outputs-root` to the first two commands.

```text
python docs/build_tables.py --strict --verify-manuscript
python docs/build_figures.py
python docs/build_paper.py --keep-log
python -m pytest -q
git diff --check
```

All eleven original CSV hashes matched. Existing A07, A08 and A10 telemetry
recorded passing support, replacement and factorial checks. No DS1 data,
scientific audits or parameter fits were regenerated. Two builds used the
same environment. The twelve figures and final PDF matched byte for byte.
Cross-platform byte identity remains untested.

The full test suite passed (35 tests). The final pass converged on pass 3
with no warnings, missing characters, unresolved citations or references,
duplicate labels, overfull or underfull boxes. Review covered all 23 rendered
pages, figures 1–12, tables 1–10, 38 unique labels, 21 explicit cross-references,
the numbered equation and all 12 cited bibliography entries. No Type 3 fonts
were detected. The generated PDF is 834,572 bytes.

PDF SHA-256 `ea000ffbe18f0e81e013c3dca8f90a15f689685ba767ba782a0f88213567e380`.

## Files in this checkpoint

* `docs/whitepaper.tex` and `docs/build_figures.py` contain the unified source and figure definitions.
* `docs/build_paper.py` and `docs/build_tables.py` implement compilation and verification.
* `README.md`, `docs/README.md`, `docs/REPRODUCE_V2_0_0.md`, `RELEASE_NOTES_v2.0.0.md` and this report document the current workflow.
* `tests/test_release_documentation_builders.py` and `tests/test_release_paper_build.py` cover the editorial regressions.
* `.gitignore` excludes generated manuscript artifacts. The PDF, log, illustrations and audit files remain local.

The manuscript's GitHub links target main. Use the local checkpoint until the
remote contains that revision. The subsequent integration of the historical
Holt supplement from `4b96dfd` leaves the RC3 reproduction chain unchanged.
The editorial checkpoint grants no authorization for release or publication.
