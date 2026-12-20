# AST-019 · E02 provenance and freeze record

**Current status — documentary review closed. No draw or evaluation authorized.**

The investigator accepted the record at `91f96a2dcccc0e90cb43b8cd3ba7162583055d37`. The original interval is retired without a finding of contamination. The [prospective manifest](AST_019_E02_WINDOWS.md) excludes every window intersecting it. [Protocol revision 2](AST_019_E02_PROTOCOL.md) replaces the original interval-specific confirmation requirement with a precommitted, outcome-independent selection and explicit authorization. Unknown past exposure remains a limitation. No seed or selected coordinates are recorded at this stage.

The following sections preserve the record for the retired proposal. The original gate and its outstanding records refer to that proposal only.

The investigator accepted E01b and conditionally approved the [E02 design](AST_019_E02_PROTOCOL.md). The design of record is the exact text at commit `2944c096a8bbff84f3779886afadedd6f2d3bba8`. Its original draft heading records the status at submission. The conditional authorization supersedes that heading without changing any statistical choice.

## Provenance gate

| Field | Record |
|---|---|
| Proposed evaluation range | [109,300,000,000, 109,800,000,000), 50 consecutive spans of 10,000,000 integers |
| Repository review | See section 1 of the approved protocol. DS1 and the documented generation context are disjoint from the proposed interval. |
| Investigator statement | The investigator cannot rule out an earlier test and expects some documentation or note would ordinarily have survived. This establishes neither actual use nor non-use. |
| Permission to execute | Blocked under section 2 of the conditional authorization. Await instructions. No automatic substitution. |
| Exposure through this audit | No evaluation observations generated, accessed or summarized. No E02 fitting or scoring performed. |

## Supplemental provenance review · 2026-12-20

Public transcription. Local directory roots are omitted below. The original signed-off input is identified by Git blob `6479f50e3624589303eb477a48ade3b8559b2e4c` in the draw transcript. That identifier refers to the original record, not this path-redacted copy. All interval coordinates, findings and qualifications are retained.

The review looked for interval boundaries and larger containing ranges in documentation, configuration keys and cache directory or file names. It did not open prime sequences, compute statistics for the proposed interval or inspect experimental scores.

| Local source | Evidence relevant to possible overlap |
|---|---|
| `CHL-prime-gaps` and `CHL-prime-gaps-old` | Both contain the DS1 cache name `segments_99999000000_102001000000`. Nine of twelve experiment YAML files in the former explicitly reference DS1 or its bounds. None of the twelve mentions either proposed endpoint in the searched forms. |
| `v46t12_ds_pilot_1e11_w1e8/v46t12_ds_pilot_config.json` | Recorded generation bounds 99,995,000,000 to 100,100,010,000. |
| `v46t12_ds1_1e11_w2e9_g2400/v46t12_ds_pilot_config.json` | Recorded generation bounds 99,990,000,000 to 102,000,010,000. The final cache segment name agrees with that upper bound. |
| `v46t12_updated_strategy_config.json`, lines 13–50 | The DS0 and DS1 plans end at or below 102,000,000,000. The DS2 plan starts generation at 999,990,000,000. None covers the E02 interval. |
| `v45t6_data_scale_plan_for_operator_expansion/v45t6_config.json`, lines 6–8 | Candidate limits include 200,000,000,000 and higher. These would cover E02 if used for cumulative generation. The file lists planning alternatives. It gives no evidence those larger runs took place. The separate `v46r0_operator_dataset_T1_g1800_L1e10/v46r0_config.json` records a limit of 10,000,000,000 for that run only. |

Targeted searches also covered available project notes, including the lab notes directory and local CHL continuity material. No reviewed source established an overlapping run. The search was selective. It cannot exclude a differently named range, an unlogged or deleted test, an unexamined archive, or a run on another system. Absence of a note cannot satisfy the approval condition. The proposed interval is neither certified independent nor marked consumed by E02.

## Pinned design inputs

Both working files matched their Git blobs at the accepted revision. These identifiers cover the design and reference table only.

| Input | Git blob |
|---|---|
| [Protocol](AST_019_E02_PROTOCOL.md) | `612a45cf5009948d505e58446d78f1e03d064451` |
| [E01b certificate](AST_019_E01b_CERTIFICATES.md) | `62b88cf9d5c3a43ad1ad73ed75602b9c03b6da05` |

The approved protocol fixes the geometric mask, training and evaluation partitions, models, two primary contrasts, exclusions, outside-mass policy, paired bootstrap, decision rules and budgets. The height stays at 100,000,000,000 even though the proposed evaluation interval is slightly higher.

## Outstanding records at the original stop

This is an incomplete provenance record. Before any evaluation access, record the investigator's explicit statement, implementation commit, environment versions, verified training hashes, reference and mask verification, training-only slope brackets, final parameter and input hashes, and the locked execution budget. Once evaluation begins, record the interval as consumed for subsequent changes informed by it.
