# Case work order and review record

Use one copy per proposed or revised case. The coverage lead opens it during phase 1, the case team records its evidence during phases 2–6, and the release maintainer checks the signed record at freeze. Keep the public study brief separate from evaluator answers, withheld inputs and control results. The [bank master plan](BANK_MASTER_PLAN.md) defines the jobs in section 3, case acceptance in section 4 and release decisions in section 8.

## Fillable case brief

| Complete before authoring | Team entry |
| --- | --- |
| Identity and ownership | Task ID or proposed slot [ ], parent release and bundle fingerprint [ ], contract version [ ], domain [ ], author [ ], independent analyst [ ], scoring reviewer [ ], release owner [ ]. |
| Clinical job and recipient | Primary job [ ], secondary job(s) [ ], independent design ID [ ], shared generator and scorer lineage [ ], intended reader and the decision they need to make [ ]. |
| Scientific contract | Population [ ], exposure/regimen and comparator [ ], endpoint, units and time window [ ], estimand [ ], intercurrent events, eligibility and missingness rules [ ], necessary support and conditions requiring an indeterminate conclusion [ ]. |
| Data and work product | Public source files and stable row/join keys [ ], assignment, dose, assay and clock precedence [ ], applicable external comparison and limitations [ ], required candidate artifact(s) and fields [ ], scope of any held-back outcomes [ ]. |
| Acceptance fixed before seeing results | Critical decision and supporting quantities [ ], alternate defensible methods [ ], tolerance or uncertainty criterion and justification [ ], graded group, dependency and acceptable result [ ], wrong conclusion, severity and required loss of credit [ ], input change and expected changed/invariant outputs [ ]. |

## Evidence and closure

1. **Author.** Attach the versioned public export, evaluator reference, case fingerprint, keyed population and disposition records, numerical results and relevant plots. Record the denominators, exclusions and assumptions supporting the decision.
2. **Independent analyst.** Work from the public export. Record any shared code, data-generation knowledge or prior exposure to the answer. Save the dated independent derivation and conclusions before comparing them with the reference. Attach a discrepancy table with the affected keys, size of difference, acceptance criterion and resolution.
3. **Scoring reviewer.** Replay the reference, a valid alternative, the prespecified wrong analysis and the changed-input submission. Record expected and observed group scores and scientific decisions, including work that should retain credit. Link the replay command, input fingerprints, receipts and any corrected tests.
4. **Release owner.** Record a separate decision for source/population, scientific computation, external plausibility/applicability, scoring and reproducibility. For each enter reviewer [ ], date [ ], pass/revise/blocked [ ], evidence commit and artifact [ ], scope or finding [ ], owner and next action [ ]. A material unresolved discrepancy keeps the case open. If the evidence supports a narrower claim, revise the public contract, reference, scoring groups and register together, then return the affected items to independent review.

**Return to review.** Log the triggering change, old/new fingerprints, affected jobs and related cases sharing the generator or scorer. Source or protocol changes reopen population and scientific checks. Scorer or tolerance changes reopen valid-alternative, negative-control and transfer checks. Environment changes reopen clean replay. Extend re-review to downstream outputs affected by any change. Preserve the prior decision and receipts, obtain new sign-off and run the full freeze checks in phase 7 of master plan section 6.

## Batch coverage-register handoff

Store one row per `task_id`, `contract_version` and `job_id` combination. Use the same design ID for quality variants or seed changes. Aggregate distinct tasks and designs separately. The proposed fields below give reviewers matching keys for the work order and evidence.

| Field group | Machine-oriented column names |
| --- | --- |
| Identity and design | `task_id`, `contract_version`, `job_id`, `primary_job`, `domain`, `design_id`, `generator_lineage`, `scorer_lineage`, `source_tier`, `design_difficulty`, `reporting_band`, `route`, `regimen`, `population` |
| Claim and evidence | `scientific_question`, `intended_use`, `decision_supported`, `required_artifact`, `source_file_key`, `score_group`, `negative_control`, `verification_method`, `known_limits`, `evidence_commit`, `evidence_path` |
| Review | `coverage_state`, `review_decision`, `reviewer`, `review_date`, `open_issue`, `owner`, `next_action` |

Use the master plan's evidence states for `coverage_state` — proposed, present in data, graded, independently verified, agent-tested. Advance each job only on its own receipts. Keep blocked work visible under its last supported state.

## Illustrative future work order — pediatric exposure bridge

**Proposed D4 job 6.** A reviewer needs to decide whether a prespecified pediatric regimen can be compared with an adult exposure target in each age stratum. Commission a synthetic study with qualified adult reference data, weight-based pediatric administration records and assay/visit ledgers. Define the target, exposure interval, required sampling and age strata in the public protocol. Request a stratum-level eligibility and exposure table with uncertainty, plus a short justification identifying which comparisons the evidence supports.

**Planned evidence test.** Design one stratum with the observations required for the prespecified exposure comparison and another with insufficient coverage of the interval. The reviewer should be able to reproduce both dispositions from keyed records. A valid submission reports the supported comparison and gives the prespecified reason for withholding the other. The scorer should penalize a dose recommendation derived from the unsupported comparison while preserving credit for the supported stratum. Prepare a revised input that restores the missing coverage and prespecify which eligibility, estimates and conclusions need recalculation. Eligibility alone cannot establish target attainment.

**Review disposition.** This example is a study brief. Its register state is **proposed**. An assigned author must deliver the records and contract, and an independent analyst must verify support in both strata before any scientific claim is closed.
