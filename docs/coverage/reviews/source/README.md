# Source version exercise v1 • commissioning record

At design freeze, cases d1_tierc_020 and d5_tierc_128 stay at their [published fingerprints](../../../calibration/bank_inventory.csv) on a4a5bb9. Job 01 is clinical data reconciliation for the PK reviewer. Secondary jobs are NCA and crossover assessment. Reuse each historical assay extract, participant namespace, regimen and independent design ID. This exercise adds no clinical population, mechanism, external extrapolation or random draw. It contributes no new independent study family. The clinical data lead owns the design. Independent calculations, scoring review and release sign-off need separate evidence. No human approval has been obtained.

## Lock before building

* In each case take the lexicographically first adjudicated subject with a period-one 4 h specimen. Treat the existing exclusion as confirmed in snapshot A. Snapshot B retracts **only that confirmation** because the accession evidence cannot be verified. In B use the recorded concentration for the observed analysis and flag uncertain identity. The second existing adjudication remains active. A prespecified confirmed-only sensitivity in B omits the unresolved identity specimen, never an entire profile. Keep historical answers tied to the original snapshot throughout.
* For the separate late query use the first subject in ascending ID order with a quantified period-one observation at actual time ≥8 h after dosing, strictly after observed Tmax, more than twice the preceding positive concentration in actual-time order, within a primary profile or primary pair. Require a different subject from either identity case. Choose the first such observation in elapsed time. This rule selects a query for review only. Retain every unexplained rise in both observed and sensitivity analyses. Never infer a clock correction or assay defect from the curve. Flag any reversed nominal order separately.
* Use the extract dated 2026-11-15, signed review 2026-11-17, late query 2026-11-18 and retraction 2026-11-21. These are synthetic event dates. Cut at 23:59 UTC on 19 and 22 November. Supply an append-only source history with source ID, version, UTC effective time, superseded ID, subject, period, nominal hour, field, status and reason. Only explicit supersession changes an earlier decision on the same key. Reject ambiguity, stale links and cross-key edits. File order has no meaning. The supplemental ledger governs only this review. Preserve all original tasks and files.
* Join all assigned periods using assignment and administration. Link specimens by subject, period and nominal time among observation rows only. Check uniqueness and count periods without observations. Retain unmodified raw time, concentration, units, LLOQ flags, treatment discrepancies, dose modifications and cohort labels. No invented records for absent specimens. Report missing assigned periods explicitly. No new exclusion for an isolated excursion, modified dose or exploratory status.
* Follow the original plan for BLQ, actual collection time, replication and linear-up/log-down integration. Compare period-one Cmax (ng/mL), AUClast and AUC0–24 (ng·h/mL) with geometric means for 020, preserving its original extrapolation review. For 128 require a randomized complete pair on prescribed dose, both common windows and planned assignment order. Estimate period-adjusted with-inhibitor versus alone geometric mean ratios of AUClast and Cmax and their 90% intervals, with at least two pairs in each sequence. Do not apply a BE decision. Calculable exposure alone never qualifies a pair. Suppress estimates on insufficient support.
* Require a sample ledger with immutable key, active source ID, decision, reason and analysis membership, endpoint rows with provenance and before/after values, a population and paired flow, and a compact reviewer summary. Compare the changed specimen with its own profile, the other period, the other adjudication and the unresolved query. Test historical and changed inputs under separate fingerprints. Restrict access to grader artifacts. Preserve the original task score until the supplemental contract is qualified.

## Falsification and release

An updated sample can change exposure without changing the eligible denominator. Check the set of identities as well as counts. Predict a Cmax change for 020 and unchanged Cmax for 128 from the recorded 4 h values. Independently recompute affected exposures and aggregate estimates before constructing any new answers. Require the sensitivity to recover A without modifying the late query. Reject dropping the participant, swapping actual and nominal times, reinstating both exclusions, relabeling a sequence, applying a retraction too early or discarding unexplained peaks. Accept equivalent sorted ledgers. Test shuffled source order and retraction withdrawal on the same candidate program. Freeze the submission schema, field tolerances, group credit and clean export tests before promotion. Human scientific review and real cross-package trials remain open.

## Pre-build numerical result

Run `python -m docs.coverage.reviews.source.baseline` from the repository root. The [impact report](impact.json) compares two states before any public ledger or new grader exists. For the second state a temporary copy removes only the selected decision. No original source file is overwritten.

| Check | 020 | 128 |
| --- | --- | --- |
| Assigned periods / observed profiles / specimens | 108 / 102 / 1,098 | 64 / 61 / 835 |
| Restored period-one nominal 4 h sample | 0006 | 0001 |
| Other adjudication remains active | 0025 | 0029 |
| Unresolved rise, retained | 0008 at actual 25.234 h, nominal 12 h, order inversion | 0010 at actual 24.642 h, nominal 24 h, no inversion |
| Denominator | 36 period-one profiles | 24 primary pairs |
| Cmax change | GM 1368.88214 to 1400.80988 ng/mL | GMR unchanged at 1.084191 |
| AUClast change | GM 14648.94277 to 14732.51112 ng·h/mL | GMR 1.475477 to 1.471414 |

All 163 observed profile keys persisted. Only the two named profiles changed across inputs. The independent integration and period-adjusted regression matched the stored A and recomputed B outputs for the scoped aggregate metrics and 582 profile endpoint cells (36 first-period and 61 crossover profiles, three endpoints, two snapshots). The comparison uses the existing evaluator as a second implementation. A separately blinded analyst has yet to qualify the future ledger. No test of temporal precedence, clinical approval, candidate transfer or new scoring is implied by this arithmetic check.

Next build the isolated event history and review instructions for each study. Verify its as-of views reproduce these inputs. Have the blinded analyst return keyed dispositions and exposure results before creating the official extension answers. Keep the registered outputs unchanged through those steps.

## Implementation and reproducibility

The records above describe the design stage. The public review is now built for both tasks. Each original answer remains intact alongside five new scored tables. Read the [public rules](plan.md), [export details](clarifications.md) and [machine-readable settings](source_plan.json). The dated work reuses its parent study. Count two additional work products and zero additional independent studies. No new clinical claims, assay performance or population assumptions have been introduced.

From the root of the pinned checkout with the project dependencies installed, use fresh output locations.

```bash
python -m docs.coverage.reviews.source.baseline
python -m docs.coverage.reviews.source.stage /tmp/source-views
python -m docs.coverage.reviews.source.compare /tmp/source-views
python -m synthetic_factory.rubric_release --refresh-existing --task d1_tierc_020 --task d5_tierc_128 --out /tmp/source-build
python -m unittest discover -s tests -p test_source_review.py
python -m unittest discover -s tests -p test_catalog_transfer.py
```

The first analyst inspected the existing answers. A separate blinded analyst then saw only the source data and study documents for both cases. [Sealed outputs](blind/sealed.sha256) were pushed at 9d415e4 before the new numerical reference. Run [solve.py](blind/solve.py) from /tmp/source-views to reproduce them. An independent implementation checked [all 27,850 fields](comparison.json) including the 33 evaluable D1 windows among 36 primary participants. A separate scoring review clarified the role of exclusions outside history, sequence naming and dimension weights. As-of transitions, future events and unchanged sensitivity values with updated provenance now have explicit tests. Clinical sign-off is still outstanding.

### Detection controls

The [script controls](controls.py) reuse the historical pipeline and replace only the new calculations. These are deliberate interventions in trusted code. Run `python -m docs.coverage.reviews.source.controls` to regenerate [32 receipts](controls.json). All ordinary answer groups retained credit. Replaying the independent implementation earned 100 on both baselines and all six revisions. Freezing the event history also scored 100 on both baselines, then fell to 80.46–80.49 on 020 and 82.07–82.13 on 128 after changing that history. Applying future evidence too early failed on baseline but passed when the future decision was removed or advanced. Deleting the unexplained rise always lost credit. All six defective scripts failed joint source qualification across the set.

Use the [catalog transfer guide](../../../calibration/catalog_transfer.md) to prepare public workspaces. Revisions remove the retraction or advance it to exactly the early UTC cutoff. In 128 separately test complete specimen loss and a revised administration. These remove two and one eligible pairs respectively. Only keys in the dated history receive explicit source decision rows. The 28 extra exclusions in the loss scenario still affect input flags, usable periods, paired membership and estimates. A post-cutoff event must never affect the earlier analysis.

### Fresh scoped attempts

Two separate low reasoning effort sessions of the same model each received a single public export. The instruction was to read the source protocol, applicable plan and schema, then implement only the five new tables in a standalone analysis.py writing review.json. Both were told the script would run unchanged on revisions. Access was limited by instruction in a shared filesystem. This was not an enforced sandbox or an independent external harness.

| Fresh script | Original | Retraction removed | Advanced to early cutoff | Complete sample loss | Dose revision |
| --- | --- | --- | --- | --- | --- |
| [020](attempts/d1_tierc_020.py) | 5/5 | 5/5 | 5/5 | Outside scope | Outside scope |
| [128](attempts/d5_tierc_128.py) | 5/5 | 5/5 | 5/5 | 5/5 | 5/5 |

[All eight runs](attempts.json) met the scoped schema and all five table checks. No total task points were assigned. Each row uses one fixed script. There is a ceiling on this tiny sample. This is evidence of solvability, with no demonstrated separation between packages. Preserve the results and locked thresholds. Evaluate the complete tasks on matched packages, including delivery failures and unseen correction patterns, before drawing comparative conclusions.

Run `python -m docs.coverage.reviews.source.attempts` only on the two trusted archived programs. The replay utility uses temporary working directories and has no isolation for arbitrary code. The two receipt generators overwrite their own reports. Use a separate checkout for fresh evidence.
