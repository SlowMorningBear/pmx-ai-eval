# Rubric 3 delivered QC audit

The [paired decision check](../decision/README.md) exposed a risk in the catalog grader. A correct rerun could mask an incomplete or incorrect baseline QC record. This is an evaluator test. No human or agent performance is inferred.

## Controls and hypothesis

Start with each of the 200 unchanged reference programs and answer files. Apply exactly one deterministic error to the delivered solution only. In order, drop one confirmed exclusion if present, otherwise decrease the evaluable AUC denominator by one if there is no tail review, otherwise omit a signal on odd IDs with findings, otherwise increase the paired sensitivity count by one. Preserve the original command and every numerical result outside that altered field or row. Hash the original solution, script and submitted JSON. Run the candidate grading entry point, which validates submitted files before fresh execution. A single mistaken QC dimension should lose QC credit. It should not automatically lose unrelated calculation credit.

## Proposed repair and boundaries

Retain rubric 3 dimension weights. Apply the same established QC rule independently to the delivered JSON and the clean baseline replay. Use the lower of the two complete QC scores, counting a repeated error only once. Apply the existing tier C contamination rule to both. A missing or failed execution still follows the existing gate. Explain any extra lost credit in diagnostics. Preserve existing tolerance, order freedom, exclusion synonyms and alternative justifications. Do not compare prose character by character. An equally scored but different partial answer need not be fully reproducible. This rule checks quality against the case on both sides and does not assert fieldwise equivalence.

Keep rubric 2 behavior and historical fingerprints separate. A revised-source replay must use only the revised output against its revised answer. Never demand that the original submission anticipate that change. Leave original case data and scientific reference outputs untouched. Keep submitted evidence, metric consistency and existing replay checks in force. The same-input reference replay and a valid alternative must retain full marks. Document any additional consequences found.

## Acceptance

Require complete unchanged-input fingerprints for the 200 control pairs and 200 successful clean references. For every control require a clean replay, a loss of credit explained by the delivered QC fields, and no erroneous rejection of unrelated valid components. Check independently from the source denominators and counts. Test full credit on reordered valid rows and aliases, a delivered-only failure, a replay-only failure, repeated errors, a tier C omission below the existing gate threshold, and transfer replay on changed evidence. A reference disagreement, failed equivalence, or unaccounted change blocks merge.
