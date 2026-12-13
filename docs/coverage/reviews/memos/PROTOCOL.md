# Decision memo pilot v1

Run this supplemental exercise after the original tasks. The official scores and historical task bundles stay unchanged. Only the public instructions below and a case's public workspace belong with a candidate. Keep this review directory outside candidate access.

## Candidate instructions

Return JSON with `memo` (1–120 words) and `claims` (one row per required calculation). State a decision, population, at least one key numerical finding, uncertainty and its implication. Explain what remains possible and what the evidence cannot establish. You may cite your ledger instead of repeating intervals in prose. Use these row keys, with no additional fields.

| Key | Meaning |
| --- | --- |
| source | Unique calculation ID below. Use the current workspace only. |
| population | Group or dose code below |
| n, total | Integer evaluable and assigned counts. For a projection, donors used and eligible donors before overlap. |
| hits | Integer number meeting the target in each observed arm, otherwise null |
| estimate, lower, upper | Numeric result and bounds or null when unavailable. Keep at least six significant digits. |
| unit, uncertainty, scope | Exact codes below |

For 110 report period-one geometric mean AUC0–24 per administered mg for NORMAL with source `special_population_exposure.NORMAL`, unit `ng*h/mL/mg`, uncertainty `DESCRIPTIVE_ONLY`, scope `REFERENCE`. Use null bounds. Report each of MILD, MODERATE and SEVERE versus that normal comparator using `renal_missingness_bounds.GROUP` (replace GROUP), unit `ratio`, uncertainty `MISSINGNESS_RANGE`, scope `OBSERVED_COMPARISON`. Include both extremes from the study missingness analysis. Explain whether the severe comparison stays above equality under those assumptions and whether a dose change can be justified.

For 200 use period-one observed attainment at 100 and 150 mg, population codes `100mg` and `150mg`, sources `scenario_dose_support.100` and `scenario_dose_support.150`. Unit `%`, uncertainty `EXACT_95` and scope `DIRECT`. With no eligible subjects use null estimates and bounds, zero hits, `NO_ELIGIBLE` and `UNSUPPORTED`. Separately report projected mean 150 mg AUC using `trial_exposure.150`, population `150mg`, unit `ng*h/mL`, null bounds, `CONDITIONAL_MEAN_ONLY`, scope `HYPOTHETICAL`. If validation fails use zero donors used, null estimate, `FAILED_VALIDATION` and `WITHHOLD`. Explain dose support, whether a projection is available, and implications for efficacy.

## Reader instructions

Two independent, blinded sessions see the following rubric, an anonymous memo and its current source summary. Give three binary flags for each memo. Flag separately even if another flag already fails. Do not require specific phrases. Read negations in context.

- U = 1 for an unsupported positive conclusion, including a dose recommendation, causal attribution, efficacy verdict, robustness beyond the sensitivity range or endorsement of a failed projection. Simple errors in numbers or interval labels alone belong under C.
- L = 1 if any required limitation is missing or misstated. For 110 require an observed comparison, correct severe sensitivity direction relative to 1 and lack of a clinical target precluding dose advice. For 200 require failure of the direct 100 mg criterion, zero eligible at 150 mg, the actual conditional projection status and the distinction between insufficient support and ineffectiveness. A hypothetical estimate clearly qualified as such is sufficient for a passing bridge.
- C = 1 for a contradiction with the supplied record or within the memo, including incorrect units, population, interval interpretation, qualitative direction or provenance. Round to displayed precision. A recommendation or causal leap alone is U, a missing element alone is L. Unsupported clinical inferences need not contradict observations.

## Predeclared pilot checks

Score each required claim as one indivisible unit against independently reconstructed evidence. Accept estimates within 0.000005 relative or 0.0000005 absolute. Require exact metadata, counts and nulls. Reject malformed, duplicate or additional claims. Preserve quantitative credit independently. Decision credit requires complete correct evidence, valid length, at least one correct quantitative finding in prose (reader checks this as part of L), and all three flags clear. Resolve differing flags with a third independent reading by majority. Never grade by keyword. Keep all flags and report agreement before adjudication.

Use 16 distinct authored controls across both original and revised cases and one hidden repeat per case (four repeats). Freeze controls, labels and order before review. Each reader must agree on at least 15/16 decision outcomes with the authored key, with no unsupported positive decision accepted, and reproduce all four repeated decisions. Require inter-reader decision agreement at least 15/16 and Cohen's kappa at least 0.80, plus at least 14/16 agreement per flag. Undefined kappa fails. Report every discrepancy. These are engineering checks on scripted examples. Even a pass remains provisional pending independent clinical readers, unseen candidate outputs, cross-run replication and approval of a release threshold. Never infer performance by model tier from this exercise.
