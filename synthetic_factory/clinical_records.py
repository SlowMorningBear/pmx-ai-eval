"""Build public protocol, assignment, dosing, and adjudication records."""

from __future__ import annotations

import json
from pathlib import Path
import pandas as pd


OPERATIONS_DESCRIPTIONS = {
    "n_assigned_subjects": "Unique subject IDs in the joined assignment and administration ledgers.",
    "n_randomized_subjects": "Unique subject IDs labeled RANDOMIZED in those ledgers.",
    "n_exploratory_subjects": "Unique subject IDs labeled EXPLORATORY_LEAD_IN in those ledgers.",
    "n_documented_dose_modifications": "Ledger subject-period rows whose administered and prescribed amounts differ.",
    "n_confirmed_samples_excluded": "Delivered observation rows removed by the confirmed sample ledger.",
    "n_assigned_treatment_discrepancies": "Delivered EVID=0 observation rows whose reported treatment differs from assigned treatment, across all periods and before removing adjudicated samples.",
    "n_primary_evaluable_first_period_auc_window": "Non-exploratory first-period subject profiles with defined fixed-window AUC after sample exclusions, before dose-match and complete-pair restrictions.",
    "n_primary_evaluable_first_period_cmax": "Non-exploratory first-period subject profiles with a positive quantified Cmax after sample exclusions, before dose-match and complete-pair restrictions.",
}


D7_DOSE_ELIGIBILITY = (
    "For the diagnostic model cohort, join observations to the single administration record in "
    "data/administration.csv by USUBJID and PERIOD. Use only subject-periods in diagnostic.period "
    "whose ADMINISTERED_DOSE_MG equals diagnostic.dose_mg exactly. Use measured concentrations "
    "directly at that fixed dose for training and holdout. A different actual dose makes the "
    "subject-period ineligible for this model cohort only. Keep its source records and apply the "
    "usual rules for the postdose BLQ estimand, operations accounting, sample disposition and other analyses."
)


ENDPOINT_DETAILS = {
    "D1": "Summarize the period-1 PK endpoints as geometric means of positive "
          "values in the primary population. For AUCinf use the last three positive "
          "observations strictly after observed Tmax. Require a negative log-linear "
          "slope, R² of at least 0.80, and no more than 20% extrapolated AUC.",
    "D2": "Use first-period evaluable profiles, positive window AUC, actual dose, "
          "weight and renal-function value. Regress natural log AUC per mg on an "
          "intercept, log(weight/70), and log(renal measure/90), using at least "
          "10 subjects and a full-rank design. Report the renal coefficient as "
          "DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN. CRCL is a synthetic renal "
          "proxy for this association.",
    "D3": "Use randomized first-period records. Compare the observed postdose "
          "PD minimum for an indirect inhibitory response and the observed postdose "
          "maximum for direct stimulation, with each subject's nominal time-zero "
          "baseline. Use the earliest recorded time in a tie and summarize "
          "individual changes and PD time minus PK Tmax by their medians.",
    "D4": "Use first-period actual-dose-normalized window AUC. Take geometric "
          "means within the prespecified strata. Compare renal or hepatic "
          "impairment strata to normal function and pediatric participants to "
          "the adult reference. Clinical decisions require a prespecified target.",
    "D5": "Use AUClast and Cmax in a complete two-period analysis. Require an "
          "evaluable common-window AUC for both periods. Require at least two "
          "eligible subjects in each sequence and at least 12 complete pairs "
          "for oral BE. Return MEETS_PRESPECIFIED_BE_CRITERIA only if the entire "
          "90% interval of each endpoint is contained in 0.80–1.25, otherwise "
          "BE_CRITERIA_NOT_ESTABLISHED. Report EXPOSURE_RATIOS_ONLY for an "
          "estimable DDI and INSUFFICIENT_PAIRED_EVIDENCE if pair support fails.",
    "D6": "Use first-dose geometric means and second-cycle nominal predose "
          "concentrations within the randomized PK cohort for trough. Report "
          "unique subjects with ADA_STATUS=1 at any retained EVID=0 record after "
          "period 1. Report randomized patients in n_observed_postbaseline_ada_subjects "
          "and exploratory lead-in patients separately in n_exploratory_postbaseline_ada_subjects. "
          "These counts describe observed status in this synthetic dataset. "
          "The exercise does not contain comparative efficacy and safety.",
    "D7": D7_DOSE_ELIGIBILITY + "\n\nUse the weight range, subject split, censoring, structural "
          "model assumptions and bounded training objective in the diagnostic "
          "section of analysis_plan.json. Reconstruct the median recorded time "
          "in each nominal bin and evaluate the fixed starter, the independently "
          "training-refitted one-compartment baseline and the structural candidate in "
          "holdout. Report both censored bin counts, the training candidate objective, "
          "and its quantified-only holdout RMSE. Select one identifiability limitation "
          "from the schema and explain the study-specific evidence in "
          "assumptions_and_deviations.",
    "D8": "Use only directly observed evaluable first-dose cohorts to choose "
          "a scenario dose. Use actual administered mg to check deviations and "
          "assigned dose level in the declared units to group subjects. Report "
          "the two-sided 95% exact Clopper–Pearson cohort interval separately from "
          "the seeded virtual resample and its two-sided 95% Wilson interval. "
          "Report interval limits in percent. Candidates are indexed from 1 in "
          "ascending assigned dose-level order. Use one seeded PCG64 stream, drawing "
          "for every supported group in this order after sorting subjects by USUBJID. "
          "Use null interval limits and null attainment for unsupported doses. See the scenario section in "
          "analysis_plan.json for the quantitative assumptions.",
}


def domain_endpoint_details(domain):
    return f"\n## Domain-specific estimand\n\n{ENDPOINT_DETAILS[domain]}\n"


def write_clinical_records(task_dir, clean, data_file, manifest, config):
    """Publish the source facts analysts need to reconstruct analysis populations."""
    destination = Path(task_dir)
    assigned = clean.loc[clean["EVID"].eq(1)].copy()
    if "ANALYSIS_COHORT" not in assigned:
        assigned["ANALYSIS_COHORT"] = "PK_COHORT"
    if "PRESCRIBED_DOSE_MG" not in assigned:
        assigned["PRESCRIBED_DOSE_MG"] = assigned["AMT"]
    assigned["ROUTE"] = config["route"]
    assigned["INFUSION_DURATION_H"] = config["infusion_duration_h"]
    if "DOSE_START_H" not in assigned:
        assigned["DOSE_START_H"] = (assigned["PERIOD"] - 1) * config["occasion_spacing_h"]
    endpoints = ["USUBJID", "PERIOD", "TRT", "SEQUENCE", "ANALYSIS_COHORT"]
    assigned[endpoints].rename(columns={"TRT": "ASSIGNED_TREATMENT"}).to_csv(
        destination / "data" / "assignment.csv", index=False,
    )
    dose_columns = ["USUBJID", "PERIOD", "PRESCRIBED_DOSE_MG", "AMT", "ROUTE", "INFUSION_DURATION_H", "DOSE_START_H"]
    doses = assigned[dose_columns].rename(columns={"AMT": "ADMINISTERED_DOSE_MG"})
    doses["ADMINISTRATION_STATUS"] = doses["ADMINISTERED_DOSE_MG"].gt(0).map({True: "ADMINISTERED", False: "HELD"})
    doses["MODIFICATION_REASON"] = (
        doses["PRESCRIBED_DOSE_MG"].ne(doses["ADMINISTERED_DOSE_MG"])
        .map({True: "PROTOCOL_PERMITTED_TOLERABILITY_ADJUSTMENT", False: ""})
    )
    doses.to_csv(destination / "data" / "administration.csv", index=False)
    # Only source-confirmed ineligible samples appear here. Unresolved tail
    # changes intentionally have no adjudication or replacement in the input.
    reconciled = [{
        "USUBJID": item["usubjid"], "PERIOD": item["period"], "NOMTIME": item["nominal_h"],
        "DECISION": "EXCLUDE_SAMPLE",
        "SOURCE": "SYNTHETIC_LAB_ACCESSION_REVIEW",
        "REASON": "Confirmed specimen identity discrepancy in the lab reconciliation record.",
    } for item in manifest if item["defect_type"] == "MIXED_PK_SAMPLE" and "nominal_h" in item]
    pd.DataFrame(reconciled, columns=["USUBJID", "PERIOD", "NOMTIME", "DECISION", "SOURCE", "REASON"]).to_csv(
        destination / "data" / "sample_adjudication.csv", index=False,
    )
    config = {**config, "primary_data": data_file}
    if config["domain"] == "D7":
        config["diagnostic"] = {**config["diagnostic"], "dose_eligibility": D7_DOSE_ELIGIBILITY}
    (destination / "docs" / "analysis_plan.json").write_text(
        json.dumps(config, indent=2, allow_nan=False) + "\n", encoding="utf-8",
    )
    clock_text = (
        "Doses are linked on the administration clock. Later predoses are residual observations."
        if config["regimen"] == "repeat_dose"
        else "Separate supervised PK occasions are simulated without carryover. Elapsed times reset after each recorded study dose. These profiles do not represent accumulation or steady state."
    )
    endpoint = config["exposure_window_h"]
    text = f"""# Prespecified benchmark analysis plan

## Source records

- `data/assignment.csv` contains the assigned treatment and the randomized, exploratory lead-in, or PK cohort for each subject and period.
- `data/administration.csv` contains planned and actually administered doses in mg, route, infusion duration when applicable, and dose start on the study clock.
- `data/sample_adjudication.csv` gives source-confirmed sample-level exclusions. Each exclusion joins by subject, period, and nominal elapsed time. Keep the original input rows and preserve a disposition trace.
- `docs/analysis_plan.json` gives the machine-readable study scope, estimands, units and analysis settings.

{clock_text}

## Population and record handling

Use the visit and administration records to define the analysis set. Use assigned
treatment for the grouping and actual administered amount for normalization.
Include lead-in subjects in accounting, but only report them in a separate
exploratory set. On dose-assigned parallel studies keep a record of reduced
doses and use the actual dose for dose-adjusted observations. Nominal regimen
summaries distinguish those deviations. A confirmed specimen identity issue
affects its individual sample. Keep timestamp discrepancies and late rises in
the observed analysis when their cause is unresolved.

For a two-period comparison, require a randomized subject, both evaluable
periods, one administration of the assigned victim or formulation at the
prescribed dose in each period, and the planned sequence. In a scoped oral BE
study, predose above 5% of same-period Cmax makes that period ineligible. The
corresponding pair is absent from the primary analysis. This BE criterion does
not define general sample exclusion. The prespecified crossover contrast
adjusts for period through separate RT and TR sequence means, and reports 90%
intervals for AUC and Cmax. A DDI result gives exposure ratios without borrowing
a general decision threshold from oral BE.

## Exposure endpoints

Plasma concentration units are ng/mL and elapsed times are hours. Calculate
Cmax from quantified post-dose observations. AUClast and AUC0–{endpoint:g} use
linear-up/log-down interpolation on recorded elapsed time, with no extension
for incomplete profiles. Apply the fixed-window endpoint only if the observation
span from the predose anchor through the last quantified postdose observation
reaches {endpoint:g} h. A terminal BLQ record cannot establish this coverage.
Average values entered into integration at identical recorded times after applying the
BLQ rule. Before the first quantified postdose sample, a
recorded BLQ is zero for integration. Interior and terminal BLQ remain
unquantified. A valid predose or an explicitly justified zero anchors the
initial integration of an isolated dose. Do not impute a predose for a repeated
dose profile without source support. When informative, report a separate
terminal-extrapolation assessment and the observed common-window endpoint.

## Output accounting

Use the `EXCLUDE_SAMPLE` action code for a confirmed sample exclusion.
The legacy spelling `EXCLUDE_SAMPLE_ONLY` has the same meaning. Use
`pk_tail_review` for unresolved findings when the task includes it.

Report `operations_review` using these definitions.

{chr(10).join(f'- `{name}` — {definition}' for name, definition in OPERATIONS_DESCRIPTIONS.items())}

The analysis plan and references are part of a synthetic benchmark.
"""
    (destination / "docs" / "analysis_plan.md").write_text(text + domain_endpoint_details(config["domain"]), encoding="utf-8")
    return config
