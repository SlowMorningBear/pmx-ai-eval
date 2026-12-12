"""Build public prospective-study instructions without evaluator controls or answers."""

from pathlib import Path

from synthetic_factory.trial_panels import write_panels


TRIAL_TASKS = {"d8_tierc_199", "d8_tierc_200"}
TRIAL_MODULES = ["trial_qualification", "trial_simulation", "trial_exposure", "trial_delivery"]


def trial_sections():
    def section(keys, dimension, weight, fields, instructions, **rules):
        types = dict(text="string", flag="boolean", integer="integer", number=["number", "null"],
                     optional=["boolean", "null"], count=["integer", "null"])
        props = {key: {"type": types[kind]} for key, kind in fields.items()}
        tol = {key: 1e-6 for key, kind in fields.items() if kind == "number"}
        return dict(keys=keys.split(), properties=props, dimension=dimension, weight=weight,
                    instructions=instructions, relative_tolerance=tol, absolute_tolerance=tol, **rules)

    return dict(
        trial_donors=section("subject", "analysis_population", 1,
            dict(subject="text", mg="integer", in_pool="flag"),
            "One row per eligible historical donor with USUBJID as subject, observed dose and pool flag.", exact=True),
        trial_support=section("task", "analysis_population", 1,
            dict(task="text", arm_support="flag", bridge_support="optional", outcome_support="flag",
                 selection_supported="flag", reasons="text"),
            "One row keyed by the full task ID. Report each evidence decision and the sorted reason codes.", exact=True),
        trial_validation=section("quantity", "diagnostics", 2, dict(quantity="text", value="number"),
            "Report the outcome and applicable bridge diagnostics listed in docs/trial_plan.md."),
        trial_exposure=section("mg", "calculation", 1,
            dict(mg="integer", count="integer", provenance="text", mean_auc="number"),
            "Report each arm's conditional mean AUC in h*ng/mL, support count and provenance.", exact=True),
        trial_selection=section("scenario endpoint choice", "calculation", 3,
            dict(scenario="text", endpoint="text", choice="text", count="count", mcse="number"),
            "One count and probability-scale Monte Carlo SE per scenario, endpoint and dose or NONE.",
            exact=True, depends_on="trial_donors", trial_comparison=True),
        trial_rates=section("scenario mg quantity", "diagnostics", 2,
            dict(scenario="text", mg="integer", quantity="text", value="number", mcse="number"),
            "Mean proportion and Monte Carlo SE per scenario, dose and named event.",
            exact=True, depends_on="trial_support", trial_comparison=True),
        trial_sensitivity=section("quantity", "diagnostics", 1,
            dict(quantity="text", value="number", mcse="number"),
            "Analytic null probability and applicable stress contrasts, with paired SEs.",
            exact=True, trial_comparison=True))


def install_trial(target):
    write_panels(target, target.name)
    # Scientific assumptions are frozen in the design record. Omit the generation
    # model for the fitted oral bridge, evaluator seeds and private controls.
    review = Path(__file__).resolve().parents[1] / "docs/coverage/reviews/trials"
    plan = (review / "protocol.md").read_text()
    plan = plan[plan.index("## Evidence boundaries"):plan.index("## Numerical acceptance")]
    start = plan.index("To qualify the hypothetical")
    end = plan.index("- Fit log(test AUC")
    plan = plan[:start] + (
        "A separate, hypothetical calibrated crossover panel is provided at 75 and 125 mg "
        "(120 independent pairs each) and 150 mg (160 validation pairs). Each level is "
        "balanced between RT and TR orders. Reference is 100 mg. Never pool this panel "
        "with observed support. If absent, report BRIDGE_UNSUPPORTED.\n") + plan[end:]
    plan = plan.replace("Commission two independent validation panels", "Use separate validation panels")
    plan = plan.replace("Publish panel ID, task, subject, corresponding AUC, R and T. Keep the generating shocks private.",
                        "The supplied records include panel ID, task, subject, AUC, response R and toxicity T.")
    plan = plan.replace("The [analytic design checks](design_checks.json) give an acceptance interval of approximately 0.002787 to 0.006741. ", "")
    plan = plan.replace("full window coverage, and adjudication policy",
                        "full window coverage, full washout, and adjudication policy")
    plan = plan.replace("Report loss by interval, actual dosing, observed outcomes and missing outcomes separately.",
                        "Use the trial_rates summaries below. Interval loss follows by subtraction. "
                        "Dosing is one minus the missed rate. The observed response fraction over all randomized "
                        "participants equals the composite response rate. The observed toxicity fraction over "
                        "all randomized participants equals composite toxicity minus loss16. "
                        "No additional table is required.")
    intro = """# Prospective synthetic trial analysis

Apply only the design corresponding to the last three digits of this task. Keep the original historical analysis unchanged. Assess synthetic data in data/trial/ independently of the historical assay records. Outcomes are in outcomes.csv.gz. Task 200 also uses crossover.csv and crossover_source.json. Source sufficiency can change on replay. Do not infer missing evidence from this document. Use the same panel records for every trial scenario. The trial-level endpoints are hypothetical.

"""
    plan += """
## Required numerical outputs

Use a declared reproducible seed with a high-quality random generator and fresh independent trials within each scenario. Keep the original historical seed unchanged. Specify the additional seed and algorithm in assumptions_and_deviations. Equivalent balanced slots for exchangeable subjects are acceptable. Within each arm report means of trial proportions and their sample SD divided by sqrt(20,000). This is Monte Carlo error, distinct from across-participant variability. Compare paired changes using trial differences. Output JSON fractions, never percentages for these seven new tables. Keep at least eight significant digits.

* trial_support uses task equal to the full task ID. arm_support requires at least 100 historical donors per source arm (200 requires only the 100 mg source arm). If this fails include INSUFFICIENT_ARM_SUPPORT. bridge_support is null for 199. outcome_support requires the panel checks. Set selection_supported true only if all applicable checks pass. Give reasons in ascending lexicographic order joined by | without spaces, empty string for no failure.
* trial_donors includes only eligible historical donors under the original fixed-window and matching rules. The IV pool requires 100 donors per arm. Oral in_pool requires bridge support and overlap. Failure of only the outcome check does not remove a donor.
* trial_validation quantities are dependence (observed pooled score), expected (its theoretical mean), se (design SE), max_cell_error (largest absolute error over all joint cells and levels). For oral also supply slope, slope_se, residual_sd, bias (observed minus predicted mean log ratio), rmse, coverage, lower and upper (calibration support limits), fraction (overlap). If records fail structural requirements, use null for unavailable statistics. Retain computable diagnostics on numerical validation failure.
* trial_exposure uses one row per dose. For EMPIRICAL report number of donors and arithmetic mean AUC. For oral use the overlap pool for both arms when qualified. At 150 mg use HYPOTHETICAL with that count and mean at 100 mg multiplied by exp(slope × ln(1.5) + residual_sd²/2). On bridge failure keep all directly eligible 100 mg donors, report 150 mg as UNSUPPORTED with count zero and null mean. Report exposure even if clinical selection is withheld.
* trial_selection uses FIXED and UNCERTAIN plus oral STRESS. Each PRIMARY vector includes choices as dose strings without units and NONE. Oral also supplies LATENT vectors from the fully observed outcomes. Give count and mcse = sqrt(p × (1−p)/20,000) where p is count/20,000.
* trial_rates quantities are response and toxicity as used for PRIMARY selection. Oral adds missed, loss8 and loss16 for the probability of a missed dose and cumulative losses over randomized denominators. Use the same scenarios as trial_selection.
* trial_sensitivity quantity null_family is the exact probability that any higher dose beats the reference by the specified significance test alone under independent response probability 0.5 in all arms. Condition on the shared control count, then integrate over its binomial distribution. Use null mcse. Oral adds loss16_100, loss16_150 and select_NONE (PRIMARY), each the STRESS minus UNCERTAIN mean difference with paired mcse.
* When selection is unsupported retain all expected keys, setting all selection counts, rates, paired changes and their mcse to null. Still compute null_family.
"""
    scoring = (review / "scoring.md").read_text()
    plan += "\n## Scoring\n\n" + scoring[scoring.index("Use the standard"):scoring.index("4. Before release")]
    (target / "docs/trial_plan.md").write_text(intro+plan.rstrip()+"\n", encoding="utf-8")
    path = target / "task.yaml"
    text = path.read_text()
    if "trial_substudy:" not in text:
        path.write_text(text.rstrip()+"\ntrial_substudy: trial_v1\n" if "docs_present:" not in text else
                        text.replace("- docs/evaluation_contract.json", "- docs/evaluation_contract.json\n- docs/trial_plan.md")
                        .rstrip()+"\ntrial_substudy: trial_v1\n")
