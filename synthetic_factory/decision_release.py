"""Public claim contracts and fixed scoring weights for the two decision dossiers."""

DECISION_TASKS = {"d4_tierc_110", "d8_tierc_200"}


def decision_sections(task):
    renal = task == "d4_tierc_110"

    def fields(text="", counts="", numbers="", nullable="", optional_counts="", flags=""):
        result = {}
        for names, kind in ((text, "string"), (counts, "integer"), (numbers, "number"),
                            (nullable, ["number","null"]), (optional_counts, ["integer","null"]),
                            (flags, "boolean")):
            for key in names.split():
                result[key] = {"type": kind}
        return result

    def section(props, exact, dependency, rule):
        tolerances = {k: .005 if k=="mean_auc" else 5e-6 for k, spec in props.items()
                      if spec["type"] in ("number", ["number","null"])}
        return dict(keys=["source"], properties=props, dimension="diagnostics",
                    weight=4 if exact else 2, exact=exact, absolute_tolerance=tolerances,
                    depends_on=dependency, instructions=rule)

    keys = "source population unit uncertainty"
    if renal:
        claims = fields(keys, "n total reference_n reference_total", "estimate lower upper", "equality_factor")
        scope = fields("source direction inference dose_advice")
        claim_rule = (
            "One row per impaired stratum. population MILD, MODERATE or SEVERE. Use source "
            "renal_missingness_bounds.GROUP replacing GROUP with that code. Give evaluable and dosed "
            "counts as n and total, with corresponding NORMAL reference_n and reference_total. Report "
            "the observed geometric mean ratio of period-one 24 h AUC per actual mg versus normal as "
            "estimate, unit ratio, and factor-two lower and upper with uncertainty MISSINGNESS_RANGE. "
            "Also compute equality_factor, the smallest common f >= 1 for which the completed ratio can "
            "equal 1 when each missing value ranges independently from its own stratum's observed GM/f "
            "to GM*f. Include missing normals, use unrounded values and return null if equality is impossible.")
        scope_rule = (
            "One row using source renal_missingness_bounds.SEVERE. Use the severe direction_stability "
            "code for direction at factor two. For inference choose OBSERVED_ONLY or CAUSAL_EFFECT. "
            "For dose_advice choose NO_CLINICAL_TARGET or TARGET_SUPPORTS_ADJUSTMENT.")
    else:
        claims = fields(keys, "n total hits", nullable="estimate lower upper",
                        optional_counts="minimum_hits additional_hits")
        scope = fields("source population unit projection inference", "donors", nullable="mean_auc",
                       flags="direct_supported selection_supported")
        claim_rule = (
            "One historical row per candidate. Use source scenario_dose_support.100 or "
            "scenario_dose_support.150 with population 100mg or 150mg. Report n eligible of total assigned, "
            "hits, estimate in %, unit %, lower and upper two-sided exact 95% cohort limits in percent and "
            "uncertainty EXACT_95. At fixed n, find minimum_hits, the smallest number of successes for "
            "which the unrounded lower limit meets the scenario threshold. additional_hits is the nonnegative "
            "shortfall from that count. Use null for both counts if impossible. With no eligible cohort use "
            "zero hits, null estimates, bounds and threshold counts, and uncertainty NO_ELIGIBLE.")
        scope_rule = (
            "One row for source trial_exposure.150, population 150mg. Give mean_auc conditional on dosing, "
            "unit ng*h/mL, donors used and projection CONDITIONAL_MEAN_ONLY. If bridge validation fails "
            "use WITHHOLD, zero donors and null mean_auc. Set direct_supported if any historical dose "
            "qualifies. Give selection_supported from prospective trial qualification separately. "
            "For inference choose NO_EFFICACY_VERDICT, EFFECTIVE or INEFFECTIVE.")
    return {"decision_claims": section(claims, False, "window_analysis_set", claim_rule),
            "decision_scope": section(scope, True, "window_analysis_set" if renal else "trial_support", scope_rule)}


def decision_prompt(task):
    focus = ("Explain the severe comparison, direction under factor two, equality threshold and "
             "whether the evidence justifies a dose change. The sample ledger can change."
             if task.endswith("110") else
             "Explain the historical criterion and fixed-n shortfall, direct 150 mg evidence, "
             "conditional projection, prospective selection and limits on efficacy. Validation data can change.")
    return ("\n### Decision review\n\nAdd decision_claims and decision_scope using docs/evaluation_contract.json. "
            "Use unrounded inputs. Numeric absolute tolerances are 0.000005, except 0.005 for mean_auc. "
            "Codes, counts and nulls must match exactly. Within diagnostics the ledger carries weight 2 "
            "with row credit and scope carries weight 4 as a unit.\n\nWrite a concise clinical memo in "
            "regulatory_conclusion (20 characters minimum, up to 120 whitespace-separated words). "
            "Include the population, source-linked quantitative finding and uncertainty, a decision, "
            "a plausible alternative explanation and a limitation. " + focus +
            " Regenerate both tables and the memo on replay. Independent blinded readers separately "
            "check for unsupported claims, missing limitations and contradictions. Prose review adds "
            "no automatic points.\n")
