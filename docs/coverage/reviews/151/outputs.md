
## Required evidence

Use full precision. Each list below is one benchmark_evidence array, with one row per stated key. Report both cohorts and both assigned routes, even if the bridge is absent. Numerical estimates without support are null. Use proportions from zero to one, and absolute differences in percent.

* route_samples per record. Include subject, corrected clock_h, native (converted µg/mL before bridge, null if BLQ even for anchor), action and revision (latest authorized date or null). Use REJECT for a confirmed rejection, otherwise NO_DOSE or OUTSIDE for ineligible cycle-2 predose (in that order), then BLQ or QUANTIFIED. Keep measured concentrations in the audit even for rejected rows.
* route_profiles per subject. Include cohort, route, full (boolean for full matching first dose), auc, cmax, tmax, predose2, auc_eligible and peak_eligible (booleans indicating primary contrast population before checking bridge).
* route_summary per cohort and route. Include assigned, fully_dosed, n_auc, gm_auc, n_cmax, gm_cmax, median_tmax, late (Tmax > 168), n_predose2 and gm_predose2.
* route_bridge one row keyed by analyte ANTIBODY. Include status, pairs, passing, low_pass, mid_pass, high_pass (counts), factor and max_pct. Suppressed pass counts are zero.
* route_compare per endpoint auc or cmax. Include n_iv, n_sc, status (NO_BRIDGE before INSUFFICIENT, else ESTIMATED), ratio, lower, upper, df and absolute_f (IDENTIFIED or NOT_IDENTIFIED). Use the design to decide whether absolute F can be estimated.
* route_ada per record. Include subject, visit and status following the timing rules.
* route_risk per cohort, route and visit (W3, W6, W12, ANY). Include baseline_pos, baseline_unknown, eligible, valid, positives, unknown, observed, lower and upper. Baseline counts refer to all assigned participants.
