"""Public schema, weights and orthogonal event-trace scoring for 088."""


def landmark_sections():
    text = {"type": "string"}
    count = {"type": "integer", "minimum": 0}
    optional = {"type": ["integer", "null"], "minimum": 0}
    real = {"type": ["number", "null"]}

    def section(keys, dimension, weight, fields, instructions, **rules):
        tol = {k: 1e-6 for k, value in fields.items() if value is real}
        return dict(keys=keys.split(), properties=fields, dimension=dimension, weight=weight,
                    instructions=instructions, relative_tolerance=tol, absolute_tolerance=tol, **rules)

    sections = {
        "landmark_history": section("subject", "calculation", 2,
            dict(subject=text, assigned_mg=count, treated_days=count, actual_mg_14=real,
                 actual_mg_total=real, modified_days=count, first_modified_day=optional,
                 auc14=real, log2_auc=real),
            "Audit all treated days. Limit the exposure predictor to days 1 to 14."),
        "landmark_arms": section("endpoint assigned_mg", "diagnostics", 2,
            dict(endpoint=text, assigned_mg=count, assigned=count, eligible=count, observed=count,
                 positives=count, missing=count, lower=real, upper=real),
            "Summarize assigned arms and bound the eligible proportion using all missing outcomes."),
    }
    for endpoint in ("response", "safety"):
        name = "landmark_"+endpoint
        fields = dict(subject=text, status=text, outcome={"type": ["integer", "null"], "enum": [0, 1, None]})
        if endpoint == "safety":
            fields.update(first_event_id={"type": ["string", "null"]}, first_event_day=optional)
        sections[name] = section("subject", "analysis_population", 1, fields,
            "Apply docs/landmark_plan.md. Require exact status and outcome for each subject. "
            "Safety event ID and day have separate per-subject diagnostic credit of weight 1.", exact=True)
        sections[name+"_model"] = section("endpoint", "calculation", 2,
            dict(endpoint=text, n=count, positives=count, status=text, scope=text, intercept=real, beta=real,
                 severity_beta=real, se=real, odds_ratio=real, lower=real, upper=real),
            "Fit the complete-case association in docs/landmark_plan.md. Require this endpoint's population.",
            depends_on=name)
    return sections


def split_event_credit(truth, solution):
    groups = truth["evidence_rubric"]["groups"]
    group = next(g for g in groups if g["id"] == "landmark_safety")
    rows = solution["benchmark_evidence"]["landmark_safety"]
    group.pop("reference_rows", None)
    group["rows"] = [{k: r[k] for k in ("subject", "status", "outcome")} for r in rows]
    trace = {**group, "id": "landmark_event_trace", "dimension": "diagnostics", "exact": False,
             "rows": [{k: r[k] for k in ("subject", "first_event_id", "first_event_day")} for r in rows]}
    groups[:] = [g for g in groups if g["id"] != trace["id"]] + [trace]
