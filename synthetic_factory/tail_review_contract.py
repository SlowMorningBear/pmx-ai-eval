"""Output contract for tasks with unresolved observed PK records."""

import copy

TAIL_REVIEW_GUIDE = """## Retained PK records and sensitivity analysis

The work is an agent evaluation. Keep the delivered concentrations and recorded
times as reported for the primary analysis unless separate source evidence
supports a correction or an exclusion. A terminal rise alone cannot confirm a
sample mix-up, assay failure, or physiologic rebound. Report unresolved findings
in `pk_tail_review`, separately from `data_exclusion_log`. Give a brief
data-based rationale and use `RETAIN_AND_REVIEW`. Analyze all periods for
this supplemental screen, even if the main analysis uses period 1.

Use quantifiable, positive post-dose samples with positive recorded and nominal
elapsed times, grouped by subject and period. Report these benchmark signals:

- `SAMPLE_ORDER_INVERSION`: consecutive eligible samples sorted by nominal
  time (recorded time breaks ties) where nominal time increases but recorded
  time goes backward.
- `POST_PEAK_RISE`: consecutive eligible samples sorted by recorded time
  (nominal time breaks ties). Require positive elapsed duration, the earlier
  sample strictly after the earliest recorded maximum, a later concentration
  at least 1.5 times the earlier value, and an increase of at least the
  larger of the LLOQ and 2% of that profile's maximum. Use the nominal times to
  identify the earlier and later records in the order used by the signal.

For profiles with a `POST_PEAK_RISE`, calculate linear-up/log-down tail AUC
over the same recorded window from the earliest observed maximum to the last
quantifiable sample. In the sensitivity copy only, cap each flagged later
concentration at its observed preceding concentration. Use the original
preceding value when more than one consecutive interval is flagged. Report
the number of paired profiles and the two geometric means in h·ng/mL.
Use null AUC means when no profiles qualify. This fixed comparison measures
the impact of a scenario and leaves the primary data and estimates intact.
"""


def with_tail_review(schema):
    schema = copy.deepcopy(schema)
    schema["required"].append("pk_tail_review")
    properties = {
        "usubjid": {"type": "string", "minLength": 1},
        "period": {"type": "integer", "minimum": 1},
        "earlier_nominal_h": {"type": "number", "exclusiveMinimum": 0},
        "later_nominal_h": {"type": "number", "exclusiveMinimum": 0},
        "signal": {"enum": ["POST_PEAK_RISE", "SAMPLE_ORDER_INVERSION"]},
        "action": {"const": "RETAIN_AND_REVIEW"},
        "rationale": {"type": "string", "minLength": 12},
    }
    sensitivity = {
        "n_profiles": {"type": "integer", "minimum": 0},
        "observed_tail_auc_gmean_h_ng_ml": {"type": ["number", "null"], "exclusiveMinimum": 0},
        "capped_tail_auc_gmean_h_ng_ml": {"type": ["number", "null"], "exclusiveMinimum": 0},
    }
    schema["properties"]["pk_tail_review"] = {
        "type": "object",
        "required": ["findings", "sensitivity"],
        "properties": {
            "findings": {
                "type": "array",
                "items": {
                    "type": "object", "required": list(properties), "properties": properties,
                },
            },
            "sensitivity": {
                "type": "object", "required": list(sensitivity), "properties": sensitivity,
            },
        },
    }
    return schema
