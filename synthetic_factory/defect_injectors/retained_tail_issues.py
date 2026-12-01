"""Plant unresolved sample and assay problems without removing the observed records."""

import numpy as np
import pandas as pd

from synthetic_factory.tail_review import _quantifiable_pk

RAW_COLUMNS = {
    "Subj_Identifier": "USUBJID", "Numeric_ID": "ID", "Period_Num": "PERIOD",
    "Nom_Hr": "NOMTIME", "Act_Time_hr": "TIME", "Ev_Flag": "EVID",
    "LLOQ_Flag_Raw": "BLOQ", "CONC_ng_mL": "DV",
}


def inject_retained_tail_issues(data, *, tier, seed, lloq, reconciliation_manifest):
    """Return the same rows plus private provenance for observation-layer changes."""
    rng = np.random.default_rng(seed + 527)
    raw = tier == "C"
    out = data.copy()
    pk = _quantifiable_pk(data.rename(columns=RAW_COLUMNS) if raw else data)
    excluded = {f["usubjid"] for f in reconciliation_manifest}
    pk = pk.loc[~pk["USUBJID"].isin(excluded)].sort_values(["USUBJID", "PERIOD", "NOMTIME", "TIME"])
    if pk.empty:
        return out, []

    keys = ["USUBJID", "PERIOD"]
    group = pk.groupby(keys, sort=False)
    pk["peak"] = group["DV"].transform("max")
    pk["peak_clock"] = pk["TIME"].where(pk["DV"].eq(pk["peak"])).groupby(
        [pk["USUBJID"], pk["PERIOD"]], sort=False
    ).transform("min")
    pk["prior"] = group["DV"].shift()
    pk["prior_clock"] = group["TIME"].shift()
    pk["prior_row"] = pd.Series(pk.index, index=pk.index, dtype="int64").groupby(
        [pk["USUBJID"], pk["PERIOD"]], sort=False
    ).shift()
    # Away from the absorption window and the original fixed mix-up sample.
    long_window = data["Nom_Hr" if raw else "NOMTIME"].max() > 100
    late = 168 if long_window else 6
    eligible = pk.loc[
        pk["NOMTIME"].gt(late) & pk["prior_clock"].gt(pk["peak_clock"])
        & pk["TIME"].gt(pk["prior_clock"]) & pk["DV"].lt(.9 * pk["prior"])
        & (1.53 * pk["prior"]).lt(.92 * pk["peak"])
        & pk["prior"].add(np.maximum(lloq, .02 * pk["peak"])).lt(.92 * pk["peak"])
    ]
    if raw and long_window and pk["PERIOD"].gt(1).any():
        # The original 168 h mix-up check uses the same first-period tail
        # samples as interpolation anchors. Preserve that reconciliation
        # exercise and place the new unresolved issues in subsequent cycles.
        eligible = eligible.loc[eligible["PERIOD"].gt(1)]
    if eligible.empty:
        return out, []

    study_fraction = rng.uniform(.095, .19) if raw else rng.uniform(.035, .075)
    cohort = eligible["USUBJID"].unique()
    n = min(len(cohort), max(1, round(study_fraction * data["Subj_Identifier" if raw else "USUBJID"].nunique())))
    chosen = rng.choice(cohort, n, replace=False)
    dv_col = "CONC_ng_mL" if raw else "DV"
    time_col = "Act_Time_hr" if raw else "TIME"
    records = []
    for _, candidates in eligible.loc[eligible["USUBJID"].isin(chosen)].groupby("USUBJID", sort=True):
        # Bias toward the first period while allowing faults in later cycles.
        first_period = candidates.loc[candidates["PERIOD"] == 1]
        if not first_period.empty and rng.random() < .7:
            candidates = first_period
        row = candidates.iloc[int(rng.integers(len(candidates)))]
        row_id, prior_id = int(row.name), int(row["prior_row"])
        prior = pk.loc[prior_id]
        original = float(row["DV"])
        previous = float(prior["DV"])
        peak = float(row["peak"])
        affected = [row_id]
        changed_columns = [dv_col]
        error = rng.choice(
            ["ASSAY_TAIL_BIAS", "TIMESTAMP_TRANSPOSED", "ASSAY_RUN_DRIFT"],
            p=[.5, .22, .28] if raw else [.72, .25, .03],
        )
        # The earlier sample must also be a terminal observation to transpose its clock.
        if error == "TIMESTAMP_TRANSPOSED" and float(prior["NOMTIME"]) > late:
            out.loc[[prior_id, row_id], time_col] = [float(row["TIME"]), float(prior["TIME"])]
            affected.insert(0, prior_id)
            changed_columns = [time_col]
        else:
            if error == "TIMESTAMP_TRANSPOSED":
                error = "ASSAY_TAIL_BIAS"
            ratio = rng.uniform(1.50, 2.38) if raw else rng.uniform(1.30, 1.80)
            value = min(.955 * peak, max(previous * ratio, previous + 1.08 * max(lloq, .02 * peak)))
            value = round(max(value, original), 3)
            out.at[row_id, dv_col] = f"{value:.3f}" if raw else value
            if error == "ASSAY_RUN_DRIFT":
                later = pk.loc[
                    pk["USUBJID"].eq(row["USUBJID"]) & pk["PERIOD"].eq(row["PERIOD"])
                    & pk["NOMTIME"].gt(row["NOMTIME"]) & pk["DV"].lt(value)
                ].head(int(rng.integers(1, 4)))
                # An affected assay run can show a ramp or a step followed by partial recovery.
                for k, (next_id, next_row) in enumerate(later.iterrows()):
                    next_ratio = rng.uniform(1.06, 1.53) if k == 0 else rng.uniform(.78, 1.22)
                    value = round(min(.98 * peak, max(float(next_row["DV"]) * 1.05, value * next_ratio)), 3)
                    out.at[next_id, dv_col] = f"{value:.3f}" if raw else value
                    affected.append(int(next_id))
                if len(affected) == 1:
                    error = "ASSAY_TAIL_BIAS"

        records.append({
            "usubjid": str(row["USUBJID"]), "period": int(row["PERIOD"]), "cause": str(error),
            "disposition": "retain_as_reported_unresolved",
            "affected_samples": [
                {
                    "nominal_h": float(pk.at[i, "NOMTIME"]),
                    "before": {c: float(data.at[i, c]) for c in changed_columns},
                    "reported": {c: float(out.at[i, c]) for c in changed_columns},
                }
                for i in affected
            ],
        })
    return out, records
