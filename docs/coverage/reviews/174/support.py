"""Reconstruct the published 174 aggregate support using public source ledgers."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median


def support(task):
    plan = json.loads((task/"docs/analysis_plan.json").read_text())
    scope = plan["diagnostic"]
    period = scope["period"]

    def read(name):
        with (task/name).open(newline="") as stream:
            yield from csv.DictReader(stream)

    doses = defaultdict(list)
    for row in read("data/administration.csv"):
        if int(row["PERIOD"]) == period:
            doses[row["USUBJID"]].append(float(row["ADMINISTERED_DOSE_MG"]))
    excluded = {(row["USUBJID"], float(row["NOMTIME"])) for row in read("data/sample_adjudication.csv")
                if int(row["PERIOD"]) == period and row["DECISION"] == "EXCLUDE_SAMPLE"}
    low, high = scope["fit_weight_range_kg"]
    profiles = defaultdict(list)
    n = n_blq = discarded = 0
    for row in read(plan["primary_data"]):
        if int(row["Period_Num"]) != period or int(row["Ev_Flag"]) != 0:
            continue
        subject = row["Subj_Identifier"]
        clock, nominal = float(row["Act_Time_hr"]), float(row["Nom_Hr"])
        if min(clock, nominal) <= 0:
            continue
        if (subject, nominal) in excluded:
            discarded += 1
            continue
        blq = int(row["LLOQ_Flag_Raw"]) == 1
        n += 1
        n_blq += blq
        if doses[subject] != [scope["dose_mg"]] or not low <= float(row["BodyWt_kg"]) <= high:
            continue
        level = 0. if blq else float(row["CONC_ng_mL"])
        if blq or (math.isfinite(level) and level > 0):
            profiles[subject].append((nominal, clock, level, blq))
    sequence = sorted(profiles, key=lambda s: (sha256(s.encode()).digest(), s))
    partitions = {"HOLDOUT": sequence[:len(sequence)//4], "TRAIN": sequence[len(sequence)//4:]}
    result = dict(postdose=n, blq=n_blq, excluded=discarded,
                  administered_mg=dict(sorted(Counter(amounts[0] for amounts in doses.values()).items())))
    for label, subjects in partitions.items():
        bins = defaultdict(list)
        for subject in subjects:
            for nominal, clock, level, blq in profiles[subject]:
                bins[nominal].append((clock, level, blq))
        rows = []
        for nominal, values in sorted(bins.items()):
            clocks, levels, flags = zip(*values)
            censored = 2*sum(flags) >= len(values)
            rows.append(dict(nominal_time_h=nominal, recorded_time_h=median(clocks), n_observations=len(values),
                             censored=censored, quantified_median_ng_ml=None if censored else median(levels),
                             n_blq=sum(flags)))
        result[label] = dict(subjects=sorted(subjects), bins=rows,
                             observations=sum(map(len, bins.values())),
                             unique_subject_time_keys=len({(s, x[0]) for s in subjects for x in profiles[s]}))
    return result


def compare(task, result):
    solution = json.loads((task/"grader/gold_solution/solution.json").read_text())
    tables = solution["benchmark_evidence"]
    metrics = solution["metrics"]
    assert abs(result["blq"]/result["postdose"]*100-metrics["period1_postdose_blq_pct"]) < 1e-10
    assert len(tables["population"]) == len(result["TRAIN"]["subjects"])+len(result["HOLDOUT"]["subjects"])
    for label, name in [("TRAIN", "training"), ("HOLDOUT", "holdout")]:
        partition = result[label]
        assert partition["subjects"] == sorted(r["usubjid"] for r in tables["population"] if r["split"] == label)
        assert len(partition["subjects"]) == metrics[name+"_subject_count"]
        assert sum(r["censored"] for r in partition["bins"]) == metrics[name+"_censored_bin_count"]
        expected = sorted(tables[name+"_bins"], key=lambda r: r["nominal_time_h"])
        for row, other in zip(partition["bins"], expected, strict=True):
            for key, value in row.items():
                if key == "n_blq":
                    continue
                if isinstance(value, float):
                    assert abs(other[key]-value) < 1e-8
                else:
                    assert other[key] == value


if __name__ == "__main__":
    case = Path("tasks/d7_tierc_174")
    result = support(case)
    compare(case, result)
    print(json.dumps(result, indent=2, allow_nan=False))
