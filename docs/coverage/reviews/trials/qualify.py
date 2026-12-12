"""Run the preflight against staged sources without touching any shipped task."""

import argparse
import json
from pathlib import Path

from observed import observed
from synthetic_factory.trial_qualification import qualify_trial


def donors(task):
    _, roster = observed(Path("tasks") / task)
    arm = roster[(roster.ANALYSIS_COHORT != "EXPLORATORY_LEAD_IN") & (roster.auc > 0)
                 & ((roster.ADMINISTERED_DOSE_MG-roster.PRESCRIBED_DOSE_MG).abs() <= .01)
                 & ((roster.PRESCRIBED_DOSE_MG-roster.level).abs() <= .01)]
    return {int(d): part.set_index("USUBJID").auc.to_dict() for d, part in arm.groupby("level")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs", type=Path)
    args = parser.parse_args()
    results = {}
    for task in ("d8_tierc_199", "d8_tierc_200"):
        results[task] = qualify_trial(args.inputs/task, task, donors(task))
    print(json.dumps(results, indent=2, allow_nan=False))
