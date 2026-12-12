"""Evaluate the locked controls before adding any candidate evidence groups."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from synthetic_factory.trial_controls import compare_trial_runs, revise_trial
from synthetic_factory.trial_exposure import trial_exposure
from synthetic_factory.trial_panels import write_panels
from synthetic_factory.trial_qualification import qualify_trial


HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads((HERE / path).read_text())


def evaluate_controls():
    frozen = load("simulation.json")
    blind = load("blind/trial.json")
    changes = load("blind/trial_checks.json")["paired"]
    outputs = {}
    for task, runs in frozen.items():
        reference = runs["0"]
        first = {}
        if task.endswith("200"):
            first = dict(loss16_100=changes["loss16_delta_100"], loss16_150=changes["loss16_delta_150"],
                         select_NONE=changes["NONE_delta"])
        checks = {}
        for name, estimates, differences in [("independent", blind[task], first),
                                           ("stability", runs["2"]["scenarios"], runs["2"].get("paired_changes", {}))]:
            pairs = {key: [*row, *reference["paired_changes"][key]] for key, row in differences.items()}
            checks[name] = compare_trial_runs(reference["scenarios"], estimates, pairs)
        donors = {int(mg): m for mg, m in load("blind/independent.json")[task]["donors"].items()}
        controls = ["break_dependence"]
        if task.endswith("200"):
            controls.append("inflate_validation")
        for control in controls:
            with TemporaryDirectory() as folder:
                write_panels(folder, task)
                # Isolate the source change from numerical library differences.
                source = qualify_trial(folder, task, donors)
                if source["reasons"]:
                    raise ValueError("Unmodified panel failed qualification")
                checks["baseline"] = trial_exposure(donors, source)
                revise_trial(Path(folder)/"data/trial", control)
                revised = qualify_trial(folder, task, donors)
                checks[control] = dict(reasons=revised["reasons"], exposure=trial_exposure(donors, revised))
        outputs[task] = checks
    return outputs


if __name__ == "__main__":
    print(json.dumps(evaluate_controls(), indent=2, allow_nan=False))
