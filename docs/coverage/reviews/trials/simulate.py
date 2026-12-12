"""Run the staged simulation and archive author and second-seed results."""

import argparse
import json
from pathlib import Path

from qualify import donors
from synthetic_factory.trial_qualification import qualify_trial
from synthetic_factory.trial_simulation import simulate_trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    results = {}
    for name in ["d8_tierc_199", "d8_tierc_200"]:
        population = donors(name)
        qualification = qualify_trial(args.inputs/name, name, population)
        results[name] = {str(seed): simulate_trials(name, population, qualification, seed)
                         for seed in (0, 2)}
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
