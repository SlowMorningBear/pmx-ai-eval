"""Frozen synthetic validation inputs for prospective trial exercises, generation only."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit


def stream(task, purpose):
    key = f"trial_v1/{task}/{purpose}/0".encode()
    seed = int.from_bytes(hashlib.sha256(key).digest()[:8], "big")
    return np.random.Generator(np.random.PCG64(seed))


def write_panels(root, task):
    if task not in ("d8_tierc_199", "d8_tierc_200"):
        raise ValueError(task)
    case = task[-3:]
    folder = Path(root) / "data/trial"
    folder.mkdir(parents=True, exist_ok=True)
    target = 8400000 if case == "199" else 12000
    rng = stream(task, "outcome")
    x = np.repeat(np.arange(-2, 3), 12000)
    latent = rng.normal(size=len(x))
    response = rng.random(len(x)) < expit(-.15 + 1.45*x + .55*latent)
    toxicity = rng.random(len(x)) < expit(-2.30 + .85*x + .65*latent)
    outcome = pd.DataFrame(dict(panel=f"OUT-{case}", task=task,
                                subject=[f"V{case}-{i:05d}" for i in range(len(x))],
                                auc_h_ng_ml=target*np.exp(x), response=response.astype(int),
                                toxicity=toxicity.astype(int)))
    csv = outcome.to_csv(index=False, float_format="%.8f", lineterminator="\n")
    (folder / "outcomes.csv.gz").write_bytes(gzip.compress(csv.encode(), mtime=0))
    if case == "199":
        return
    rng = stream(task, "bridge")
    dose = np.repeat([75, 125, 150], [120, 120, 160])
    ref = rng.lognormal(np.log(16000), .48, len(dose))
    test = ref * (dose/100)**1.20 * np.exp(rng.normal(0., .15, len(dose)))
    sequences = np.concatenate([rng.permutation(["RT", "TR"] * k) for k in (60, 60, 80)])
    bridge = pd.DataFrame(dict(subject=[f"B200-{i:03d}" for i in range(len(dose))],
                               split=np.where(dose == 150, "validation", "calibration"),
                               sequence=sequences, ref_mg=100, test_mg=dose,
                               ref_auc_h_ng_ml=ref, test_auc_h_ng_ml=test))
    bridge.to_csv(folder / "crossover.csv", index=False, float_format="%.8f", lineterminator="\n")
    source = dict(task=task, analyte="same_synthetic_parent", formulation="same_oral",
                  assay="plasma_ng_ml", lloq_ng_ml=.5, auc_unit="h*ng/mL",
                  window_h=[0, 24], integration="actual_linear_up_log_down",
                  complete_windows=True, full_washout=True, adjudication="same_as_primary")
    (folder / "crossover_source.json").write_text(json.dumps(source, indent=2)+"\n", encoding="utf-8")
