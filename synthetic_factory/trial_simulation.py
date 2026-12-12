"""Prospective first-window trial selection exercises for D8, simulation only."""

import hashlib
import math

import numpy as np
from scipy.special import expit
from scipy.stats import hypergeom


def trial_rng(task, purpose, replicate):
    key = f"trial_v1/{task}/{purpose}/{replicate}".encode("utf-8")
    return np.random.Generator(np.random.PCG64(int.from_bytes(hashlib.sha256(key).digest()[:8], "big")))


def rejection_table(n, arms):
    reference = np.arange(n+1)[:, None]
    challenger = np.arange(n+1)[None, :]
    return hypergeom.sf(challenger-1, 2*n, reference+challenger, n) <= .05/(arms-1)


def select_trial(response, toxicity, n, significant):
    """Return 0-based arm or number of arms for NONE, using integer thresholds."""
    arms = response.shape[1]
    qualifies = (5*response >= 2*n) & (4*toxicity <= n)
    selected = np.where(qualifies[:, 0], 0, arms)
    for index in range(arms-1, 0, -1):
        ref, test = response[:, 0], response[:, index]
        better = significant[ref, test] & (10*(test-ref) >= n)
        selected[qualifies[:, index] & better] = index
    return selected


def trial_estimates(metrics):
    estimates = {}
    for name, batches in metrics.items():
        values = np.concatenate(batches)
        p = float(values.mean())
        if name.startswith(("select_", "latent_")):
            se = math.sqrt(p*(1-p)/len(values))
        else:
            se = float(values.std(ddof=1)/math.sqrt(len(values)))
        estimates[name] = [p, se]
    return estimates


def simulate_trials(task, donors, qualified, replicate, trials=20000, batch=250):
    """Simulate all randomized participants. Leave qualified exposure evidence intact."""
    if task not in ("d8_tierc_199", "d8_tierc_200"):
        raise ValueError(task)
    if qualified["reasons"]:
        return {"scenarios": None, "reasons": qualified["reasons"]}
    oral = task == "d8_tierc_200"
    if oral:
        bridge = qualified["bridge"]
        common = np.array([donors[100][key] for key in bridge["kept"]])
        arms, pools, n, target = [100, 150], [common, common], 150, 12000
    else:
        arms, n, target = [160, 240, 360], 120, 8400000
        pools = [np.array([donors[mg][key] for key in sorted(donors[mg])]) for mg in arms]
    width = len(arms)
    reject = rejection_table(n, width)
    labels = [*arms, "NONE"]
    null = trial_rng(task, "null", replicate).binomial(n, .5, size=(trials, width))
    positive = reject[null[:, :1], null[:, 1:]].any(axis=1)
    scenarios = {"null": trial_estimates({"any_reject": [positive]})}
    changes = []
    for purpose in ("fixed", "uncertain"):
        uncertain = purpose == "uncertain"
        rng = trial_rng(task, purpose, replicate)
        modes = [purpose, "stress"] if oral and uncertain else [purpose]
        results = {key: {} for key in modes}
        for offset in range(0, trials, batch):
            size = min(batch, trials-offset)
            shape = (size, width, n)
            shifts = rng.standard_normal((2, size, 1, 1)) if uncertain else np.zeros((2, 1, 1, 1))
            # A random permutation of participant identities fills the balanced arm slots.
            allocation = rng.permuted(np.broadcast_to(np.arange(width*n), (size, width*n)), axis=1)
            u = np.take_along_axis(rng.normal(size=allocation.shape), allocation, axis=1).reshape(shape)
            auc = np.stack([rng.choice(pool, (size, n)) for pool in pools], axis=1)
            if oral:
                slope = bridge["slope"]
                if uncertain:
                    slope = rng.normal(slope, bridge["slope_se"], (size, 1))
                auc[:, 1] *= np.exp(slope*math.log(1.5) + rng.normal(0., bridge["residual_sd"], (size, n)))
                missed = rng.random(shape) < .05
                auc[missed] = 0
            x = np.log(np.maximum(auc/target, math.exp(-2))).clip(-2, 2)
            response = rng.random(shape) < expit(-.15 + .15*shifts[0] + 1.45*x + .55*u)
            toxicity = rng.random(shape) < expit(-2.30 + .12*shifts[1] + .85*x + .65*u)
            if oral:
                response[missed] = False
                toxicity[missed] = False
                latent = select_trial(response.sum(2), toxicity.sum(2), n, reject)
                loss_logit = -3.6 + .8*toxicity - .4*response + .35*u
                draw8, draw16 = rng.random((2, *shape))
            for mode in modes:
                values = results[mode]

                def add(name, v):
                    values.setdefault(name, []).append(v)

                if oral:
                    base = loss_logit + (1.4 if mode == "stress" else 0)
                    lost8 = draw8 < expit(base)
                    lost16 = lost8 | (draw16 < expit(base+.4))
                    success = response & ~lost16
                    harm = toxicity | lost16
                    if mode == "uncertain":
                        prior = lost8, lost16, success, harm
                    if mode == "stress":
                        if (np.any(prior[0] & ~lost8) or np.any(prior[1] & ~lost16)
                                or np.any(success & ~prior[2]) or np.any(prior[3] & ~harm)):
                            raise ValueError("Paired dropout invariant failed")
                        changes.append(lost16.mean(2) - prior[1].mean(2))
                    for i, dose in enumerate(arms):
                        for label, source in [("missed", missed), ("loss8", lost8), ("loss16", lost16)]:
                            add(f"{label}_{dose}", source[:, i].mean(1))
                    for i, label in enumerate(labels):
                        add(f"latent_{label}", latent == i)
                else:
                    success, harm = response, toxicity
                r, t = success.sum(2), harm.sum(2)
                selected = select_trial(r, t, n, reject)
                if mode == "uncertain" and oral:
                    base_none = selected == width
                if mode == "stress":
                    changes[-1] = np.column_stack((changes[-1], (selected == width).astype(int)-base_none))
                for i, dose in enumerate(arms):
                    add(f"response_{dose}", r[:, i]/n)
                    add(f"toxicity_{dose}", t[:, i]/n)
                for i, label in enumerate(labels):
                    add(f"select_{label}", selected == i)
        for mode, data in results.items():
            scenarios[mode] = trial_estimates(data)
    result = {"scenarios": scenarios, "reasons": []}
    if oral:
        deltas = np.concatenate(changes)
        means = deltas.mean(0)
        se = deltas.std(0, ddof=1)/math.sqrt(trials)
        if np.any(means[:2] <= 3*se[:2]):
            raise ValueError("Insufficient dropout control response")
        result["paired_changes"] = {key: [float(m), float(s)] for key, m, s in
                                    zip(["loss16_100", "loss16_150", "select_NONE"], means, se)}
    return result
