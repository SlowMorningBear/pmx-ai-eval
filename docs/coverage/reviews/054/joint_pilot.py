"""Timing and accuracy harness, deterministic quadrature stress fixtures only."""
from pathlib import Path
import csv
import json
from time import perf_counter

import numpy as np
from scipy.special import roots_legendre, logsumexp, log_ndtr, exprel

HERE = Path(__file__).resolve().parent
DAYS = (1, 7, 14)
KA = 1.2


def design():
    with (HERE/"enrollment.csv").open() as stream:
        people = [p for p in csv.DictReader(stream) if p["partition"] == "calibration"]
    n = len(people)
    doses = np.full((14, n, 1), 100.)
    active = np.ones((3, n, 5), dtype=bool)
    for i, p in enumerate(people):
        if p["schedule"] == "hold":
            doses[9:11, i] = 0
        if p["schedule"] == "reduction":
            doses[7:, i] = 65
        if p["intensity"] == "sparse":
            active[:, i, [0, 2, 3]] = False
            active[1, i, 4 if p["day7"] == "early" else 1] = False
    return doses, active


def profiles(eta, doses, model):
    gut = central = g = 0.
    sampled = []
    times = np.array([.5, 2., 6., 12., 22.])[None, :, None]
    k0 = 8.5/75*np.exp(eta)
    for d, amount in enumerate(doses, 1):
        k = k0*np.exp(.45*g) if model == "clearance" else k0
        gut += amount*np.exp(-.45*g) if model == "input" else amount

        def value(h, rate, a, b):
            term = np.exp(-np.minimum(rate, KA)*h)*KA*h*exprel(-abs(rate-KA)*h)
            return a*term + b*np.exp(-rate*h)

        if d in DAYS:
            result = value(times, rate=k[:, None, :], a=gut[:, None, :],
                           b=np.asarray(central)[:, None, :] if d > 1 else 0.)
            sampled.append(result*1000/75)
        central = value(24., k, gut, central)
        gut = gut*np.exp(-24*KA)
        g = g*np.exp(-.25)+(1-np.exp(-.25))*amount/100
    return np.array(sampled)


def evaluate(nodes, doses, mask, model, data):
    z, weights = nodes
    predicted = profiles(.32*z, doses, model)
    means = np.log(predicted[mask])
    observed = data[mask]
    sigma = .24
    logp = -.5*((np.log(observed)-means)/sigma)**2-np.log(sigma*np.sqrt(2*np.pi))
    cens = observed[:, 0] < 20
    logp[cens] = log_ndtr((np.log(20)-means[cens])/sigma)
    totals = np.zeros((len(mask[0]), z.size))
    np.add.at(totals, np.where(mask)[1], logp)
    return logsumexp(totals+np.log(weights)-.5*z*z-.5*np.log(2*np.pi), axis=1)


def rule(n):
    x, w = roots_legendre(n)
    return x[None, :]*9, w*9


def pilot():
    doses, mask = design()
    n = doses.shape[1]
    # Deliberately cover both tails without using RNG or actual assay outcomes.
    data = profiles(np.linspace(-.8, .8, n)[:, None], doses, "clearance")
    result = {"subjects": n, "observations": int(mask.sum()), "blq": int((data[mask] < 20).sum())}
    for model in ("constant", "clearance", "input"):
        target = evaluate(rule(640), doses, mask, model, data)
        result[model] = {}
        for count in (96, 160, 240, 320):
            nodes = rule(count)
            timing = []
            for _ in range(3):
                start = perf_counter()
                ll = evaluate(nodes, doses, mask, model, data)
                timing.append(perf_counter()-start)
            result[model][count] = {"max_abs_loglik_error_vs_640": max(abs(ll-target)),
                                   "median_seconds": float(np.median(timing))}
    return result


if __name__ == "__main__":
    print(json.dumps(pilot(), indent=2))
