"""Pre-generation checks only. No simulations or clinical data are generated."""

import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from scipy.stats import binom, fisher_exact, hypergeom, norm


def null_probability(n, comparisons):
    # Under identical response probabilities, condition on a common reference.
    # Independent test arms then give a product of conditional non-rejection risks.
    counts = np.arange(n + 1)
    mass = binom.pmf(counts, n, .5)
    alpha = .05 / comparisons
    any_reject = marginal = 0.
    for control, weight in enumerate(mass):
        p = hypergeom.sf(counts-1, 2*n, counts+control, n)
        significant = counts[p <= alpha]
        if not len(significant):
            continue
        boundary = int(significant[0])
        assert np.array_equal(significant, counts[boundary:])
        for k in (boundary-1, boundary):
            alt = fisher_exact([[k, n-k], [control, n-control]], alternative="greater").pvalue
            assert (alt <= alpha) == (k == boundary)
        reject = binom.sf(boundary-1, n, .5)
        any_reject += weight * (1 - (1-reject)**comparisons)
        marginal += weight * reject
    assert 0 < marginal <= alpha and marginal <= any_reject + 1e-12 <= .05
    return dict(arm_size=n, comparisons=comparisons,
                marginal=float(marginal), family=float(any_reject))


def joint(x):
    def probability(u, r, t):
        p = expit(-.15 + 1.45*x + .55*u)
        q = expit(-2.30 + .85*x + .65*u)
        return (p if r else 1-p) * (q if t else 1-q) * norm.pdf(u)

    cells = [quad(probability, -np.inf, np.inf, args=(r, t), epsabs=1e-12)[0]
             for r in (0, 1) for t in (0, 1)]
    assert min(cells) > 0 and abs(sum(cells)-1) < 1e-10
    # The shared random effect induces marginal dependence.
    assert cells[3] > (cells[2] + cells[3]) * (cells[1] + cells[3])
    return dict(log_exposure=x, cells_00_01_10_11=cells)


def dependence(probabilities, per_level=12000):
    # Fixed theoretical margins prevent pooling across exposure levels.
    effects, linked, independent = [], [], []
    r = np.array([0, 0, 1, 1])
    t = np.array([0, 1, 0, 1])
    for row in probabilities:
        cells = np.array(row["cells_00_01_10_11"])
        p, q = cells @ r, cells @ t
        score = (r-p) * (t-q)
        effect = cells @ score
        effects.append(effect)
        linked.append(cells @ (score-effect)**2)
        independent.append(p*(1-p)*q*(1-q))
    n = per_level * len(probabilities)
    center = float(np.mean(effects))
    se = math.sqrt(np.mean(linked)/n)
    null_se = math.sqrt(np.mean(independent)/n)
    # Require disjoint four-standard-error bands before generating either panel.
    assert center - 4*se > 4*null_se
    return dict(per_level=per_level, expected=center, linked_se=se, independent_se=null_se,
                lower=center-4*se, upper=center+4*se,
                max_independent_cell_shift=float(max(effects)))


if __name__ == "__main__":
    probabilities = [joint(x) for x in range(-2, 3)]
    print(json.dumps(dict(null_199=null_probability(120, 2), null_200=null_probability(150, 1),
                          max_single_mcse=math.sqrt(.25/20000),
                          comparison_z=float(norm.ppf(1-.01/256)), dependence=dependence(probabilities),
                          outcome_design=probabilities),
                     indent=2, allow_nan=False))
