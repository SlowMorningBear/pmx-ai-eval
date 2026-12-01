"""Prespecified administration and cohort rules for synthetic PK studies."""

import numpy as np


def actual_dose_matrix(planned_mg, periods, tier, seed):
    """Plan dose deviations before simulation, separately from analytical faults."""
    planned = np.asarray(planned_mg, dtype=float)
    amounts = np.broadcast_to(planned[:, None], (len(planned), periods)).copy()
    if tier in {"B", "C"}:
        rng = np.random.default_rng(seed + 31027)
        fraction = rng.uniform(.035, .08) if tier == "B" else rng.uniform(.065, .12)
        subjects = rng.choice(len(planned), size=max(1, round(len(planned) * fraction)), replace=False)
        occasions = rng.integers(0, periods, len(subjects))
        amounts[subjects, occasions] *= rng.choice([.5, .65, .8], len(subjects), p=[.5, .35, .15])
    return np.round(amounts, 3)


def dose_assignment(n, doses, seed):
    """Randomize balanced synthetic arms and distribute PK sampling across them."""
    rng = np.random.default_rng(seed + 9163)
    return rng.permutation(np.resize(np.asarray(doses, dtype=float), n))


def cohort_assignment(n, randomized, optional_lead_in, seed):
    """Reserve a separate exploratory cohort before data generation."""
    label = "RANDOMIZED" if randomized else "PK_COHORT"
    cohorts = np.full(n, label, dtype=object)
    if optional_lead_in:
        rng = np.random.default_rng(seed + 1191)
        selected = rng.choice(n, size=max(2, round(n * .08)), replace=False)
        cohorts[selected] = "EXPLORATORY_LEAD_IN"
    return cohorts
