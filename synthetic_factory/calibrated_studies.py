"""Prospective synthetic study designs and their public analysis settings."""

from __future__ import annotations

from dataclasses import fields
import numpy as np
import pandas as pd

from synthetic_factory.core_simulators.biologic_calibration import (
    biologic_design, draw_ada_onsets, draw_biologic_population, simulate_biologic,
)
from synthetic_factory.core_simulators.clinical_events import actual_dose_matrix, cohort_assignment, dose_assignment
from synthetic_factory.core_simulators.mechanistic_models import MECHANISMS
from synthetic_factory.core_simulators.multiphase_engine import generate_demographics, simulate_multiphase_vectorized


def _biologic_study(domain, arch, mechanism, indication, seed, study_id, tier):
    design = biologic_design(domain, mechanism, indication)
    rng = np.random.default_rng(seed)
    demo = generate_demographics(arch, rng, study_id)
    n = len(demo)
    demo["STUDYID"] = study_id
    if design.single_dose_only:
        n_periods = 1
    else:
        n_periods = arch.n_cycles
    flags = rng.permutation(n) < max(12, round(n * arch.rich_fraction))
    demo["PK_DENSITY"] = np.where(flags, "RICH", "SPARSE")
    arm_ids = dose_assignment(n, range(len(design.dose_levels)), seed).astype(int)
    level = np.asarray(design.dose_levels)[arm_ids]
    planned = np.round(design.planned_dose_mg(arm_ids, demo["WT"].to_numpy(float)), 3)
    doses = actual_dose_matrix(planned, n_periods, tier, seed)
    clocks = np.arange(n_periods) * design.interval_h
    demo["ANALYSIS_COHORT"] = cohort_assignment(n, True, tier in {"B", "C"}, seed)
    demo["ASSIGNED_DOSE_LEVEL"] = level
    demo["DOSE_BASIS"] = design.dose_basis
    pop = draw_biologic_population(design, demo["WT"].to_numpy(float), rng, heterogeneous_clinical_pk=tier == "C")
    onset = draw_ada_onsets(design, n, rng)
    blocks = []
    for selector, window in ((flags, design.rich_times_h), (~flags, design.sparse_times_h)):
        ids = np.flatnonzero(selector)
        if not len(ids):
            continue
        times = np.asarray(sorted({*window, min(336., design.interval_h)}))
        full_clock = (clocks[:, None] + times).reshape(-1)
        local_pop = type(pop)(*(getattr(pop, f.name)[ids] for f in fields(pop)))
        simulation = simulate_biologic(design, full_clock, clocks, doses[ids], local_pop, onset[ids])
        if np.max(np.abs(simulation.mass_balance_error_mg)) > 1e-5:
            raise ValueError("Mass balance failed for simulated biologic study")
        size = len(times)
        for i, clock in enumerate(clocks):
            dos = demo.iloc[ids].copy()
            dos["PERIOD"] = i + 1
            dos["SEQUENCE"] = "PARALLEL"
            dos["TRT"] = [f"ARM_{arm + 1}" for arm in arm_ids[ids]]
            dos["NOMTIME"] = 0.0
            dos["TIME"] = 0.0
            dos["DOSE_START_H"] = clock
            dos["PRESCRIBED_DOSE_MG"] = planned[ids]
            dos["AMT"] = doses[ids, i]
            dos["EVID"] = 1
            dos["MDV"] = 1
            dos["CMT"] = 1
            dos["DV"] = np.nan
            dos["BLOQ"] = 0
            dos["ADA_STATUS"] = (clock >= onset[ids]).astype(int)
            blocks.append(dos)
            observed = dos.iloc[np.repeat(np.arange(len(ids)), size)].copy()
            elapsed = np.tile(times, len(ids))
            observed["NOMTIME"] = elapsed
            observed["TIME"] = elapsed
            observed["AMT"] = 0.0
            observed["EVID"] = 0
            observed["CMT"] = 2
            clean = simulation.concentrations_ng_ml[:, i * size:(i + 1) * size].reshape(-1)
            y = np.maximum(0.0, clean * np.exp(rng.normal(0, .11, len(clean))))
            bloq = y < design.assay_lloq_ng_ml
            observed["DV"] = np.where(bloq, 0.0, np.round(y, 3))
            observed["MDV"] = observed["BLOQ"] = bloq.astype(int)
            observed["ADA_STATUS"] = simulation.ada_active[:, i * size:(i + 1) * size].reshape(-1).astype(int)
            blocks.append(observed)
    data = pd.concat(blocks).sort_values(["ID", "PERIOD", "NOMTIME", "EVID"], ascending=[True, True, True, False]).reset_index(drop=True)
    settings = {
        "dose_basis": design.dose_basis, "dose_levels": list(design.dose_levels),
        "route": design.route, "infusion_duration_h": design.infusion_duration_h,
        "occasion_spacing_h": design.interval_h, "regimen": "isolated_dose" if design.single_dose_only else "repeat_dose",
        "exposure_window_h": min(336.0, design.interval_h), "lloq_ng_ml": design.assay_lloq_ng_ml,
        "mechanism_scope": "two-compartment disposition with a lumped saturable clearance term when enabled",
        "dose_comparison": "RANDOMIZED_PARALLEL",
    }
    if domain == "D8":
        # Synthetic exercise thresholds are broad class-specific average
        # concentrations, deliberately distinct from product-specific targets.
        target_average = 70000 if design.dose_basis == "mg/kg" else 12000 if design.route == "SC" else 25000
        settings["scenario_override"] = {
            "candidate_doses_mg": list(design.dose_levels), "dose_basis": design.dose_basis,
            "exposure_window_h": settings["exposure_window_h"],
            "target_auc_h_ng_ml": target_average * settings["exposure_window_h"],
        }
    return data, settings


def _add_dynamic_pd(data, seed, mechanism):
    rng = np.random.default_rng(seed + 28)
    obs = data["EVID"].eq(0)
    idx = data.loc[obs, ["USUBJID", "PERIOD", "TIME", "_IPRED"]]
    values = pd.Series(np.nan, index=data.index, dtype=float)
    if mechanism == "pkpd_idr_hysteresis":
        for _, profile in idx.groupby(["USUBJID", "PERIOD"], sort=False):
            times = profile["TIME"].to_numpy(float)
            concentration = profile["_IPRED"].to_numpy(float)
            baseline = rng.uniform(88, 112)
            rate = rng.uniform(.11, .21)
            effect = baseline * (1 - .68 * concentration / (650 + concentration))
            state = np.full(len(times), baseline)
            for j in range(1, len(times)):
                w = np.exp(-rate * (times[j] - times[j - 1]))
                state[j] = state[j - 1] * w + (effect[j - 1] + effect[j]) * .5 * (1 - w)
            values.loc[profile.index] = state + rng.normal(0, 1.8, len(times))
    else:
        c = idx["_IPRED"].to_numpy(float)
        values.loc[idx.index] = 12 + 65 * c / (550 + c) + rng.normal(0, 1.5, len(c))
    data["PD_BIOMARKER"] = values.round(3)
    return data.drop(columns="_IPRED")


def generate_calibrated_study(domain, arch, mechanism, seed, study_id, local_idx, tier, indication):
    is_bio = domain == "D6" or (domain == "D8" and mechanism == "mab_tmdd_time_varying_cl")
    if is_bio:
        return _biologic_study(domain, arch, mechanism, indication, seed, study_id, tier)

    rng = np.random.default_rng(seed)
    mechanism_spec = MECHANISMS[mechanism]
    variability = float(rng.uniform(*mechanism_spec.iiv_cl_cv_range))
    # Generic single-dose clinical PK scale. Parameters are not copied from
    # any marketed molecule; class ranges are documented in the release.
    cl, volume, ka = rng.uniform(4.4, 7.5), rng.uniform(44, 65), rng.uniform(.95, 1.55)
    if mechanism == "2cpt_iv_infusion":
        cl, volume = rng.uniform(6.0, 11.5), rng.uniform(18.0, 38.0)
    if mechanism == "flip_flop_sr":
        cl, volume = rng.uniform(5.2, 8.2), rng.uniform(45.0, 67.0)
    renal = float(rng.uniform(.2, .82))
    organ = None
    if domain == "D4":
        organ = "pediatric" if arch.is_pediatric else "hepatic" if "hepatic" in indication.lower() or "cirrhosis" in indication.lower() else "renal"
    # Two separate crossover estimands. An IV DDI modifies clearance at a
    # fixed documented dose; oral BE varies formulation bioavailability.
    contrast = "PK_OCCASION"
    labels = ("REFERENCE", "TEST")
    rel_f, trt_cl = 1., 1.
    if arch.crossover:
        contrast = "DDI" if domain == "D5" and (local_idx % 2 == 1 or mechanism == "2cpt_iv_infusion") else "BE"
        if mechanism == "2cpt_iv_infusion":
            contrast = "DDI"
        if contrast == "DDI":
            labels = ("VICTIM_ALONE", "VICTIM_WITH_INHIBITOR")
            trt_cl = float(rng.uniform(.37, .74))
        else:
            labels = ("REFERENCE", "TEST")
            # Prespecify reduced-exposure and neutral formulation
            # scenarios so the BE exercise includes both outcomes.
            reduced = domain == "D5" and local_idx % 4 == 2
            rel_f = float(rng.uniform(.70, .77)) if reduced else float(rng.uniform(.93, 1.08))
    doses = [5., 15., 50., 150., 400.] if domain == "D3" else [100., 150.] if domain == "D8" and local_idx % 2 == 0 else None
    lloq = 25.0 if domain == "D7" else .5
    data = simulate_multiphase_vectorized(
        arch, cl, volume, ka, variability, variability * .8, variability * 1.1,
        .6 if domain == "D2" else 0., seed, study_id,
        lloq=lloq, trt_labels=labels, trt_rel_f=rel_f, multi_dose_arms=doses,
        mech_code=mechanism, tier=tier, organ_design=organ, renal_fraction=renal,
        trt_cl_multiplier=trt_cl, export_ipred=domain == "D3", heterogeneous_clinical_pk=tier == "C",
    )
    if domain == "D3":
        data = _add_dynamic_pd(data, seed, mechanism)
    data["ASSIGNED_DOSE_LEVEL"] = data["PRESCRIBED_DOSE_MG"]
    data["DOSE_BASIS"] = "mg"
    plan = {
        "dose_basis": "mg", "dose_levels": doses or (None if organ == "pediatric" else [100.]),
        "route": "IV" if mechanism == "2cpt_iv_infusion" else "ORAL",
        "infusion_duration_h": 1.0 if mechanism == "2cpt_iv_infusion" else 0.0,
        "occasion_spacing_h": 336.0, "regimen": "isolated_dose",
        "exposure_window_h": 24.0, "lloq_ng_ml": lloq, "dose_comparison": contrast,
        "population": organ or "general", "reference_treatment": labels[0], "test_treatment": labels[1],
        "mechanism_scope": "generic synthetic compound, separate single-dose PK occasions",
    }
    return data, plan
