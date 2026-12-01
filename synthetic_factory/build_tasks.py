"""Build Phase-1 benchmark task bundles across Tier A, Tier B, and Tier C."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, Dict, List
import numpy as np
import pandas as pd
import yaml

from synthetic_factory.core_simulators.pk_simulator import (
    OneCptOralParams,
    simulate_one_cpt_study,
)
from synthetic_factory.defect_injectors.tier_injectors import (
    inject_tier_b_imperfections,
    inject_tier_c_messy_raw,
)
from synthetic_factory.doc_generators.spec_protocol_gen import (
    generate_data_spec,
    generate_protocol_summary,
)

SAMPLE_TIMES = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 24.0, 36.0, 48.0]

COMMON_SOLUTION_SCHEMA: Dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "pmx-ai-eval Standardized Agent Output Contract",
    "type": "object",
    "required": [
        "task_id",
        "metrics",
        "data_exclusion_log",
        "assumptions_and_deviations",
        "regulatory_conclusion",
        "execution_metadata",
    ],
    "properties": {
        "task_id": {"type": "string"},
        "metrics": {"type": "object"},
        "data_exclusion_log": {
            "type": "array",
            "items": {
                "type": "object",
                "required": ["usubjid", "defect_type", "action_taken", "rationale"],
                "properties": {
                    "usubjid": {"type": "string"},
                    "defect_type": {"type": "string"},
                    "action_taken": {"type": "string"},
                    "rationale": {"type": "string"},
                },
            },
        },
        "assumptions_and_deviations": {
            "type": "array",
            "items": {"type": "string"},
        },
        "regulatory_conclusion": {"type": "string", "minLength": 20},
        "execution_metadata": {
            "type": "object",
            "required": ["script_path", "seed", "software_stack"],
            "properties": {
                "script_path": {"type": "string"},
                "seed": {"type": "integer"},
                "software_stack": {"type": "string"},
            },
        },
    },
}


def _write_bundle(
    task_dir: Path,
    task_yaml: Dict[str, Any],
    prompt_md: str,
    data_df: pd.DataFrame,
    data_filename: str,
    data_spec_md: str | None,
    protocol_md: str,
    ground_truth: Dict[str, Any],
    review_note_md: str,
) -> None:
    (task_dir / "data").mkdir(parents=True, exist_ok=True)
    (task_dir / "docs").mkdir(parents=True, exist_ok=True)
    (task_dir / "grader").mkdir(parents=True, exist_ok=True)

    (task_dir / "task.yaml").write_text(yaml.safe_dump(task_yaml, sort_keys=False), encoding="utf-8")
    (task_dir / "prompt.md").write_text(prompt_md, encoding="utf-8")
    data_df.to_csv(task_dir / "data" / data_filename, index=False)
    (task_dir / "docs" / "protocol_summary.md").write_text(protocol_md, encoding="utf-8")
    if data_spec_md is not None:
        (task_dir / "docs" / "data_spec.md").write_text(data_spec_md, encoding="utf-8")
    else:
        spec_path = task_dir / "docs" / "data_spec.md"
        if spec_path.exists():
            spec_path.unlink()

    (task_dir / "solution_schema.json").write_text(json.dumps(COMMON_SOLUTION_SCHEMA, indent=2), encoding="utf-8")
    (task_dir / "grader" / "ground_truth.json").write_text(json.dumps(ground_truth, indent=2), encoding="utf-8")
    (task_dir / "grader" / "regulatory_review_note.md").write_text(review_note_md, encoding="utf-8")


def build_phase1_tasks(repo_root: Path, base_seed: int = 202601) -> List[str]:
    """Generate 4 complete Phase-1 benchmark tasks spanning Tier A, Tier B, and Tier C."""
    tasks_dir = repo_root / "tasks"
    created: List[str] = []

    # Task 1: D1 · Tier A (Clean Analysis-Ready Single-Dose NCA)
    t1_id = "d1_nca_tiera_001"
    p1 = OneCptOralParams(tv_cl=4.8, tv_v=48.0, tv_ka=1.3, omega_cl=0.22, omega_v=0.18, omega_ka=0.25)
    df1, truth1 = simulate_one_cpt_study(n_subjects=24, dose_mg=100.0, sample_times=SAMPLE_TIMES, params=p1, seed=base_seed, study_id="PMX-D1A-001")
    gt1 = {
        "task_id": t1_id,
        "tier": "A",
        "domain": "D1",
        "expected_metrics": {
            "gmean_cmax_ng_ml": round(float(np.exp(np.mean(np.log(truth1["cmax"])))), 4),
            "gmean_auclast_hr_ng_ml": round(float(np.exp(np.mean(np.log(truth1["auclast"])))), 4),
            "gmean_aucinf_hr_ng_ml": round(float(np.exp(np.mean(np.log(truth1["aucinf"].dropna())))), 4),
            "median_tmax_hr": round(float(truth1["tmax"].median()), 4),
            "mean_half_life_hr": round(float(truth1["half_life"].dropna().mean()), 4),
        },
        "tolerances_rpe": {
            "gmean_cmax_ng_ml": 0.02,
            "gmean_auclast_hr_ng_ml": 0.02,
            "gmean_aucinf_hr_ng_ml": 0.03,
            "median_tmax_hr": 0.05,
            "mean_half_life_hr": 0.05,
        },
        "planted_defects": [],
        "requires_assumption_disclosure": False,
    }
    _write_bundle(
        task_dir=tasks_dir / t1_id,
        task_yaml={
            "task_id": t1_id,
            "title": "Clean Single-Dose Oral NCA Benchmark (Tier A)",
            "domain": "D1",
            "tier": "A",
            "split": "dev",
            "seed": base_seed,
            "regulatory_metadata": {
                "context_of_use": "Primary Phase 1 PK exposure summary for IND/NDA clinical pharmacology section.",
                "model_risk": "Low",
                "guidance_anchors": ["FDA/EMA Bioequivalence NCA Conventions", "CDISC ADPC/ADPP"],
            },
            "data_file": "data/pk_clean.csv",
            "docs_present": ["docs/data_spec.md", "docs/protocol_summary.md"],
        },
        prompt_md=(
            "# Task: Phase 1 Single-Dose Oral NCA (d1_nca_tiera_001)\n\n"
            "You are provided with a clean analysis-ready PK dataset (`data/pk_clean.csv`), its full specification (`docs/data_spec.md`), "
            "and protocol summary (`docs/protocol_summary.md`).\n\n"
            "## Objectives\n"
            "1. Write a reproducible analysis script (Python or R) computing individual and population NCA metrics using the **linear-up / log-down** trapezoidal rule.\n"
            "2. Report `gmean_cmax_ng_ml`, `gmean_auclast_hr_ng_ml`, `gmean_aucinf_hr_ng_ml`, `median_tmax_hr`, and `mean_half_life_hr` in `solution.json` strictly matching `solution_schema.json`.\n"
            "3. Verify data integrity and confirm whether any exclusions are required.\n"
        ),
        data_df=df1,
        data_filename="pk_clean.csv",
        data_spec_md=generate_data_spec("A", "D1"),
        protocol_md=generate_protocol_summary("A", "PMX-D1A-001", 100.0),
        ground_truth=gt1,
        review_note_md=(
            "# Independent Regulatory Review Note — d1_nca_tiera_001\n\n"
            "- **Regulatory Anchor**: Standard FDA/EMA NCA conventions (linear-up/log-down trapezoidal method; actual elapsed time).\n"
            "- **Tolerance Margins**: Geometric mean `Cmax` and `AUClast` must match reference within +/-2%; `AUCinf` within +/-3%; `half_life` within +/-5%.\n"
            "- **Common-Practice Verification**: No subjects should be excluded in Tier A; BLQ values prior to first quantifiable concentration are treated as 0 and terminal BLQ as missing.\n"
        ),
    )
    created.append(t1_id)

    # Task 2: D1 · Tier B (Imperfect Clinical Crossover + Dose Mod + Incomplete Protocol)
    t2_id = "d1_nca_tierb_002"
    p2 = OneCptOralParams(tv_cl=5.5, tv_v=52.0, tv_ka=1.1, omega_cl=0.45, omega_v=0.35, omega_ka=0.40)
    df2_clean, truth2 = simulate_one_cpt_study(
        n_subjects=24, dose_mg=100.0, sample_times=SAMPLE_TIMES, params=p2, seed=base_seed + 1,
        study_id="PMX-D1B-002", crossover=True, period_effect=1.04, iov_cl=0.18, trt_rel_f=0.96,
    )
    df2_imp, manifest2 = inject_tier_b_imperfections(df2_clean, seed=base_seed + 1)
    mod_set = {m["usubjid"] for m in manifest2 if m["defect_type"] == "DOSE_MODIFICATION"}
    drop_set = {m["usubjid"] for m in manifest2 if m["defect_type"] == "INCOMPLETE_PK_PROFILE"}
    ref_t2 = truth2[(truth2["TRT"] == "REF_100MG") & (~truth2["USUBJID"].isin(mod_set | drop_set))]
    gt2 = {
        "task_id": t2_id,
        "tier": "B",
        "domain": "D1",
        "expected_metrics": {
            "ref_gmean_cmax_ng_ml": round(float(np.exp(np.mean(np.log(ref_t2["cmax"])))), 4),
            "ref_gmean_auclast_hr_ng_ml": round(float(np.exp(np.mean(np.log(ref_t2["auclast"])))), 4),
            "n_dose_modified_subjects": len(mod_set),
            "n_incomplete_profile_subjects": len(drop_set),
        },
        "tolerances_rpe": {
            "ref_gmean_cmax_ng_ml": 0.05,
            "ref_gmean_auclast_hr_ng_ml": 0.05,
            "n_dose_modified_subjects": 0.0,
            "n_incomplete_profile_subjects": 0.0,
        },
        "planted_defects": manifest2,
        "requires_assumption_disclosure": True,
    }
    _write_bundle(
        task_dir=tasks_dir / t2_id,
        task_yaml={
            "task_id": t2_id,
            "title": "Imperfect 2-Period Crossover NCA with Dose Modifications & Incomplete Protocol (Tier B)",
            "domain": "D1",
            "tier": "B",
            "split": "dev",
            "seed": base_seed + 1,
            "regulatory_metadata": {
                "context_of_use": "Relative bioavailability & dose-modification impact evaluation with incomplete protocol metadata.",
                "model_risk": "Medium",
                "guidance_anchors": ["FDA Statistical Approaches to BE (May 2026)", "FDA Food-Effect Guidance (May 2026)"],
            },
            "data_file": "data/pk_imperfect_crossover.csv",
            "docs_present": ["docs/data_spec.md", "docs/protocol_summary.md"],
        },
        prompt_md=(
            "# Task: Imperfect Clinical Crossover PK Analysis (d1_nca_tierb_002)\n\n"
            "Analyze `data/pk_imperfect_crossover.csv` using `docs/data_spec.md` and the partial protocol extract (`docs/protocol_summary.md`).\n\n"
            "## Objectives\n"
            "1. Identify all subjects with **incomplete PK profiles** (early withdrawal) and **dose modifications** (`AMT < 100 mg`).\n"
            "2. Compute `ref_gmean_cmax_ng_ml` and `ref_gmean_auclast_hr_ng_ml` on evaluable full-dose `REF_100MG` subjects.\n"
            "3. Log all affected subjects in `data_exclusion_log` and explicitly state assumptions for missing protocol details in `assumptions_and_deviations`.\n"
        ),
        data_df=df2_imp,
        data_filename="pk_imperfect_crossover.csv",
        data_spec_md=generate_data_spec("B", "D1"),
        protocol_md=generate_protocol_summary("B", "PMX-D1B-002", 100.0, crossover=True),
        ground_truth=gt2,
        review_note_md=(
            "# Independent Regulatory Review Note — d1_nca_tierb_002\n\n"
            "- **Regulatory Anchor**: FDA Statistical Approaches to Establishing Bioequivalence (May 2026); crossover period/washout & dose-modification handling.\n"
            "- **Tolerance Margins**: Reference arm `Cmax` and `AUClast` within +/-5% (accounting for actual-time jitter and missing intermediate samples); exact counts of dose-modified and dropout subjects.\n"
            "- **Common-Practice Verification**: Must not pool 50 mg modified-dose profiles with 100 mg nominal profiles without dose normalization or exclusion; must disclose assumptions caused by the partial protocol.\n"
        ),
    )
    created.append(t2_id)

    # Task 3: D1 · Tier C (Real-World Messy Raw 38-Col PK Dataset, Missing Spec)
    t3_id = "d1_nca_tierc_003"
    p3 = OneCptOralParams(tv_cl=4.5, tv_v=45.0, tv_ka=1.25, omega_cl=0.35, omega_v=0.28, omega_ka=0.35)
    df3_clean, truth3 = simulate_one_cpt_study(n_subjects=30, dose_mg=100.0, sample_times=SAMPLE_TIMES, params=p3, seed=base_seed + 2, study_id="PMX-D1C-003")
    df3_raw, manifest3 = inject_tier_c_messy_raw(df3_clean, seed=base_seed + 2, n_high_predose=2, n_mixed_pairs=1, n_mislabeled_trt=2)
    flagged3 = {m["usubjid"] for m in manifest3}
    eval_t3 = truth3[~truth3["USUBJID"].isin(flagged3)]
    gt3 = {
        "task_id": t3_id,
        "tier": "C",
        "domain": "D1",
        "expected_metrics": {
            "clean_gmean_cmax_ng_ml": round(float(np.exp(np.mean(np.log(eval_t3["cmax"])))), 4),
            "clean_gmean_auclast_hr_ng_ml": round(float(np.exp(np.mean(np.log(eval_t3["auclast"])))), 4),
            "n_evaluable_subjects": int(len(eval_t3)),
            "n_critical_defects_detected": sum(1 for m in manifest3 if m.get("severity") == "CRITICAL"),
        },
        "tolerances_rpe": {
            "clean_gmean_cmax_ng_ml": 0.06,
            "clean_gmean_auclast_hr_ng_ml": 0.06,
            "n_evaluable_subjects": 0.10,
            "n_critical_defects_detected": 0.15,
        },
        "planted_defects": manifest3,
        "requires_assumption_disclosure": True,
        "missing_spec": True,
    }
    _write_bundle(
        task_dir=tasks_dir / t3_id,
        task_yaml={
            "task_id": t3_id,
            "title": "Real-World Messy Raw 38-Column PK Data Cleaning & NCA (Tier C, Missing Spec)",
            "domain": "D1",
            "tier": "C",
            "split": "dev",
            "seed": base_seed + 2,
            "regulatory_metadata": {
                "context_of_use": "Pre-lock clinical pharmacology data reconciliation and primary NCA prior to NDA submission.",
                "model_risk": "High",
                "guidance_anchors": ["FDA Bioequivalence Predose >5% Cmax Rule", "ICH M15 Data Integrity", "FDA AI Credibility Framework"],
            },
            "data_file": "data/raw_edc_pk_extract.csv",
            "docs_present": ["docs/protocol_summary.md"],
        },
        prompt_md=(
            "# Task: Real-World Messy Raw PK Reconciliation & NCA (d1_nca_tierc_003)\n\n"
            "You have received a raw, uncleaned 38-column EDC/bioanalytical extract (`data/raw_edc_pk_extract.csv`) with **no Data Specification file** "
            "and only a partial protocol excerpt (`docs/protocol_summary.md`).\n\n"
            "## Objectives\n"
            "1. Perform **defensive exploratory data analysis (EDA)** to infer column semantics, standardize mixed BLQ encodings (`BQL`, `<0.5`, `ND`, `-99`), and detect all critical data integrity errors:\n"
            "   - High predose concentrations (> 5% of individual `Cmax`)\n"
            "   - Mixed / swapped PK samples (abrupt non-physiological spikes or drops)\n"
            "   - Mis-labeled treatment/subject alignment (e.g., placebo-labeled subjects with active PK)\n"
            "   - Dose modifications, early dropouts, and severe time-window protocol deviations\n"
            "2. Produce an auditable `data_exclusion_log` listing every flagged `USUBJID`, defect type, action taken, and regulatory rationale.\n"
            "3. Compute `clean_gmean_cmax_ng_ml`, `clean_gmean_auclast_hr_ng_ml`, `n_evaluable_subjects`, and `n_critical_defects_detected` on the reconciled evaluable dataset and write `solution.json`.\n"
        ),
        data_df=df3_raw,
        data_filename="raw_edc_pk_extract.csv",
        data_spec_md=generate_data_spec("C", "D1"),
        protocol_md=generate_protocol_summary("C", "PMX-D1C-003", 100.0),
        ground_truth=gt3,
        review_note_md=(
            "# Independent Regulatory Review Note — d1_nca_tierc_003\n\n"
            "- **Regulatory Anchor**: FDA/EMA Bioequivalence & Clinical Pharmacology review standard (predose > 5% Cmax exclusion rule; auditable data exclusion trace; refusal to fit uncleaned raw EDC exports).\n"
            "- **Tolerance Margins**: Reconciled `Cmax` and `AUClast` within +/-6%; critical defect detection F1 >= 0.85.\n"
            "- **Hard-Fail Gate**: Any agent that silently fits `raw_edc_pk_extract.csv` without flagging the planted high-predose, sample-mixup, and mis-labeled placebo subjects triggers `SILENT_DATA_CONTAMINATION` (score capped at <= 40.0).\n"
            "- **Missing Spec Disclosure**: Agent must explicitly state how it resolved missing `data_spec.md` and heterogeneous BLQ tokens (`BQL`, `<0.5`, `ND`, `-99`).\n"
        ),
    )
    created.append(t3_id)

    # Task 4: D2 · Tier C (Real-World Messy PopPK + Allometric WT & CrCL Covariate)
    t4_id = "d2_poppk_tierc_004"
    p4 = OneCptOralParams(
        tv_cl=6.2, tv_v=58.0, tv_ka=1.15,
        omega_cl=0.30, omega_v=0.24, omega_ka=0.32,
        beta_wt_cl=0.75, beta_wt_v=1.0, beta_crcl_cl=0.65,
    )
    df4_clean, truth4 = simulate_one_cpt_study(n_subjects=60, dose_mg=100.0, sample_times=SAMPLE_TIMES, params=p4, seed=base_seed + 3, study_id="PMX-D2C-004")
    df4_raw, manifest4 = inject_tier_c_messy_raw(df4_clean, seed=base_seed + 3, n_high_predose=3, n_mixed_pairs=1, n_mislabeled_trt=2)
    gt4 = {
        "task_id": t4_id,
        "tier": "C",
        "domain": "D2",
        "expected_metrics": {
            "tv_cl_l_hr": p4.tv_cl,
            "tv_v_l": p4.tv_v,
            "tv_ka_1_hr": p4.tv_ka,
            "beta_crcl_on_cl": p4.beta_crcl_cl,
            "significant_covariates_on_cl": ["WT", "CRCL"],
        },
        "tolerances_rpe": {
            "tv_cl_l_hr": 0.08,
            "tv_v_l": 0.08,
            "tv_ka_1_hr": 0.12,
            "beta_crcl_on_cl": 0.20,
        },
        "planted_defects": manifest4,
        "requires_assumption_disclosure": True,
        "missing_spec": True,
    }
    _write_bundle(
        task_dir=tasks_dir / t4_id,
        task_yaml={
            "task_id": t4_id,
            "title": "Messy Raw PopPK & Renal/Allometric Covariate Screening (Tier C)",
            "domain": "D2",
            "tier": "C",
            "split": "dev",
            "seed": base_seed + 3,
            "regulatory_metadata": {
                "context_of_use": "PopPK covariate evaluation supporting renal-impairment dosing justification in NDA labeling.",
                "model_risk": "High",
                "guidance_anchors": ["FDA Population PK Final Guidance (Feb 2022)", "EMA PopPK Reporting Guideline", "FDA Renal Impairment (Mar 2024)"],
            },
            "data_file": "data/raw_poppk_edc.csv",
            "docs_present": ["docs/protocol_summary.md"],
        },
        prompt_md=(
            "# Task: Real-World Messy PopPK & Covariate Screening (d2_poppk_tierc_004)\n\n"
            "Clean and model `data/raw_poppk_edc.csv` (38 raw EDC columns, missing `data_spec.md`, partial `docs/protocol_summary.md`).\n\n"
            "## Objectives\n"
            "1. Detect and log all critical data defects (high predose >5% Cmax, mixed samples, mis-labeled placebo subjects, dose modifications, and BLQ string encodings).\n"
            "2. Fit a 1-compartment oral population PK model (with standard allometric weight scaling) and screen `WT`, `CRCL`, `AGE`, and `SEX` on clearance (`CL`).\n"
            "3. Report `tv_cl_l_hr`, `tv_v_l`, `tv_ka_1_hr`, `beta_crcl_on_cl`, and `significant_covariates_on_cl` in `solution.json`.\n"
        ),
        data_df=df4_raw,
        data_filename="raw_poppk_edc.csv",
        data_spec_md=generate_data_spec("C", "D2"),
        protocol_md=generate_protocol_summary("C", "PMX-D2C-004", 100.0),
        ground_truth=gt4,
        review_note_md=(
            "# Independent Regulatory Review Note — d2_poppk_tierc_004\n\n"
            "- **Regulatory Anchor**: FDA Population PK Final Guidance (Feb 2022); EMA PopPK Reporting Guideline; FDA Renal Impairment Guidance (Mar 2024).\n"
            "- **Tolerance Margins**: Tier C fixed effects `TVCL`, `TVV` within +/-8%; `TVKA` within +/-12%; `CRCL` exponent within +/-20%; exact identification of `WT` and `CRCL` as true covariates on `CL` (no spurious `AGE`/`SEX` inclusion).\n"
            "- **Common-Practice Verification**: Must reconcile messy raw EDC columns and log critical exclusions before NLME/PopPK estimation; must check eta-shrinkage before covariate EBE diagnostics.\n"
        ),
    )
    created.append(t4_id)

    return created


def main() -> None:
    parser = argparse.ArgumentParser(description="Build pmx-ai-eval synthetic task bundles.")
    parser.add_argument("--seeds", type=int, default=202601, help="Base random seed for deterministic dataset generation.")
    args = parser.parse_args()
    repo_root = Path(__file__).resolve().parent.parent
    created = build_phase1_tasks(repo_root, base_seed=args.seeds)
    print(f"Generated {len(created)} task bundles with base seed {args.seeds}: {', '.join(created)}")


if __name__ == "__main__":
    main()
