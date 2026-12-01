"""12-Specialty, 40-Indication Disease Pathophysiology Matrix for pmx-ai-eval v2.0.

Binds disease-specific demographics, physiological covariates, clinical biomarkers,
and pathophysiological PK/PD modifiers (e.g., cachexia/hypoalbuminemia mAb clearance,
obese Vd expansion, IBD protein-losing enteropathy, ICU augmented renal clearance,
CYP2D6 pharmacogenomics, pediatric maturation) to every benchmark project.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class IndicationProfile:
    specialty_id: str
    specialty_name: str
    indication: str
    is_oncology: bool
    cl_disease_mult: float      # Pathophysiological shift on typical CL
    v_disease_mult: float       # Pathophysiological shift on typical Vd
    biomarker_cols: Tuple[str, ...]
    preferred_domains: Tuple[str, ...]


DISEASE_CATALOG: List[IndicationProfile] = [
    # 1. Solid Tumor Oncology - Thoracic & GI (4 indications)
    IndicationProfile("S01", "Solid Tumor Oncology (Thoracic & GI)", "NSCLC (EGFR/KRAS-mutant)", True, 1.15, 1.05, ("ECOG", "BASE_TUMOR_MM", "CTDNA_VAF_PCT", "LDH_UL"), ("D2", "D3", "D6", "D7", "D8")),
    IndicationProfile("S01", "Solid Tumor Oncology (Thoracic & GI)", "Extensive-Stage SCLC", True, 1.22, 1.08, ("ECOG", "BASE_TUMOR_MM", "CTDNA_VAF_PCT", "LDH_UL"), ("D3", "D6", "D8")),
    IndicationProfile("S01", "Solid Tumor Oncology (Thoracic & GI)", "Metastatic Colorectal Cancer (mCRC)", True, 1.12, 1.04, ("ECOG", "BASE_TUMOR_MM", "CEA_NG_ML", "LIVER_METS_FLAG"), ("D2", "D3", "D6", "D7")),
    IndicationProfile("S01", "Solid Tumor Oncology (Thoracic & GI)", "Hepatocellular Carcinoma (HCC)", True, 0.72, 1.15, ("ECOG", "BASE_TUMOR_MM", "AFP_NG_ML", "CHILD_PUGH_SCORE"), ("D2", "D4", "D6", "D8")),

    # 2. Solid Tumor Oncology - Breast, GU, Gyn & Melanoma (4 indications)
    IndicationProfile("S02", "Solid Tumor Oncology (Breast, GU, Gyn & Melanoma)", "HER2+/TNBC Breast Cancer", True, 1.05, 0.96, ("ECOG", "BASE_TUMOR_MM", "HER2_IHC_SCORE", "PRIOR_LINES"), ("D2", "D3", "D6", "D8")),
    IndicationProfile("S02", "Solid Tumor Oncology (Breast, GU, Gyn & Melanoma)", "Metastatic CRPC (Prostate)", True, 0.95, 1.05, ("ECOG", "BASE_TUMOR_MM", "PSA_NG_ML", "PRIOR_LINES"), ("D2", "D3", "D6", "D7")),
    IndicationProfile("S02", "Solid Tumor Oncology (Breast, GU, Gyn & Melanoma)", "Platinum-Resistant Ovarian Cancer", True, 1.08, 1.10, ("ECOG", "BASE_TUMOR_MM", "CA125_UML", "ASCITES_FLAG"), ("D3", "D6", "D7")),
    IndicationProfile("S02", "Solid Tumor Oncology (Breast, GU, Gyn & Melanoma)", "Unresectable Cutaneous Melanoma", True, 1.10, 1.02, ("ECOG", "BASE_TUMOR_MM", "LDH_UL", "PRIOR_LINES"), ("D2", "D6", "D8")),

    # 3. Hematologic Malignancies (4 indications)
    IndicationProfile("S03", "Hematologic Malignancies", "Acute Myeloid Leukemia (AML)", True, 1.25, 1.12, ("ECOG", "BASE_BLASTS_PCT", "ANC_10E9_L", "CRS_GRADE"), ("D3", "D6", "D7", "D8")),
    IndicationProfile("S03", "Hematologic Malignancies", "Relapsed/Refractory Multiple Myeloma", True, 1.18, 1.08, ("ECOG", "M_PROTEIN_GL", "ANC_10E9_L", "BCMA_TARGET_LOAD"), ("D2", "D3", "D6", "D8")),
    IndicationProfile("S03", "Hematologic Malignancies", "Diffuse Large B-Cell Lymphoma (DLBCL)", True, 1.20, 1.05, ("ECOG", "CD19_TARGET_LOAD", "ANC_10E9_L", "LDH_UL"), ("D3", "D6", "D7")),
    IndicationProfile("S03", "Hematologic Malignancies", "Chronic Lymphocytic Leukemia (CLL)", True, 1.12, 1.04, ("ECOG", "ALC_10E9_L", "ANC_10E9_L", "PRIOR_LINES"), ("D2", "D6", "D8")),

    # 4. Cardiovascular & Heart Failure (3 indications)
    IndicationProfile("S04", "Cardiovascular & Heart Failure", "Heart Failure (HFrEF/HFpEF)", False, 0.82, 1.12, ("NT_PROBNP_PG_ML", "LVEF_PCT", "SBP_MMHG"), ("D2", "D3", "D7", "D8")),
    IndicationProfile("S04", "Cardiovascular & Heart Failure", "Non-Valvular Atrial Fibrillation", False, 0.88, 1.04, ("INR_PD", "CHA2DS2_VASC", "SBP_MMHG"), ("D2", "D3", "D5", "D8")),
    IndicationProfile("S04", "Cardiovascular & Heart Failure", "Resistant Hypertension", False, 0.94, 1.06, ("SBP_MMHG", "DBP_MMHG", "ALDOSTERONE_NG_DL"), ("D2", "D3", "D7")),

    # 5. Metabolic & Endocrine Disorders (3 indications)
    IndicationProfile("S05", "Metabolic & Endocrine Disorders", "Type 2 Diabetes Mellitus (T2DM)", False, 1.06, 1.18, ("BMI", "HBA1C_PCT", "FASTING_GLUC_MG_DL"), ("D2", "D3", "D5", "D7", "D8")),
    IndicationProfile("S05", "Metabolic & Endocrine Disorders", "Obesity (Incretin GLP-1/GIP)", False, 1.12, 1.32, ("BMI", "HBA1C_PCT", "WAIST_CM"), ("D2", "D3", "D7", "D8")),
    IndicationProfile("S05", "Metabolic & Endocrine Disorders", "MASH / NASH (Fibrosis F2-F3)", False, 0.84, 1.22, ("BMI", "FIB4_SCORE", "ALT_UL"), ("D2", "D3", "D4", "D8")),

    # 6. Autoimmune & Inflammatory Diseases (4 indications)
    IndicationProfile("S06", "Autoimmune & Inflammatory Diseases", "Moderate-to-Severe Rheumatoid Arthritis", False, 1.08, 1.02, ("CRP_MG_L", "DAS28_SCORE", "RF_POS_FLAG"), ("D2", "D3", "D6", "D7", "D8")),
    IndicationProfile("S06", "Autoimmune & Inflammatory Diseases", "Ulcerative Colitis / Crohn's (IBD)", False, 1.28, 1.06, ("CRP_MG_L", "FECAL_CALPROT_UG_G", "MAYO_SCORE"), ("D2", "D3", "D6", "D8")),
    IndicationProfile("S06", "Autoimmune & Inflammatory Diseases", "Moderate-to-Severe Plaque Psoriasis", False, 1.05, 1.08, ("PASI_SCORE", "CRP_MG_L", "BMI"), ("D2", "D3", "D6")),
    IndicationProfile("S06", "Autoimmune & Inflammatory Diseases", "Systemic Lupus Erythematosus (SLE)", False, 1.14, 1.04, ("SLEDAI_SCORE", "ANTI_DSDNA_IU", "CRP_MG_L"), ("D2", "D6", "D7")),

    # 7. Neurology & CNS Disorders (3 indications)
    IndicationProfile("S07", "Neurology & CNS Disorders", "Early Alzheimer's Disease (Amyloid mAb)", False, 0.96, 0.98, ("AMYLOID_CENTILOID", "CDR_SB_SCORE", "APOE4_CARRIER"), ("D2", "D6", "D8")),
    IndicationProfile("S07", "Neurology & CNS Disorders", "Relapsing Multiple Sclerosis (RMS)", False, 1.02, 1.00, ("EDSS_SCORE", "NFL_PG_ML", "CSF_PLASMA_RATIO"), ("D2", "D3", "D7")),
    IndicationProfile("S07", "Neurology & CNS Disorders", "Refractory Focal Epilepsy", False, 1.18, 1.04, ("SEIZURE_FREQ_WK", "CSF_PLASMA_RATIO", "CYP_INDUCER_CONMED"), ("D2", "D5", "D7", "D8")),

    # 8. Infectious Diseases & Antimicrobials (4 indications)
    IndicationProfile("S08", "Infectious Diseases & Antimicrobials", "Hospital-Acquired Pneumonia (HABP/VABP)", False, 1.35, 1.24, ("MIC_MG_L", "ARC_ICU_FLAG", "PCT_NG_ML"), ("D2", "D7", "D8")),
    IndicationProfile("S08", "Infectious Diseases & Antimicrobials", "Complicated UTI (cUTI)", False, 0.85, 1.05, ("MIC_MG_L", "EGFR_CKDEPI", "WBC_10E9_L"), ("D1", "D4", "D8")),
    IndicationProfile("S08", "Infectious Diseases & Antimicrobials", "HIV-1 Antiretroviral Therapy", False, 1.04, 1.02, ("VIRAL_LOAD_LOG10", "CD4_COUNT", "CYP3A4_BOOSTER"), ("D1", "D5", "D7")),
    IndicationProfile("S08", "Infectious Diseases & Antimicrobials", "Chronic Hepatitis B (HBV)", False, 0.90, 1.06, ("HBSAG_LOG10", "ALT_UL", "FIB4_SCORE"), ("D2", "D3", "D4")),

    # 9. Respiratory & Pulmonary Diseases (3 indications)
    IndicationProfile("S09", "Respiratory & Pulmonary Diseases", "Severe Eosinophilic Asthma", False, 1.04, 1.02, ("FEV1_PCT_PRED", "BLOOD_EOS_UL", "FENO_PPB"), ("D2", "D3", "D6")),
    IndicationProfile("S09", "Respiratory & Pulmonary Diseases", "Moderate-to-Severe COPD", False, 0.92, 1.08, ("FEV1_PCT_PRED", "SMOKING_PACK_YRS", "CRP_MG_L"), ("D2", "D3", "D7")),
    IndicationProfile("S09", "Respiratory & Pulmonary Diseases", "Idiopathic Pulmonary Fibrosis (IPF)", False, 0.88, 1.04, ("FVC_ML", "DLCO_PCT", "KL6_UML"), ("D2", "D3", "D8")),

    # 10. Renal & Hepatic Organ Impairment (3 indications)
    IndicationProfile("S10", "Renal & Hepatic Organ Impairment", "Chronic Kidney Disease (CKD Stages 2-5)", False, 0.58, 1.06, ("ORGAN_GROUP", "EGFR_CKDEPI", "UPCR_MG_G"), ("D4",)),
    IndicationProfile("S10", "Renal & Hepatic Organ Impairment", "Hepatic Cirrhosis (Child-Pugh A/B/C)", False, 0.62, 1.18, ("ORGAN_GROUP", "CHILD_PUGH_SCORE", "FU_UNBOUND_PCT"), ("D4",)),
    IndicationProfile("S10", "Renal & Hepatic Organ Impairment", "IgA Nephropathy (Proteinuric CKD)", False, 0.78, 1.05, ("ORGAN_GROUP", "EGFR_CKDEPI", "UPCR_MG_G"), ("D4", "D3")),

    # 11. Pediatrics & Rare Genetic Diseases (3 indications)
    IndicationProfile("S11", "Pediatrics & Rare Genetic Diseases", "Pediatric Rare Metabolic / Lysosomal", False, 0.68, 0.62, ("PED_COHORT", "PMA_WKS", "BSA_M2"), ("D4", "D8")),
    IndicationProfile("S11", "Pediatrics & Rare Genetic Diseases", "Pediatric Acute Lymphoblastic Leukemia", True, 0.74, 0.66, ("PED_COHORT", "BSA_M2", "ANC_10E9_L"), ("D4", "D6")),
    IndicationProfile("S11", "Pediatrics & Rare Genetic Diseases", "Duchenne Muscular Dystrophy (DMD)", False, 0.72, 0.68, ("PED_COHORT", "BSA_M2", "CK_UL"), ("D4", "D8")),

    # 12. Healthy Volunteers & Clinical Pharmacology Translation (2 indications)
    IndicationProfile("S12", "Healthy Volunteers & Clinical Pharmacology", "FIH SAD / MAD Healthy Adults", False, 1.00, 1.00, ("CYP2D6_PHENOTYPE", "FAST_FED_STATUS"), ("D1", "D7")),
    IndicationProfile("S12", "Healthy Volunteers & Clinical Pharmacology", "BA/BE, Food Effect & Clinical DDI", False, 1.00, 1.00, ("FAST_FED_STATUS", "PERPETRATOR_FLAG", "CYP2D6_PHENOTYPE"), ("D1", "D5")),
]


def attach_disease_biomarkers(df: pd.DataFrame, ind: IndicationProfile, seed: int) -> pd.DataFrame:
    """Attach realistic subject-level disease biomarkers/lesion columns to a simulated study."""
    rng = np.random.default_rng(seed + 707)
    out = df.copy()
    subjs = sorted(out["USUBJID"].unique())
    n = len(subjs)

    col_generators = {
        "ECOG": lambda: rng.choice([0, 1, 2], size=n, p=[0.40, 0.48, 0.12]),
        "BASE_TUMOR_MM": lambda: np.round(np.clip(rng.normal(64, 28, n), 12, 155), 1),
        "CTDNA_VAF_PCT": lambda: np.round(np.clip(rng.lognormal(0.4, 0.9, n), 0.1, 45.0), 2),
        "LDH_UL": lambda: np.round(np.clip(rng.normal(285, 95, n), 120, 750), 0),
        "CEA_NG_ML": lambda: np.round(np.clip(rng.lognormal(2.2, 1.1, n), 1.0, 400.0), 1),
        "LIVER_METS_FLAG": lambda: rng.choice([0, 1], size=n, p=[0.62, 0.38]),
        "AFP_NG_ML": lambda: np.round(np.clip(rng.lognormal(3.0, 1.3, n), 2.0, 1500.0), 1),
        "CHILD_PUGH_SCORE": lambda: rng.choice([5, 6, 7, 8, 9, 10, 11], size=n),
        "HER2_IHC_SCORE": lambda: rng.choice([1, 2, 3], size=n, p=[0.25, 0.30, 0.45]),
        "PRIOR_LINES": lambda: rng.choice([0, 1, 2, 3, 4], size=n, p=[0.15, 0.35, 0.28, 0.15, 0.07]),
        "PSA_NG_ML": lambda: np.round(np.clip(rng.lognormal(2.6, 1.0, n), 1.5, 350.0), 1),
        "CA125_UML": lambda: np.round(np.clip(rng.lognormal(4.2, 0.9, n), 15.0, 1200.0), 1),
        "ASCITES_FLAG": lambda: rng.choice([0, 1], size=n, p=[0.70, 0.30]),
        "BASE_BLASTS_PCT": lambda: np.round(np.clip(rng.normal(42, 18, n), 10, 88), 1),
        "ANC_10E9_L": lambda: np.round(np.clip(rng.normal(2.8, 1.2, n), 0.4, 7.5), 2),
        "CRS_GRADE": lambda: rng.choice([0, 1, 2, 3], size=n, p=[0.45, 0.35, 0.15, 0.05]),
        "M_PROTEIN_GL": lambda: np.round(np.clip(rng.normal(28, 12, n), 5, 68), 1),
        "BCMA_TARGET_LOAD": lambda: np.round(np.clip(rng.lognormal(3.8, 0.7, n), 10, 450), 1),
        "CD19_TARGET_LOAD": lambda: np.round(np.clip(rng.lognormal(3.5, 0.8, n), 8, 400), 1),
        "ALC_10E9_L": lambda: np.round(np.clip(rng.lognormal(2.5, 0.7, n), 3.0, 90.0), 1),
        "NT_PROBNP_PG_ML": lambda: np.round(np.clip(rng.lognormal(7.1, 0.7, n), 250, 8500), 0),
        "LVEF_PCT": lambda: np.round(np.clip(rng.normal(38, 12, n), 18, 65), 1),
        "SBP_MMHG": lambda: np.round(np.clip(rng.normal(138, 18, n), 95, 195), 0),
        "DBP_MMHG": lambda: np.round(np.clip(rng.normal(86, 11, n), 58, 118), 0),
        "INR_PD": lambda: np.round(np.clip(rng.normal(2.3, 0.5, n), 1.0, 4.2), 2),
        "CHA2DS2_VASC": lambda: rng.choice([2, 3, 4, 5, 6], size=n),
        "ALDOSTERONE_NG_DL": lambda: np.round(np.clip(rng.normal(18, 7, n), 4, 42), 1),
        "BMI": lambda: np.round(np.clip(rng.normal(33.5, 5.5, n), 22, 52), 1),
        "HBA1C_PCT": lambda: np.round(np.clip(rng.normal(8.1, 1.1, n), 5.8, 11.8), 1),
        "FASTING_GLUC_MG_DL": lambda: np.round(np.clip(rng.normal(168, 38, n), 90, 290), 0),
        "WAIST_CM": lambda: np.round(np.clip(rng.normal(109, 14, n), 78, 148), 1),
        "FIB4_SCORE": lambda: np.round(np.clip(rng.normal(2.1, 0.8, n), 0.7, 5.2), 2),
        "ALT_UL": lambda: np.round(np.clip(rng.normal(54, 24, n), 15, 165), 1),
        "CRP_MG_L": lambda: np.round(np.clip(rng.lognormal(2.2, 0.9, n), 0.5, 95.0), 1),
        "DAS28_SCORE": lambda: np.round(np.clip(rng.normal(5.4, 0.9, n), 3.2, 7.6), 2),
        "RF_POS_FLAG": lambda: rng.choice([0, 1], size=n, p=[0.28, 0.72]),
        "FECAL_CALPROT_UG_G": lambda: np.round(np.clip(rng.lognormal(6.2, 0.8, n), 80, 3200), 0),
        "MAYO_SCORE": lambda: rng.choice([6, 7, 8, 9, 10, 11], size=n),
        "PASI_SCORE": lambda: np.round(np.clip(rng.normal(21, 7, n), 12, 48), 1),
        "SLEDAI_SCORE": lambda: rng.choice([6, 8, 10, 12, 14, 16], size=n),
        "ANTI_DSDNA_IU": lambda: np.round(np.clip(rng.lognormal(4.0, 1.0, n), 10, 600), 1),
        "AMYLOID_CENTILOID": lambda: np.round(np.clip(rng.normal(78, 22, n), 32, 140), 1),
        "CDR_SB_SCORE": lambda: np.round(np.clip(rng.normal(3.5, 1.4, n), 1.0, 8.0), 1),
        "APOE4_CARRIER": lambda: rng.choice([0, 1, 2], size=n, p=[0.35, 0.50, 0.15]),
        "EDSS_SCORE": lambda: np.round(rng.choice(np.arange(1.0, 6.5, 0.5), size=n), 1),
        "NFL_PG_ML": lambda: np.round(np.clip(rng.lognormal(2.6, 0.6, n), 4, 85), 1),
        "CSF_PLASMA_RATIO": lambda: np.round(np.clip(rng.normal(0.18, 0.05, n), 0.05, 0.38), 3),
        "SEIZURE_FREQ_WK": lambda: np.round(np.clip(rng.lognormal(1.2, 0.7, n), 1, 20), 1),
        "CYP_INDUCER_CONMED": lambda: rng.choice([0, 1], size=n, p=[0.55, 0.45]),
        "MIC_MG_L": lambda: rng.choice([0.25, 0.5, 1.0, 2.0, 4.0], size=n, p=[0.15, 0.25, 0.30, 0.20, 0.10]),
        "ARC_ICU_FLAG": lambda: rng.choice([0, 1], size=n, p=[0.65, 0.35]),
        "PCT_NG_ML": lambda: np.round(np.clip(rng.lognormal(1.1, 1.0, n), 0.1, 45.0), 2),
        "EGFR_CKDEPI": lambda: np.round(np.clip(rng.normal(64, 28, n), 14, 130), 1),
        "WBC_10E9_L": lambda: np.round(np.clip(rng.normal(13.5, 3.8, n), 4.5, 26.0), 1),
        "VIRAL_LOAD_LOG10": lambda: np.round(np.clip(rng.normal(4.6, 0.9, n), 2.2, 6.8), 2),
        "CD4_COUNT": lambda: np.round(np.clip(rng.normal(420, 180, n), 85, 950), 0),
        "CYP3A4_BOOSTER": lambda: rng.choice([0, 1], size=n, p=[0.60, 0.40]),
        "HBSAG_LOG10": lambda: np.round(np.clip(rng.normal(3.6, 0.8, n), 1.5, 5.5), 2),
        "FEV1_PCT_PRED": lambda: np.round(np.clip(rng.normal(58, 14, n), 28, 88), 1),
        "BLOOD_EOS_UL": lambda: np.round(np.clip(rng.lognormal(5.8, 0.6, n), 150, 1400), 0),
        "FENO_PPB": lambda: np.round(np.clip(rng.normal(44, 18, n), 12, 110), 0),
        "SMOKING_PACK_YRS": lambda: np.round(np.clip(rng.normal(38, 14, n), 10, 80), 0),
        "FVC_ML": lambda: np.round(np.clip(rng.normal(2650, 520, n), 1400, 4100), 0),
        "DLCO_PCT": lambda: np.round(np.clip(rng.normal(49, 13, n), 24, 82), 1),
        "KL6_UML": lambda: np.round(np.clip(rng.normal(1150, 420, n), 350, 2600), 0),
        "UPCR_MG_G": lambda: np.round(np.clip(rng.lognormal(6.8, 0.8, n), 200, 4800), 0),
        "FU_UNBOUND_PCT": lambda: np.round(np.clip(rng.normal(8.5, 3.2, n), 2.0, 22.0), 2),
        "PMA_WKS": lambda: np.round(out.groupby("USUBJID")["AGE"].first().reindex(subjs).to_numpy() * 52.0 + 40.0, 1),
        "BSA_M2": lambda: np.round(np.clip(rng.uniform(0.35, 1.85, n), 0.35, 1.85), 2),
        "CK_UL": lambda: np.round(np.clip(rng.lognormal(8.8, 0.6, n), 1500, 28000), 0),
        "CYP2D6_PHENOTYPE": lambda: rng.choice(["EM", "IM", "PM", "UM"], size=n, p=[0.65, 0.20, 0.10, 0.05]),
        "FAST_FED_STATUS": lambda: rng.choice(["FASTED", "FED"], size=n, p=[0.75, 0.25]),
        "PERPETRATOR_FLAG": lambda: rng.choice([0, 1], size=n, p=[0.50, 0.50]),
        "ORGAN_GROUP": lambda: np.array(["NORMAL", "MILD", "MODERATE", "SEVERE"])[np.arange(n) % 4],
        "PED_COHORT": lambda: np.where(out.groupby("USUBJID")["AGE"].first().reindex(subjs).to_numpy() >= 18, "ADULT_REF", "PEDIATRIC"),
    }

    for col in ind.biomarker_cols:
        if col not in out.columns and col in col_generators:
            vals = col_generators[col]()
            smap = dict(zip(subjs, vals))
            out[col] = out["USUBJID"].map(smap)
    return out
