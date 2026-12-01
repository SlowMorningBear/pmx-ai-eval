# Dataset, Disease Specialty & PK/PD Mechanism Catalog (v2.0)

> Historical v2.0 design. See [calibration and applicability](calibration/README.md) and each study analysis plan for the current release.

`pmx-ai-eval v2.0` comprises **200 standardized projects** totaling **4,579,762 clinical PK/PD rows** across **12 Therapeutic Specialties (40 Indications)**, **10 PK/PD Drug Mechanisms**, **10 Multi-Phase Clinical Study Archetypes**, and **4 Data Realism Categories**.

## 1. The 12 Therapeutic Specialties & 40 Indications
Every project enforces strict clinical pathophysiology alignment (verified by `test_09_zero_clinical_pairing_incongruities`) with zero cross-disease biomarker bleed-through:

| ID | Therapeutic Specialty | Indications (40 Total) | Key Disease Biomarkers & Covariates |
| :--- | :--- | :--- | :--- |
| **S01** | Solid Tumor Oncology (Thoracic & GI) | NSCLC (EGFR/KRAS), Extensive-Stage SCLC, mCRC, HCC | `ECOG`, `BASE_TUMOR_MM`, `CTDNA_VAF_PCT`, `CEA_NG_ML`, `AFP_NG_ML`, `LDH_UL` |
| **S02** | Solid Tumor Oncology (Breast, GU, Gyn & Melanoma) | HER2+/TNBC Breast, mCRPC, Ovarian, Cutaneous Melanoma | `ECOG`, `BASE_TUMOR_MM`, `PSA_NG_ML`, `CA125_UML`, `HER2_IHC_SCORE`, `PRIOR_LINES` |
| **S03** | Hematologic Malignancies | AML, R/R Multiple Myeloma, DLBCL, CLL | `ECOG`, `BASE_BLASTS_PCT`, `M_PROTEIN_GL`, `CD19_TARGET_LOAD`, `ANC_10E9_L`, `CRS_GRADE` |
| **S04** | Cardiovascular & Heart Failure | HFrEF/HFpEF, Non-Valvular AFib, Resistant Hypertension | `NT_PROBNP_PG_ML`, `LVEF_PCT`, `INR_PD`, `CHA2DS2_VASC`, `SBP_MMHG`, `ALDOSTERONE_NG_DL` |
| **S05** | Metabolic & Endocrine Disorders | Type 2 Diabetes, Obesity (GLP-1/GIP), MASH/NASH (F2–F3) | `BMI`, `HBA1C_PCT`, `FASTING_GLUC_MG_DL`, `WAIST_CM`, `FIB4_SCORE`, `ALT_UL` |
| **S06** | Autoimmune & Inflammatory Diseases | Rheumatoid Arthritis, IBD (UC/CD), Plaque Psoriasis, SLE | `CRP_MG_L`, `DAS28_SCORE`, `FECAL_CALPROT_UG_G`, `PASI_SCORE`, `SLEDAI_SCORE` |
| **S07** | Neurology & CNS Disorders | Early Alzheimer's (Amyloid mAb), Relapsing MS, Refractory Epilepsy | `AMYLOID_CENTILOID`, `CDR_SB_SCORE`, `EDSS_SCORE`, `NFL_PG_ML`, `CSF_PLASMA_RATIO` |
| **S08** | Infectious Diseases & Antimicrobials | HABP/VABP Pneumonia, cUTI, HIV-1 ART, Chronic HBV | `MIC_MG_L`, `ARC_ICU_FLAG`, `VIRAL_LOAD_LOG10`, `CD4_COUNT`, `HBSAG_LOG10` |
| **S09** | Respiratory & Pulmonary Diseases | Severe Eosinophilic Asthma, COPD, IPF | `FEV1_PCT_PRED`, `BLOOD_EOS_UL`, `FENO_PPB`, `FVC_ML`, `DLCO_PCT`, `KL6_UML` |
| **S10** | Renal & Hepatic Organ Impairment | CKD Stages 2–5, Hepatic Cirrhosis (Child-Pugh A/B/C), IgA Nephropathy | `ORGAN_GROUP`, `EGFR_CKDEPI`, `CHILD_PUGH_SCORE`, `FU_UNBOUND_PCT`, `UPCR_MG_G` |
| **S11** | Pediatrics & Rare Genetic Diseases | Pediatric Rare Metabolic, Pediatric ALL, Duchenne Muscular Dystrophy | `PED_COHORT`, `PMA_WKS`, `BSA_M2`, `CK_UL`, `ANC_10E9_L` |
| **S12** | Healthy Volunteers & Clinical Pharmacology | FIH SAD/MAD Healthy Adults, BA/BE / Food Effect / Clinical DDI | `CYP2D6_PHENOTYPE`, `FAST_FED_STATUS`, `PERPETRATOR_FLAG` |

## 2. The 10 PK/PD Mechanisms (Low / Medium / High Complexity)
1. **`1cpt_linear_oral`** (*Low*): First-order oral small molecule (`ka >> ke`, mono-exponential decline).
2. **`2cpt_iv_infusion`** (*Medium*): 1-hour IV infusion peaking at EOI (`1.0h`) with distinct alpha-distribution and beta-elimination phases.
3. **`2cpt_oral_tlag`** (*Medium*): 2-compartment oral with `TLAG = 0.75h` absorption delay (`C(0.5h) = 0`).
4. **`flip_flop_sr`** (*Medium*): Sustained-release / depot flip-flop kinetics (`ka ~0.045/h << ke ~0.24/h`, apparent terminal `t1/2 >= 10h`).
5. **`dose_dependent_f_saturation`** (*High*): Solubility-limited oral bioavailability (`F(D) = 1 / (1 + (D/150)^0.85)`, sub-proportional `AUC/D` on multi-dose D3).
6. **`mm_nonlinear_saturation`** (*High*): RK4 ODE Michaelis-Menten saturable elimination (`dC/dt = input - Vmax*C/(Km+C)`, supra-proportional `AUC/D`).
7. **`auto_induction_td_cl`** (*High*): Multi-cycle time-dependent enzyme auto-induction (+65% CL escalation across cycles).
8. **`ehc_double_peak`** (*High*): Enterohepatic recirculation with 5h gallbladder emptying pulse yielding physiological secondary peak at 6h.
9. **`mab_tmdd_time_varying_cl`** (*High*): 672h multi-week monoclonal antibody 2-CPT + QSS-TMDD nonlinear clearance + oncology time-varying CL + ADA+ clearance surge.
10. **`pkpd_idr_hysteresis`** (*High*): Mechanistic Indirect Response (IDR) PK/PD with multi-dose Emax identifiability.

## 3. Multi-Phase Study Scale Distribution (24 to 850 Subjects; 349 to 109,072 Rows)
- **Small Phase 1 / Translational (`349 – 1,296 rows`, `N = 24–48`)**: `ph1_fih_sad`, `trans_pediatric`, `ph1_organ_imp`, `ph1_babe_ddi`, `ph1_mad_hv`.
- **Medium Phase 1b/2a Oncology & Phase 2b (`4,486 – 5,544 rows`, `N = 120–220`)**: `ph1b2a_oncology` (5 cycles), `ph2b_non_onc` (5-arm multi-visit).
- **Large Pooled Phase 1–3 Pivotal (`26,541 – 109,072 rows`, `N = 560–850`)**: `pivotal_ph13_pool` (6 visits), `pivotal_ph3_oncology` (12 cycles), `pivotal_ph3_longitudinal` (16 visits). Stored as `.csv.gz` when `>= 10,000` rows (largest single file ~3 MB).
