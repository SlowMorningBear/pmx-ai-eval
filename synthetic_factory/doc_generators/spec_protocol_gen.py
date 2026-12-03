"""Generate Tier-appropriate Data Specification and Study Protocol markdown docs."""

from __future__ import annotations

from typing import Optional


def generate_data_spec(tier: str, domain: str, lloq: float = 0.5, raw_crf: bool = False) -> Optional[str]:
    """Return industry-standard data_spec.md (matching actual CDISC or raw CRF columns)."""
    if tier == "C" and not raw_crf:
        return None

    if raw_crf:
        return f"""# Raw EDC / Bioanalytical Extract Specification ({domain} · Tier C Partial Spec)

## Key Raw Column Mapping (Partial Extract)
| Raw Column | Type | Units | Description |
| :--- | :--- | :--- | :--- |
| `Study_Code` | String | — | Study / Pool identifier |
| `Subj_Identifier` | String | — | Unique subject identifier |
| `Period_Num` | Integer | — | Period / Cycle index |
| `Trt_Arm_Raw` | String | — | Unreconciled treatment arm label (verify against PK!) |
| `Nom_Hr` / `Act_Time_hr` | Float | h | Nominal vs actual elapsed time post-dose |
| `Dose_mg_Raw` | Float | mg | Administered dose (`Ev_Flag = 1`) |
| `CONC_ng_mL` | String | ng/mL | Raw plasma concentration (LLOQ = {lloq:g} ng/mL; mixed `BQL`/`<{lloq:g}`/`ND`/`-99` tokens) |
| `LLOQ_Flag_Raw` | Integer | — | `1` if below LLOQ ({lloq:g} ng/mL), else `0` |
| `BodyWt_kg` / `CrCL_mL_min` | Float | kg / mL/min | Baseline body weight and synthetic renal function proxy |

*Note: Remaining 20+ clinical CRF/vital/lab columns are unmapped raw EDC fields.*
"""

    return f"""# Clinical Pharmacology Dataset Specification ({domain} · Tier {tier})

## Variable Dictionary
| Variable | Type | Units | Description |
| :--- | :--- | :--- | :--- |
| `STUDYID` | String | — | Study or pooled phase identifier |
| `USUBJID` | String | — | Unique subject identifier |
| `ID` | Integer | — | Numeric subject index |
| `PERIOD` | Integer | — | Study period or dosing cycle |
| `TRT` | String | — | Treatment arm / dose label |
| `NOMTIME` | Float | h | Nominal scheduled time post-dose |
| `TIME` | Float | h | Actual elapsed time post-dose (use for NCA & PopPK) |
| `AMT` | Float | mg | Administered dose (`EVID = 1`) |
| `EVID` | Integer | — | Event ID (`1` = Dosing, `0` = PK Observation) |
| `MDV` | Integer | — | Missing Dependent Variable (`1` = missing/dosing/BLQ, `0` = valid obs) |
| `CMT` | Integer | — | Compartment (`1` = Depot/IV, `2` = Central Plasma) |
| `DV` | Float | ng/mL | Plasma drug concentration (LLOQ = {lloq:g} ng/mL) |
| `BLOQ` | Integer | — | `1` if concentration < {lloq:g} ng/mL, else `0` |
| `WT` | Float | kg | Baseline body weight |
| `CRCL` | Float | mL/min | Synthetic renal function proxy. In renal-impairment tasks, mirrors the supplied absolute eGFR. |

## BLQ & Calculation Conventions
- **NCA Method**: Linear-up / log-down trapezoidal rule using **actual time (`TIME`)**.
- **BLQ Handling**: Pre-first-quantifiable BLQ values set to `0`; terminal BLQ values after `Tlast` set to missing (`NaN`) for NCA.
"""


def generate_protocol_summary(
    tier: str,
    study_id: str,
    dose_desc: str = "100 mg oral tablet",
    lloq: float = 0.5,
    crossover: bool = False,
) -> str:
    """Return complete (Tier A) or intentionally incomplete (Tier B/C) study protocol summary."""
    if tier == "A":
        design = "2-period, 2-sequence randomized crossover study with 14-day washout" if crossover else "Controlled clinical pharmacology PK/PD study"
        return f"""# Study Protocol Summary — {study_id} (Complete)

- **Design**: {design}.
- **Nominal Dosing**: {dose_desc}.
- **Bioanalytical Assay**: Validated LC-MS/MS or ligand-binding assay; LLOQ = {lloq:g} ng/mL.
- **Data Cleaning & Regulatory Rules**:
  - Predose concentration > 5% of `Cmax` requires exclusion in primary NCA/BE analysis per FDA/EMA guidance.
  - Subjects without quantifiable terminal elimination phase (e.g., early dropout) are retained for `AUClast` / `Cmax` but excluded from `AUCinf`.
"""

    return f"""# Study Protocol Excerpt — {study_id} (Partial / Operational Extract)

- **Planned Dosing**: {dose_desc} (note: protocol permits investigator-initiated dose modifications for Grade >= 2 AEs; refer to actual dosing records).
- **Study Design Note**: {"Multi-period crossover cohort; washout compliance was not centrally verified prior to EDC cut." if crossover else "Pre-lock clinical pharmacology cohort extracted prior to final database reconciliation."}
- **Missing Protocol Metadata**: Exact bioanalytical LLOQ coding rules, food-status audit, and sample reconciliation logs are **not included** in this partial extract. Analysts must inspect the raw dataset, identify anomalies or missing documentation, and explicitly disclose all data-handling assumptions.
"""
