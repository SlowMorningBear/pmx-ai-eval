# Clinical Pharmacology Dataset Specification (D2 · Tier Classic)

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
| `DV` | Float | ng/mL | Plasma drug concentration (LLOQ = 0.5 ng/mL) |
| `BLOQ` | Integer | — | `1` if concentration < 0.5 ng/mL, else `0` |
| `WT` | Float | kg | Baseline body weight |
| `CRCL` | Float | mL/min | Synthetic renal function proxy. In renal-impairment tasks, mirrors the supplied absolute eGFR. |

## BLQ & Calculation Conventions
- **NCA Method**: Linear-up / log-down trapezoidal rule using **actual time (`TIME`)**.
- **BLQ Handling**: Pre-first-quantifiable BLQ values set to `0`; terminal BLQ values after `Tlast` set to missing (`NaN`) for NCA.
