# Raw EDC / Bioanalytical Extract Specification (D1 · Tier C Partial Spec)

## Key Raw Column Mapping (Partial Extract)
| Raw Column | Type | Units | Description |
| :--- | :--- | :--- | :--- |
| `Study_Code` | String | — | Study / Pool identifier |
| `Subj_Identifier` | String | — | Unique subject identifier |
| `Period_Num` | Integer | — | Period / Cycle index |
| `Trt_Arm_Raw` | String | — | Unreconciled treatment arm label (verify against PK!) |
| `Nom_Hr` / `Act_Time_hr` | Float | h | Nominal vs actual elapsed time post-dose |
| `Dose_mg_Raw` | Float | mg | Administered dose (`Ev_Flag = 1`) |
| `CONC_ng_mL` | String | ng/mL | Raw plasma concentration (LLOQ = 0.5 ng/mL; mixed `BQL`/`<0.5`/`ND`/`-99` tokens) |
| `LLOQ_Flag_Raw` | Integer | — | `1` if below LLOQ (0.5 ng/mL), else `0` |
| `BodyWt_kg` / `CrCL_mL_min` | Float | kg / mL/min | Baseline body weight and synthetic renal function proxy |

*Note: Remaining 20+ clinical CRF/vital/lab columns are unmapped raw EDC fields.*
