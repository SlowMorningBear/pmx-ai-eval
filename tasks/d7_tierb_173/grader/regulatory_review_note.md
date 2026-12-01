# Independent Regulatory Review Note — d7_tierb_173

- **Domain & Study Scale**: D7 (Diagnostics, VPC/NPDE & Convergence Repair) | Pooled Phase 1-3 Global Pivotal Longitudinal Study (Non-Oncology) | N=850 subjects, 107,594 rows | Tier B | Risk: Medium
- **Regulatory Anchors**: ICH M15 MIDD Final Guideline (2026); FDA/EMA PopPK Model Evaluation Standards
- **Tolerance Margins**: `{"tv_cl_repaired_l_hr": 0.08, "tv_v_repaired_l": 0.08, "bloq_percentage": 0.05, "requires_m3_method": 0.0}`
- **Independent Common-Practice Audit**: Successful minimization + covariance (Condition Number <1000); check eta-shrinkage (>30% flags EBE plot misuse); mandate M3 likelihood when BLQ >=10%.
- **Planted Defects Requiring Auditable Exclusion/Flagging**: 27 total (0 CRITICAL).
