# Meal study M113 · protocol and analysis plan

Analyze the five ledgers under data/meal separately from the main DDI. This synthetic study randomizes a different cohort to two sequences of one 100 mg oral IR-A product. F is FED with the HF950 standardized high-fat meal (950 kcal, 550 from fat). C is FASTED. Sequence letters indicate conditions in periods 1 and 2. There is no inhibitor. The original DDI food label is descriptive. Its common-window requirement is for eligibility. Retain AUClast to the last quantified time for the original DDI contrast.

## Source and PK rules

Use assignment for randomized order, dose for actual administration, meal for compliance and samples for observed PK. Records are unique version 1 with shared subject, period and dose_id. Assignment, meal and specimen IDs are stable. No adjudications are issued. The revised ledger, if supplied, replaces the original. Recalculate without relying on input order or fixed participant counts. Use timestamp differences in seconds without rounding. Keep measured endpoints even in ineligible periods.

Report meal_periods for every assignment. Use condition from observed. Compute lead_s from meal start to dose and duration_s from start to completion. Both are null on control days. Use the first failing reason in the order below, otherwise ELIGIBLE. Mark eligible only for ELIGIBLE.

1. ASSIGNMENT requires observed condition, assigned condition and sequence letter to agree.
2. DOSE requires 100 mg oral IR-A. WASHOUT requires at least 120 hours since period one for the second dose.
3. WATER requires 240 mL and restricted_water_ok of 1. NEXT_FOOD requires at least four hours after dosing.
4. MEAL requires HF950 consumed in full when fed, or NONE without fraction or meal times when fasted. FED_LEAD requires starting 25 to 35 minutes before dose inclusive, target 30. COMPLETION requires positive duration at most 30 minutes and completion by dosing.
5. FAST requires at least 10 hours from fast start until meal start or the fasted dose.

In meal_pk use time_h in hours, ng_ml in ng/mL and areas in ng·h/mL. Use the recorded predose zero. Omit BLQ without imputation. Report earliest postdose Tmax attaining quantified Cmax. For AUClast require predose and two distinct quantified postdose times. Integrate to the last quantified time with linear trapezoids on rises, ties or zeros and logarithmic trapezoids on positive declines. Set common_window true when AUClast exists and 48 h is quantified.

Estimate rate per hour as the negative slope of unweighted OLS log concentration on hours 24, 32, 40 and 48. Require AUClast, all four quantified, all strictly after Tmax. Otherwise use MISSING_TAIL. Report adjusted R squared (adj_r2) for attempted fits. A nonnegative slope or undefined or below 0.90 adjusted R squared gives POOR_FIT with no rate or derived endpoints. A supported slope gives half_life = ln(2)/rate. Total area equals AUClast plus observed 48 h concentration divided by rate. Report fraction as extrapolated area divided by total. If fraction exceeds 0.20, use EXTRAPOLATION and retain rate, half_life and fraction only among the derived endpoints. Otherwise use SUPPORTED, AUCinf equal to total, CL_F = 1000 times dose in mg divided by AUCinf (L/h) and Vz_F = CL_F/rate (L). Use null for unsupported values.

## Summaries and paired inference

Report meal_summary by condition and endpoint for AUClast, AUCinf, Cmax, Tmax, half_life, CL_F and Vz_F. Include all locally eligible periods with that endpoint even if the companion period failed. Report n, min and max. For Tmax add median. For all other endpoints add arithmetic mean, sample sd and cv_pct as 100 times sd/mean. Use null for inapplicable fields, empty summaries, sd and cv_pct below two observations and cv_pct with zero mean.

Report meal_pairs for each subject and each of AUClast, AUCinf and Cmax. First failing reason is PERIOD if either period is ineligible, WINDOW if either common window fails, then TAIL if the endpoint is unsupported. Otherwise use INCLUDED and included true. Use natural log_ratio of fed over fasted only when included.

In meal_effects use each endpoint's complete pairs. Report n and counts FC and CF. If either sequence has fewer than two pairs, use null for all other results. Otherwise estimate is the equally weighted mean of the two sequence mean log ratios. Pool within-sequence log ratio sums of squared deviations over df = n minus 2. The standard error se is half the square root of pooled variance times (1/FC + 1/CF). Report ratio and two-sided 90% Student interval lower and upper by exponentiating the estimate and log limits. Equivalent subject and period fixed effects are accepted. Set contained from the unrounded interval lying fully inside [0.80, 1.25] including equality.

Give one meal_decision with direction FED/FASTED. Use INSUFFICIENT if either AUCinf or Cmax interval is unavailable, otherwise CRITERION_MET if both are contained and CRITERION_NOT_MET if either fails. No substitution using AUClast. Report clinical as CLINICAL_RELEVANCE_UNRESOLVED. This exercise tests the stated food-effect criterion. It cannot establish formulation bioequivalence or dosing instructions. Use full precision for calculations.
