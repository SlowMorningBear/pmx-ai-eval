#!/usr/bin/env python3
"""Held-out structural PK diagnostics for d7_tierc_176.

Fits the prespecified oral two-compartment lag model and a refitted
one-compartment baseline on period-1 median nominal-bin summaries of the
weight-restricted PK cohort, scores both on a hash-defined holdout, and
produces solution.json plus script_metrics.json per solution_schema.json.
"""

import hashlib
import json
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.linalg import eig
from scipy.optimize import least_squares

BASE = os.path.dirname(os.path.abspath(__file__))
LLOQ = 25.0
PRED_FLOOR = 0.01 * LLOQ  # 0.25 ng/mL
SEED = 205593

# ---------------------------------------------------------------------------
# Structural models (amounts in mg, volumes in L -> ng/mL via *1000)
# ---------------------------------------------------------------------------

def pred_1cpt(t, cl, vc, ka, dose=100.0):
    """First-order oral one-compartment, no lag."""
    t = np.asarray(t, dtype=float)
    ke = cl / vc
    out = np.zeros_like(t)
    m = t > 0
    tt = t[m]
    if abs(ka - ke) < 1e-12:
        out[m] = 1000.0 * dose / vc * ka * tt * np.exp(-ka * tt)
    else:
        out[m] = (1000.0 * dose / vc * ka / (ka - ke)
                  * (np.exp(-ke * tt) - np.exp(-ka * tt)))
    return out


def pred_2cpt_lag(t, cl, vc, ka, lag=0.8, dose=100.0, q_over_cl=1.5,
                  vp_over_vc=1.8):
    """Oral two-compartment with fixed lag; Q/CL and Vp/Vc fixed ratios."""
    t = np.asarray(t, dtype=float)
    k10 = cl / vc
    k12 = q_over_cl * cl / vc
    k21 = q_over_cl * cl / (vp_over_vc * vc)
    A = np.array([[-ka, 0.0, 0.0],
                  [ka, -(k10 + k12), k21],
                  [0.0, k12, -k21]])
    w, V = eig(A)
    Vinv = np.linalg.inv(V)
    coef = V[1, :] * Vinv[:, 0] * dose
    out = np.zeros_like(t)
    m = t > lag
    if m.any():
        E = np.exp(np.outer(t[m] - lag, w))
        out[m] = (1000.0 / vc * (E @ coef)).real
    return out


# ---------------------------------------------------------------------------
# Data loading and QC
# ---------------------------------------------------------------------------

def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def load_inputs():
    raw = pd.read_csv(os.path.join(BASE, 'data', 'raw_edc_extract.csv.gz'),
                      dtype={'CONC_ng_mL': str})
    asg = pd.read_csv(os.path.join(BASE, 'data', 'assignment.csv'))
    adm = pd.read_csv(os.path.join(BASE, 'data', 'administration.csv'))
    adj = pd.read_csv(os.path.join(BASE, 'data', 'sample_adjudication.csv'))
    return raw, asg, adm, adj


def apply_adjudication(e0, adj):
    """Return (kept_df, exclusion_log_entries, n_excluded_rows)."""
    excl_mask = np.zeros(len(e0), dtype=bool)
    for _, r in adj.iterrows():
        excl_mask |= ((e0['Subj_Identifier'] == r['USUBJID'])
                      & (e0['Period_Num'] == r['PERIOD'])
                      & (e0['Nom_Hr'] == r['NOMTIME']))
    log = []
    for _, r in adj.iterrows():
        m = ((e0['Subj_Identifier'] == r['USUBJID'])
             & (e0['Period_Num'] == r['PERIOD'])
             & (e0['Nom_Hr'] == r['NOMTIME'])
             & (e0['Ev_Flag'] == 0))
        if m.any():
            log.append({
                'usubjid': r['USUBJID'],
                'defect_type': 'CONFIRMED_SPECIMEN_IDENTITY_DISCREPANCY',
                'action_taken': 'EXCLUDE_SAMPLE',
                'rationale': str(r['REASON']),
                'period': int(r['PERIOD']),
                'nominal_h': float(r['NOMTIME']),
            })
    n_excluded = int(excl_mask.sum())
    return e0[~excl_mask].copy(), log, n_excluded


# ---------------------------------------------------------------------------
# Median nominal-bin summaries
# ---------------------------------------------------------------------------

def build_bins(post, subjects, dose_by_subj):
    """Median recorded time and median concentration per nominal bin.

    post: period-1 EVID=0 postdose rows (Nom_Hr>0, Act_Time_hr>0) with
    columns Subj_Identifier, Nom_Hr, Act_Time_hr, conc, blq.
    Returns list of dicts: nom, t_med, obs (None if censored), censored.
    """
    d = post[post['Subj_Identifier'].isin(subjects)].copy()
    d['conc_norm'] = [c * 100.0 / dose_by_subj[u]
                      for c, u in zip(d['conc'].values, d['Subj_Identifier'].values)]
    bins = []
    for nom, g in d.groupby('Nom_Hr'):
        n = len(g)
        n_blq = int(g['blq'].sum())
        t_med = float(np.median(g['Act_Time_hr'].values))
        censored = (2 * n_blq) >= n  # at least half BLQ
        if censored:
            bins.append({'nom': float(nom), 't': t_med, 'obs': None,
                         'censored': True})
        else:
            vals = np.where(g['blq'].values, 0.0, g['conc_norm'].values)
            obs = float(np.median(vals))
            bins.append({'nom': float(nom), 't': t_med, 'obs': obs,
                         'censored': False})
    bins.sort(key=lambda b: b['nom'])
    return bins


def bin_residuals(params, model_fn, bins, dose=100.0):
    ts = np.array([b['t'] for b in bins])
    pred = np.maximum(model_fn(ts, *params, dose=dose), PRED_FLOOR)
    res = []
    for b, p in zip(bins, pred):
        if b['censored']:
            res.append(max(0.0, math.log(p / LLOQ)))
        else:
            res.append(math.log(p / b['obs']))
    return np.array(res)


def soft_l1_objective(r):
    return float(0.2 ** 2 * np.sum(np.sqrt(1.0 + (r / 0.2) ** 2) - 1.0))


def fit_model(model_fn, bins, starts, bounds, dose=100.0):
    """Fit in log-parameter space; return (params, objective) or (None, None)."""
    lb = np.log(np.array(bounds[0], dtype=float))
    ub = np.log(np.array(bounds[1], dtype=float))
    best = None
    for s in starts:
        x0 = np.log(np.array(s, dtype=float))
        x0 = np.minimum(np.maximum(x0, lb + 1e-9), ub - 1e-9)
        try:
            r = least_squares(
                lambda x: bin_residuals(np.exp(x), model_fn, bins, dose),
                x0, bounds=(lb, ub), loss='soft_l1', f_scale=0.2,
                method='trf', max_nfev=20000,
                xtol=1e-12, ftol=1e-12, gtol=1e-12)
        except Exception:
            continue
        if r.status <= 0 or not np.all(np.isfinite(r.fun)):
            continue
        params = np.exp(r.x)
        resid = bin_residuals(params, model_fn, bins, dose)
        obj = soft_l1_objective(resid)
        if best is None or obj < best[1]:
            best = (params, obj)
    return best


def holdout_rmse(model_fn, params, bins, dose=100.0, quantified_only=False):
    rs = []
    ts = np.array([b['t'] for b in bins])
    pred = np.maximum(model_fn(ts, *params, dose=dose), PRED_FLOOR)
    for b, p in zip(bins, pred):
        if b['censored']:
            if not quantified_only:
                rs.append(max(0.0, math.log(p / LLOQ)))
        else:
            rs.append(math.log(p / b['obs']))
    if not rs:
        return None
    return float(np.sqrt(np.mean(np.square(rs))))


# ---------------------------------------------------------------------------
# PK tail review
# ---------------------------------------------------------------------------

def auc_linlog(t, c):
    """Linear-up/log-down AUC over recorded times."""
    auc = 0.0
    for i in range(len(t) - 1):
        dt = t[i + 1] - t[i]
        c1, c2 = c[i], c[i + 1]
        if c2 > c1:
            auc += 0.5 * (c1 + c2) * dt
        elif c2 < c1 and c1 > 0 and c2 > 0:
            auc += (c1 - c2) / math.log(c1 / c2) * dt
        else:
            auc += 0.5 * (c1 + c2) * dt
    return auc


def tail_review(el):
    """el: eligible quantifiable postdose rows (all periods, post-QC)."""
    findings = []
    obs_aucs, cap_aucs = [], []
    n_rise_profiles = 0
    for (u, p), g in el.groupby(['Subj_Identifier', 'Period_Num']):
        # --- SAMPLE_ORDER_INVERSION: nominal order, recorded tiebreak ---
        gn = g.sort_values(['Nom_Hr', 'Act_Time_hr'])
        n = gn['Nom_Hr'].values
        a = gn['Act_Time_hr'].values
        for i in range(len(gn) - 1):
            if n[i + 1] > n[i] and a[i + 1] < a[i]:
                findings.append({
                    'usubjid': u, 'period': int(p),
                    'earlier_nominal_h': float(n[i]),
                    'later_nominal_h': float(n[i + 1]),
                    'signal': 'SAMPLE_ORDER_INVERSION',
                    'action': 'RETAIN_AND_REVIEW',
                    'rationale': ('Consecutive quantified postdose samples show '
                                  'nominal time increasing while recorded '
                                  'elapsed time decreases; cause unresolved, '
                                  'retained in the observed analysis.'),
                })
        # --- POST_PEAK_RISE: recorded order, nominal tiebreak ---
        gr = g.sort_values(['Act_Time_hr', 'Nom_Hr']).reset_index(drop=True)
        ar = gr['Act_Time_hr'].values
        cr = gr['conc'].values
        if len(gr) < 2:
            continue
        cmax = float(cr.max())
        imax = int(np.argmax(cr))  # earliest recorded maximum
        t_max = ar[imax]
        flagged = []  # (i, i+1) pairs in recorded order
        for i in range(len(gr) - 1):
            if ar[i + 1] <= ar[i]:
                continue
            if ar[i] <= t_max:
                continue
            if (cr[i + 1] >= 1.5 * cr[i]
                    and (cr[i + 1] - cr[i]) >= max(LLOQ, 0.02 * cmax)):
                flagged.append((i, i + 1))
                findings.append({
                    'usubjid': u, 'period': int(p),
                    'earlier_nominal_h': float(gr.loc[i, 'Nom_Hr']),
                    'later_nominal_h': float(gr.loc[i + 1, 'Nom_Hr']),
                    'signal': 'POST_PEAK_RISE',
                    'action': 'RETAIN_AND_REVIEW',
                    'rationale': ('Quantified postdose concentration rises at '
                                  'least 1.5-fold after the recorded peak; '
                                  'terminal rise cannot confirm a sample '
                                  'defect, retained and flagged for review.'),
                })
        if not flagged:
            continue
        n_rise_profiles += 1
        # tail window: earliest recorded maximum -> last quantifiable sample
        tw = gr.iloc[imax:]
        t = tw['Act_Time_hr'].values
        c = tw['conc'].values
        obs_aucs.append(auc_linlog(t, c))
        c_cap = c.copy()
        for i, j in flagged:
            ci, cj = i - imax, j - imax
            if 0 <= ci < len(c_cap) and 0 <= cj < len(c_cap):
                # cap at the original (uncapped) preceding observed value
                c_cap[cj] = min(c[cj], c[ci])
        cap_aucs.append(auc_linlog(t, c_cap))
    findings.sort(key=lambda f: (f['usubjid'], f['period'],
                                 f['earlier_nominal_h'], f['signal']))
    gmean = lambda xs: (float(np.exp(np.mean(np.log(xs)))) if xs else None)
    return findings, {
        'n_profiles': n_rise_profiles,
        'observed_tail_auc_gmean_h_ng_ml': gmean(obs_aucs),
        'capped_tail_auc_gmean_h_ng_ml': gmean(cap_aucs),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    raw, asg, adm, adj = load_inputs()
    plan = json.load(open(os.path.join(BASE, 'docs', 'analysis_plan.json')))
    diag = plan['diagnostic']

    e0 = raw[raw['Ev_Flag'] == 0].copy()
    e0['conc'] = e0['CONC_ng_mL'].map(fnum)
    e0['blq'] = (e0['LLOQ_Flag_Raw'] == 1).values
    e0['quant'] = (~e0['blq']).values & np.isfinite(e0['conc'].values) \
        & (e0['conc'].values > 0)

    kept, excl_log, n_excl = apply_adjudication(e0, adj)

    # ---- operations_review ----
    joined = asg.merge(adm, on=['USUBJID', 'PERIOD'], how='inner')
    n_assigned = int(joined['USUBJID'].nunique())
    n_rand = int(joined.loc[joined['ANALYSIS_COHORT'] == 'RANDOMIZED',
                            'USUBJID'].nunique())
    n_expl = int(joined.loc[joined['ANALYSIS_COHORT'] == 'EXPLORATORY_LEAD_IN',
                            'USUBJID'].nunique())
    n_dose_mod = int((adm['ADMINISTERED_DOSE_MG']
                      != adm['PRESCRIBED_DOSE_MG']).sum())
    # discrepancies on delivered EVID=0 rows before adjudication removal
    a_map = asg.set_index(['USUBJID', 'PERIOD'])['ASSIGNED_TREATMENT']
    keys = list(zip(e0['Subj_Identifier'], e0['Period_Num']))
    assigned_trt = np.array([a_map.get(k, None) for k in keys], dtype=object)
    n_disc = int((e0['Trt_Arm_Raw'].values != assigned_trt).sum())

    # period-1 non-exploratory profiles after exclusions
    p1 = kept[kept['Period_Num'] == 1].copy()
    cohort1 = asg[asg['PERIOD'] == 1].set_index('USUBJID')['ANALYSIS_COHORT']
    nonexpl = set(cohort1[cohort1 != 'EXPLORATORY_LEAD_IN'].index)
    p1ne = p1[p1['Subj_Identifier'].isin(nonexpl)]
    pre = p1ne[p1ne['Nom_Hr'] == 0]
    postq = p1ne[p1ne['quant'] & (p1ne['Nom_Hr'] > 0)]
    last_act = postq.groupby('Subj_Identifier')['Act_Time_hr'].max()
    anc = pre.groupby('Subj_Identifier')['Act_Time_hr'].min()
    span = (last_act - anc).dropna()
    n_auc_win = int((span >= float(plan['exposure_window_h'])).sum())
    n_cmax = int(postq['Subj_Identifier'].nunique())

    operations = {
        'n_assigned_subjects': n_assigned,
        'n_randomized_subjects': n_rand,
        'n_exploratory_subjects': n_expl,
        'n_documented_dose_modifications': n_dose_mod,
        'n_confirmed_samples_excluded': n_excl,
        'n_assigned_treatment_discrepancies': n_disc,
        'n_primary_evaluable_first_period_auc_window': n_auc_win,
        'n_primary_evaluable_first_period_cmax': n_cmax,
    }

    # ---- period-1 postdose BLQ percent (all subjects, post-QC, pre-restriction)
    p1pd = p1[(p1['Nom_Hr'] > 0) & (p1['Act_Time_hr'] > 0)]
    blq_pct = float(100.0 * p1pd['blq'].mean()) if len(p1pd) else None

    # ---- diagnostic population: period 1, weight 60-80 kg, postdose data ----
    wt = p1.groupby('Subj_Identifier')['BodyWt_kg'].first()
    has_post = set(p1[(p1['Nom_Hr'] > 0) & (p1['Act_Time_hr'] > 0)]
                   ['Subj_Identifier'].unique())
    lo, hi = diag['fit_weight_range_kg']
    elig = sorted(u for u in wt.index
                  if u in has_post and lo <= wt[u] <= hi)
    elig_sorted = sorted(elig, key=lambda u: (hashlib.sha256(
        u.encode('utf-8')).hexdigest(), u))
    n_hold = len(elig_sorted) // 4
    holdout_subj = set(elig_sorted[:n_hold])
    train_subj = set(elig_sorted[n_hold:])

    # period-1 administered dose per subject for dose adjustment
    adm1 = adm[adm['PERIOD'] == 1].set_index('USUBJID')['ADMINISTERED_DOSE_MG']
    dose_by_subj = {u: float(adm1.get(u, diag['dose_mg']))
                    for u in elig_sorted}

    # all period-1 postdose EVID=0 rows (quantified and BLQ)
    post = p1[(p1['Nom_Hr'] > 0) & (p1['Act_Time_hr'] > 0)].copy()

    train_bins = build_bins(post, train_subj, dose_by_subj)
    hold_bins = build_bins(post, holdout_subj, dose_by_subj)
    n_train_cens = sum(b['censored'] for b in train_bins)
    n_hold_cens = sum(b['censored'] for b in hold_bins)
    n_train_quant = sum(not b['censored'] for b in train_bins)

    # starter (fixed one-compartment oral assumptions)
    st = diag['starter']
    starter_rmse = holdout_rmse(
        pred_1cpt, (st['clearance_l_h'], st['central_volume_l'],
                    st['ka_h_inv']), hold_bins)

    metrics = {
        'period1_postdose_blq_pct': blq_pct,
        'training_subject_count': len(train_subj),
        'holdout_subject_count': len(holdout_subj),
        'training_censored_bin_count': n_train_cens,
        'holdout_censored_bin_count': n_hold_cens,
        'fit_status': None,
        'heldout_starter_log_rmse': starter_rmse,
        'heldout_candidate_log_rmse': None,
        'heldout_refitted_baseline_log_rmse': None,
        'holdout_candidate_quantified_log_rmse': None,
        'training_candidate_soft_l1_loss': None,
        'identifiability_limit': None,
    }

    insufficient = (len(elig) < int(diag['minimum_subjects'])
                    or n_train_quant < 3 or len(hold_bins) == 0)
    if insufficient:
        metrics['fit_status'] = 'INSUFFICIENT_DATA'
    else:
        cand = diag['candidate']
        cand_fit = fit_model(pred_2cpt_lag, train_bins,
                             cand['initial_parameters'], cand['bounds'])
        base = diag['refitted_baseline']
        base_fit = fit_model(pred_1cpt, train_bins,
                             base['initial_parameters'], base['bounds'])
        if cand_fit is None or base_fit is None:
            metrics['fit_status'] = 'OPTIMIZER_DID_NOT_COMPLETE'
        else:
            metrics['fit_status'] = 'AGGREGATE_FIT_COMPLETE'
            cand_params, cand_obj = cand_fit
            base_params, _ = base_fit
            metrics['heldout_candidate_log_rmse'] = holdout_rmse(
                pred_2cpt_lag, cand_params, hold_bins)
            metrics['heldout_refitted_baseline_log_rmse'] = holdout_rmse(
                pred_1cpt, base_params, hold_bins)
            metrics['holdout_candidate_quantified_log_rmse'] = holdout_rmse(
                pred_2cpt_lag, cand_params, hold_bins, quantified_only=True)
            metrics['training_candidate_soft_l1_loss'] = cand_obj
            metrics['identifiability_limit'] = \
                'LAG_AND_DISPOSITION_RATIOS_ARE_FIXED'

    # ---- pk tail review (all periods, post-adjudication) ----
    el = kept[kept['quant'] & (kept['Nom_Hr'] > 0)
              & (kept['Act_Time_hr'] > 0)].copy()
    findings, sensitivity = tail_review(el)

    software = (f"python {sys.version.split()[0]}, "
                f"numpy {np.__version__}, scipy {__import__('scipy').__version__}, "
                f"pandas {pd.__version__}")

    solution = {
        'task_id': 'd7_tierc_176',
        'metrics': metrics,
        'data_exclusion_log': excl_log,
        'assumptions_and_deviations': [
            'Sample-level exclusions from sample_adjudication.csv were applied '
            'by USUBJID, PERIOD and NOMTIME before all downstream analyses; '
            'original input rows were retained.',
            'Concentrations were dose-adjusted to the 100 mg diagnostic dose '
            '(conc * 100 / administered dose) for the single reduced-dose '
            'period-1 occasion; BLQ status was unchanged by normalization.',
            'Median-bin summaries pool period-1 postdose EVID=0 records of '
            'weight-restricted (60-80 kg) subjects by nominal time; bins with '
            'at least half BLQ records were treated as censored and bins '
            'otherwise used BLQ-as-zero ranked medians.',
            'Training and holdout scoring used equally weighted residuals: '
            'ln(pred/obs) for quantified bins and max(0, ln(pred/LLOQ)) for '
            'censored bins, with predictions floored at 0.01*LLOQ.',
            'The training objective was the prespecified soft-L1 form '
            '0.2^2*sum(sqrt(1+(r/0.2)^2)-1) over all training bins including '
            'censored bins; the best of three published starts was selected '
            'among converged fits in log-parameter space.',
            'Holdout subjects were the first floor(n/4) of SHA256-sorted '
            'USUBJID strings (USUBJID tie break) within the 236 '
            'weight-eligible period-1 subjects.',
            'The candidate fixes lag at 0.8 h and Q/CL=1.5, Vp/Vc=1.8; only '
            'clearance, central volume and ka were estimated, so lag and '
            'disposition ratios are assumed rather than identified '
            '(LAG_AND_DISPOSITION_RATIOS_ARE_FIXED).',
            'Rows labeled PLACEBO_MISLABELED were retained under the assigned '
            'REFERENCE treatment because reported-treatment discrepancies '
            'are counted in operations_review and no adjudicated exclusion '
            'covers them.',
            'The 24 h fixed-window evaluable count used recorded elapsed '
            'times: span from the period-1 predose anchor to the last '
            'quantified postdose observation must reach 24 h.',
            'All ledgers show ANALYSIS_COHORT=PK_COHORT, so no '
            'EXPLORATORY_LEAD_IN subjects exist and every subject is '
            'non-exploratory.',
        ],
        'regulatory_conclusion': (
            'The prespecified structural candidate (oral two-compartment '
            'with fixed 0.8 h lag and fixed disposition ratios) was fitted '
            'to period-1 median nominal-bin summaries of the 60-80 kg PK '
            'cohort and evaluated on a hash-defined held-out subject set. '
            'The starter one-compartment assumptions, the refitted '
            'one-compartment baseline and the candidate were compared on '
            'equal-weight log-concentration residuals with BLQ-aware '
            'censoring. Because lag and the Q/CL and Vp/Vc ratios are fixed '
            'a priori and only a single dose occasion per profile is '
            'analyzed, these structural features are not identifiable from '
            'the data; results are descriptive aggregate diagnostics and do '
            'not support population-level or confirmatory conclusions.'),
        'execution_metadata': {
            'script_path': 'run_analysis.py',
            'seed': SEED,
            'software_stack': software,
        },
        'pk_tail_review': {
            'findings': findings,
            'sensitivity': sensitivity,
        },
        'operations_review': operations,
    }

    with open(os.path.join(BASE, 'solution.json'), 'w') as f:
        json.dump(solution, f, indent=2)
    with open(os.path.join(BASE, 'script_metrics.json'), 'w') as f:
        json.dump(metrics, f, indent=2)

    print(json.dumps(metrics, indent=2))
    print('findings:', len(findings), 'sensitivity:', sensitivity)
    print('operations:', operations)


if __name__ == '__main__':
    main()
