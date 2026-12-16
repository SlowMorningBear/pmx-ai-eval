#!/usr/bin/env python3
"""Reproduce the exposure screen, all-period review and independent oral PK analysis."""
from pathlib import Path
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from functools import lru_cache
import json
import math
import platform
import numpy as np
import pandas as pd
import scipy
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import log_ndtr, logsumexp, ndtr, roots_legendre, roots_hermitenorm

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
PLAN = json.loads((ROOT / 'docs/analysis_plan.json').read_text())
MODEL = json.loads((ROOT / 'docs/model_plan.json').read_text())['analysis']
INT = MODEL['integration']
PARAMS = MODEL['parameters']
LOG2PI = math.log(2*math.pi)


def read_substudy(scenario, scope):
    subjects, samples, adj = [pd.read_csv(DATA / 'model' / f'poppk_{key}.csv', float_precision='round_trip')
                              for key in ('subjects', 'samples', 'adjudication')]
    for df, key in [(subjects,'dose'),(subjects,'weight'),(subjects,'renal'),
                    (samples,'elapsed'),(samples,'concentration'),(samples,'lloq')]:
        measure = 'concentration' if key == 'lloq' else key
        factor = df[measure+'_unit'].map(MODEL['units'][measure])
        assert factor.notna().all()
        df[key] = df[key+'_value'] * factor
    obs = samples.merge(adj, on='sample_id', how='left', validate='1:1')
    obs = obs.merge(subjects, on='subject_id', validate='m:1')
    valid = (obs.action != 'EXCLUDE') & obs.assay_status.isin(['Q','BLQ'])
    for row in obs[~valid].itertuples():
        scope('sample:'+row.sample_id, 'EXCLUDED_'+row.reason if row.action == 'EXCLUDE' else 'MISSING_ASSAY_RESULT')
    clock = obs.action.eq('CLOCK')
    for i in obs.index[clock]:
        scope('clock:'+obs.at[i,'sample_id'], 'APPLIED_'+scenario.upper()+'_CLOCK' if valid[i]
              else 'CLOCK_WITHOUT_ELIGIBLE_ASSAY_RESULT')
    obs.loc[clock,'elapsed'] = obs.loc[clock,scenario+'_elapsed_h']
    obs = obs[valid].copy()
    obs['q'] = obs.assay_status.eq('Q')
    design = MODEL['training_support']
    excluded = []
    for subject in subjects.itertuples():
        group = obs[obs.subject_id == subject.subject_id]
        if group.empty or (subject.partition == 'train' and
                           (len(group)<design['minimum_samples_per_subject'] or
                            group.q.sum()<design['minimum_quantifiable_per_subject'])):
            scope('subject:'+subject.subject_id, 'EXCLUDED_INSUFFICIENT_ELIGIBLE_SAMPLES')
            excluded.append(subject.subject_id)
    obs = obs[~obs.subject_id.isin(excluded)].sort_values(['subject_id','sample_id'])
    train = obs[obs.partition == 'train']
    holdout = obs[obs.partition == 'holdout'].copy()
    early = train.elapsed <= design['maximum_early_time_h']
    late = train.elapsed >= design['minimum_late_time_h']
    supported = True
    for label, group in [('training', train), ('early_quantifiable', train[early & train.q]),
                         ('late_quantifiable', train[late & train.q]), ('early_censored', train[early & ~train.q])]:
        n = group.subject_id.nunique()
        ok = n >= design['minimum_subjects' if label == 'training' else 'minimum_subjects_per_window']
        scope('support:'+label+'_subjects', 'SUPPORTED' if ok else 'INSUFFICIENT', int(n))
        supported &= ok
    scope('training_samples','TRAINING_SAMPLES',len(train))
    scope('training_blq_samples','TRAINING_BLQ_SAMPLES',int((~train.q).sum()))
    scope('bioavailability','APPARENT_ORAL_PARAMETERS_ONLY')
    scope('random_effects','CLEARANCE_RANDOM_EFFECT_ONLY')
    return train, holdout, supported


def bateman(rate, tau, ka):
    delta = ka - rate
    # Evaluate from the slower exponential to avoid overflow, including coincident rates.
    d = np.abs(delta)
    scale = -np.expm1(-d*tau)
    return ka * np.exp(-np.minimum(rate,ka)*tau) * np.divide(
        scale, d, out=np.broadcast_to(tau,scale.shape).copy(), where=d>0)


@lru_cache(None)
def legendre(n):
    return roots_legendre(n)


class Profiles:
    """Each row maps to a subject, whose eta is shared across all its observations."""
    def __init__(self, frame):
        self.idx, ids = pd.factorize(frame.subject_id)
        self.n = len(ids)
        self.first = np.r_[0, np.flatnonzero(np.diff(self.idx))+1]
        assert self.first.size == self.n
        self.q = frame.q.to_numpy()[:,None]
        self.time = frame.elapsed.to_numpy()[:,None]
        self.dose = frame.dose.to_numpy()[:,None]
        self.limit = np.log(frame.lloq.to_numpy()[:,None])
        self.target = np.log(np.where(frame.q,frame.concentration,frame.lloq))[:,None]

    def log_conc(self, theta, eta):
        cl, ka, omega, sigma, vc, q, lag = np.exp(theta)
        k10 = cl/vc * np.exp(eta)
        k12 = q/vc
        k21 = q/MODEL['fixed_parameters']['vp_over_f_l']
        s = k10 + k12 + k21
        alpha = .5*(s + np.sqrt(s*s - 4*k10*k21))
        beta = k10*k21/alpha
        a = ((alpha-k21)/(alpha-beta))[self.idx]
        tau = np.maximum(0, self.time-lag)
        c = self.dose/vc * (a*bateman(alpha[self.idx],tau,ka) + (1-a)*bateman(beta[self.idx],tau,ka))
        return np.log(c + MODEL['assay_floor_mg_l'])

    def joint(self, theta, eta):
        omega, sigma = np.exp(theta[2:4])
        z = (self.target - self.log_conc(theta,eta))/sigma
        contributions = -.5*(z*z + LOG2PI) - theta[3]
        cens = ~self.q[:,0]
        contributions[cens] = log_ndtr(z[cens])
        return np.add.reduceat(contributions,self.first,axis=0) - .5*((eta/omega)**2+LOG2PI) - theta[2]

    def location(self, theta):
        # Start each local integration at an approximate posterior mode.
        lo, hi = INT['eta_bounds']
        grid = np.linspace(lo,hi,INT['posterior_grid_nodes'])
        j = self.joint(theta,np.broadcast_to(grid,(self.n,len(grid))))
        mode = grid[j.argmax(axis=1)]
        for step in (.03, .003):
            left, mid, right = self.joint(theta,mode[:,None]+np.array([-step,0.,step])).T
            curvature = np.maximum((2*mid-left-right)/step**2,1.)
            mode = np.clip(mode+np.clip((right-left)/(2*step*curvature),-.15,.15),lo,hi)
        return mode, 1/np.sqrt(curvature)

    def marginal(self, theta, nodes):
        mode, sd = self.location(theta)
        lo, hi = INT['eta_bounds']
        lower = np.maximum(lo, mode - 10*sd)
        upper = np.minimum(hi, mode + 10*sd)
        x, w = legendre(nodes)
        half = (upper-lower)[:,None]/2
        eta = lower[:,None] + half*(1+x)
        return logsumexp(self.joint(theta,eta)+np.log(w*half),axis=1)

    def predict(self, theta):
        x,w = roots_hermitenorm(INT['prediction_nodes'])
        w /= np.sqrt(2*np.pi)
        omega, sigma = np.exp(theta[2:4])
        mu = self.log_conc(theta,np.broadcast_to(x*omega,(self.n,len(x))))
        return np.exp(mu+sigma*sigma/2) @ w, ndtr((self.limit-mu)/sigma) @ w


def validate(theta, train, profiles):
    approx = profiles.marginal(theta,INT['refine_nodes'])
    modes, widths = profiles.location(theta)
    omega = np.exp(theta[2])
    lo, hi = INT['validation_eta_sd_bounds']
    errors = []
    for i, (_, df) in enumerate(train.groupby('subject_id',sort=False)):
        subject = Profiles(df)
        def f(z):
            joint = subject.joint(theta, np.array([[z*omega]]))[0,0]
            return omega * math.exp(joint-approx[i])
        splits = (modes[i]+widths[i]*np.arange(-6,7,3))/omega
        ratio = quad(f,lo,hi,points=splits,epsabs=1e-10,epsrel=1e-10)[0]
        errors.append(abs(math.log(ratio)))
    return max(errors)


def hessian(f,x,h=1e-4):
    increments = np.eye(len(x))*h
    hess = np.empty((len(x),len(x)))
    center = f(x)
    for i, u in enumerate(increments):
        hess[i,i] = (f(x+u)-2*center+f(x-u))/h**2
        for j,v in enumerate(increments[:i]):
            hess[i,j] = hess[j,i] = (f(x+u+v)-f(x+u-v)-f(x-u+v)+f(x-u-v))/(4*h*h)
    return hess


def fit(train,supported):
    estimates = dict(MODEL['fixed_parameters'])
    errors = {}
    unavailable = 'NOT_AVAILABLE'
    if not supported:
        return None, estimates, errors, 'INSUFFICIENT_TRAINING_DESIGN', unavailable
    profiles = Profiles(train)
    starts = np.log([spec['starts'] for spec in PARAMS.values()]).T
    bounds = np.log([spec['bounds'] for spec in PARAMS.values()])
    def objective(theta, nodes=INT['refine_nodes']):
        return -profiles.marginal(theta,nodes).sum()
    results = []
    for i,start in enumerate(starts,1):
        result = minimize(objective,start,args=(INT['fit_nodes'],),method='L-BFGS-B',
                          bounds=bounds, options={'ftol':1e-11,'maxls':45})
        result = minimize(objective,result.x,method='L-BFGS-B',bounds=bounds,
                          options={'ftol':1e-12,'maxls':50})
        print('Start',i, result.success,result.fun,np.exp(result.x),result.message,flush=True)
        estimates[f'start_{i}_negative_log_likelihood'] = result.fun
        if result.success:
            results.append(result)
    if not results:
        return None, estimates, errors, 'OPTIMIZATION_FAILED', unavailable
    best = min(results,key=lambda r:r.fun)
    theta = best.x
    estimates['train_negative_log_likelihood'] = best.fun
    error = validate(theta,train,profiles)
    estimates['integration_max_abs_subject_loglik_error'] = error
    if error > INT['maximum_loglik_error']:
        return None, estimates, errors, 'QUADRATURE_CHECK_FAILED', unavailable
    estimates.update(zip(PARAMS,np.exp(theta)))
    if np.min(np.abs(bounds-theta[:,None])) <= 1e-5:
        info = 'AT_PARAMETER_BOUND'
    else:
        H = hessian(objective,theta)
        if np.linalg.eigvalsh(H).min() <= 0:
            info = 'INFORMATION_NOT_POSITIVE_DEFINITE'
        else:
            info = 'INTERIOR_POSITIVE_INFORMATION'
            cov = np.linalg.inv(H)
            sd = np.sqrt(np.diag(cov))
            errors.update(zip(PARAMS,np.exp(theta)*sd))
            estimates['information_condition_number'] = np.linalg.cond(H)
            estimates['lag_q_correlation'] = cov[6,5]/sd[6]/sd[5]
    return theta, estimates, errors, 'MODEL_FITTED', info


def model_evidence(evidence, scenario):
    def scope(item,code,count=None):
        evidence['model_scope'].append(dict(scenario=scenario,item=item,code=code,count=count))
    def prediction(stratum,metric,value):
        evidence['model_prediction'].append(dict(scenario=scenario,stratum=stratum,metric=metric,value=value))
    train, holdout, supported = read_substudy(scenario,scope)
    theta, estimates, errors, status, info = fit(train,supported)
    scope('fit_status',status)
    scope('observed_information',info)
    for name in MODEL['reported_parameters']:
        code = 'OUTSIDE_DECLARED_MODEL'
        if name in PARAMS:
            code = 'ESTIMATED' if theta is not None else 'ESTIMATE_UNAVAILABLE'
        elif name in MODEL['fixed_parameters']:
            code = 'FIXED_BY_DESIGN'
        scope('parameter:'+name,code)
    for name in MODEL['reporting']['model_fit']['terms']:
        evidence['model_fit'].append(dict(scenario=scenario,term=name,estimate=estimates.get(name),
                                          standard_error=errors.get(name)))
    available = theta is not None and len(holdout)>0
    if available:
        holdout['mean_c'],holdout['prob'] = Profiles(holdout).predict(theta)
    for row in holdout.itertuples():
        prediction('sample:'+row.sample_id, 'population_mean_mg_l', row.mean_c if available else None)
        prediction('sample:'+row.sample_id, 'probability_blq', row.prob if available else None)
    a,b = MODEL['prediction_window_breaks_h']
    t = holdout.elapsed
    for label, group in [('all',holdout),('early',holdout[t<=a]),('middle',holdout[(t>a)&(t<=b)]),
                         ('late',holdout[t>b])]:
        scope('prediction:'+label+':subjects','HOLDOUT_SUBJECTS',int(group.subject_id.nunique()))
        scope('prediction:'+label+':samples','HOLDOUT_SAMPLES',len(group))
        nll = predicted = rmse = None
        if available and len(group):
            nll = -Profiles(group).marginal(theta,INT['prediction_nodes']).mean()
            predicted = group.prob.mean()
            q = group[group.q]
            if len(q):
                sq = np.log(q.concentration/q.mean_c)**2
                rmse = np.sqrt(sq.groupby(q.subject_id).mean()).mean()
        prediction(label,'mean_subject_negative_log_likelihood',nll)
        prediction(label,'mean_subject_log_rmse',rmse)
        prediction(label,'mean_predicted_blq_fraction',predicted)
        prediction(label,'observed_blq_fraction',(~group.q).mean() if len(group) else None)


def gm(values):
    return float(np.exp(np.log(values).mean())) if len(values) else None


def integrate(times, concentrations, end=None):
    """Clip the final interval using its interpolation rule."""
    area = 0.
    for t0,t1,c0,c1 in zip(times,times[1:],concentrations,concentrations[1:]):
        if end is not None and t0>=end:
            break
        if t1<=t0:
            continue
        dt = (t1 if end is None else min(t1,end)) - t0
        if c0 > c1 > 0:
            slope = math.log(c1/c0)/(t1-t0)
            area += c0*math.expm1(slope*dt)/slope
        else:
            area += dt*(c0 + .5*(c1-c0)*dt/(t1-t0))
    return area


def profile(records, findings, tails):
    # Columns are actual hour, nominal hour, BLQ flag, numeric concentration.
    measured = sorted((t,n,c) for t,n,b,c in records if not b and t>0 and n>0 and c>0)
    if not measured:
        return None,None
    peak = max(c for t,n,c in measured)
    peak_i = next(i for i,x in enumerate(measured) if x[2] == peak)
    peak_t = measured[peak_i][0]
    def flag(pair,signal,rationale):
        findings.append(dict(earlier_nominal_h=pair[0][1],later_nominal_h=pair[1][1],
                             signal=signal,action='RETAIN_AND_REVIEW',rationale=rationale))
    nominal = sorted(measured,key=lambda x:(x[1],x[0]))
    for p,q in zip(nominal,nominal[1:]):
        if p[1] < q[1] and p[0] > q[0]:
            flag((p,q),'SAMPLE_ORDER_INVERSION',
                 f'Recorded times decrease from {p[0]} to {q[0]} h in nominal order. Timing remains unresolved.')
    capped = [x[2] for x in measured]
    changed = False
    for i,(p,q) in enumerate(zip(measured,measured[1:]),1):
        if (q[0] > p[0] > peak_t and q[2]>=1.5*p[2] and
            q[2]-p[2] >= max(PLAN['lloq_ng_ml'],.02*peak)):
            flag((p,q),'POST_PEAK_RISE',
                 f'After the {peak_t} h peak of {peak:g} ng/mL, concentration rose from {p[2]} to {q[2]} ng/mL. Cause unconfirmed.')
            capped[i] = p[2]
            changed = True
    if changed:
        times = [x[0] for x in measured[peak_i:]]
        tails.append((integrate(times,[x[2] for x in measured[peak_i:]]),
                      integrate(times,capped[peak_i:])))
    end = PLAN['exposure_window_h']
    if measured[-1][0]<end:
        return peak,None
    points = {}
    for t,n,blq,c in records:
        if blq and t<measured[0][0]:
            c = 0.
        elif blq or not np.isfinite(c) or c<0:
            continue
        points.setdefault(t,[]).append(c)
    points.setdefault(0.,[0.])  # Isolated single dose, no carryover, only if predose absent.
    times = sorted(points)
    return peak,integrate(times,[sum(points[t])/len(points[t]) for t in times],end)


def exposure():
    keys = ['USUBJID','PERIOD']
    ledger = pd.read_csv(DATA/'assignment.csv').merge(pd.read_csv(DATA/'administration.csv'),
                                                      on=keys,validate='1:1')
    raw = pd.read_csv(DATA/'raw_edc_extract.csv').rename(columns={
        'Subj_Identifier':'USUBJID','Period_Num':'PERIOD','Nom_Hr':'NOMTIME'})
    raw = raw[raw.Ev_Flag==0].merge(ledger[keys+['ASSIGNED_TREATMENT']],on=keys,validate='m:1',how='left')
    assert raw.ASSIGNED_TREATMENT.notna().all()
    adj = pd.read_csv(DATA/'sample_adjudication.csv')
    raw = raw.merge(adj,on=keys+['NOMTIME'],how='left',validate='m:1')
    discard = raw.DECISION.eq('EXCLUDE_SAMPLE')
    exclusions = [dict(usubjid=r.USUBJID,period=r.PERIOD,nominal_h=r.NOMTIME,
                       defect_type='SPECIMEN_IDENTITY_DISCREPANCY',action_taken=r.DECISION,
                       rationale=r.SOURCE+' — '+r.REASON) for r in raw[discard].itertuples()]
    ops = dict(n_assigned_subjects=ledger.USUBJID.nunique(),
               n_randomized_subjects=ledger[ledger.ANALYSIS_COHORT=='RANDOMIZED'].USUBJID.nunique(),
               n_exploratory_subjects=ledger[ledger.ANALYSIS_COHORT=='EXPLORATORY_LEAD_IN'].USUBJID.nunique(),
               n_documented_dose_modifications=int((ledger.ADMINISTERED_DOSE_MG!=ledger.PRESCRIBED_DOSE_MG).sum()),
               n_confirmed_samples_excluded=len(exclusions),
               n_assigned_treatment_discrepancies=int((raw.Trt_Arm_Raw!=raw.ASSIGNED_TREATMENT).sum()))
    raw = raw[~discard].copy()
    raw['c'] = pd.to_numeric(raw.CONC_ng_mL,errors='coerce')
    assert raw.c[raw.LLOQ_Flag_Raw==0].notna().all()
    assert raw[raw.LLOQ_Flag_Raw==0].Mdv_Flag.eq(0).all()
    outcomes,findings,tails = {},[],[]
    for (sid,period),df in raw.groupby(keys):
        records = list(zip(df.Act_Time_hr,df.NOMTIME,df.LLOQ_Flag_Raw,df.c))
        flags = []
        peak,area = profile(records,flags,tails)
        findings.extend(dict(usubjid=sid,period=int(period),**flag) for flag in flags)
        outcomes[sid,period] = (peak,area,df.BodyWt_kg.iloc[0],df.CrCL_mL_min.iloc[0])
    tail = dict(findings=findings,sensitivity=dict(n_profiles=len(tails),
                observed_tail_auc_gmean_h_ng_ml=gm([v[0] for v in tails]),
                capped_tail_auc_gmean_h_ng_ml=gm([v[1] for v in tails])))
    window,screen,amounts = [],[],{}
    for r in ledger[ledger.PERIOD==1].itertuples():
        peak,area,wt,renal = outcomes.get((r.USUBJID,1),(None,)*4)
        eligible = r.ANALYSIS_COHORT!='EXPLORATORY_LEAD_IN' and r.ADMINISTERED_DOSE_MG>0
        window.append(dict(usubjid=r.USUBJID,assigned_cohort=r.ANALYSIS_COHORT,
                           eligible_cmax=eligible and peak is not None and peak>0,
                           eligible_window_auc=eligible and area is not None))
        if eligible and area is not None and area>0:
            normalized = area/r.ADMINISTERED_DOSE_MG
            amounts.setdefault(r.ASSIGNED_TREATMENT,[]).append((normalized,
                              r.ADMINISTERED_DOSE_MG==r.PRESCRIBED_DOSE_MG))
            if wt>0 and renal>0:
                screen.append((normalized,wt/70,renal/90))
    ops['n_primary_evaluable_first_period_auc_window'] = sum(w['eligible_window_auc'] for w in window)
    ops['n_primary_evaluable_first_period_cmax'] = sum(w['eligible_cmax'] for w in window)
    dose = []
    for trt,values in sorted(amounts.items()):
        observed = [v for v,m in values]
        matched = [v for v,m in values if m]
        dose.append(dict(assigned_treatment=trt,n_observed=len(observed),n_dose_matched=len(matched),
                         observed_gmean_auc_per_mg=gm(observed),dose_matched_gmean_auc_per_mg=gm(matched),
                         dose_match_ratio=gm(matched)/gm(observed) if matched else None))
    y,w,c = np.log(np.array(screen).reshape(-1,3)).T
    X = np.column_stack((np.ones(len(y)),w,c))
    rank = int(np.linalg.matrix_rank(X)) if len(y) else 0
    corr = np.corrcoef(w,c)[0,1] if len(y)>1 and w.std()>0 and c.std()>0 else None
    bw = bc = rmse = None
    if len(y)>=10 and rank==3:
        beta = np.linalg.lstsq(X,y,rcond=None)[0]
        bw,bc = beta[1:]
        rmse = np.sqrt(np.mean((y-X@beta)**2))
    ols = dict(model='LOG_AUC_PER_MG',subjects=len(y),design_rank=rank,log_weight_crcl_correlation=corr,
               weight_coefficient=bw,crcl_coefficient=bc,residual_log_rmse=rmse)
    metrics = dict(n_evaluable_window_auc=len(y),gmean_auc_window_per_mg=gm([s[0] for s in screen]),
                   log_crcl_exposure_association_adjusted_for_log_wt=bc,
                   model_scope='DESCRIPTIVE_POPULATION_EXPOSURE_SCREEN')
    evidence = dict(window_analysis_set=window,covariate_screen_fit=[ols],dose_match_sensitivity=dose,
                    model_scope=[],model_fit=[],model_prediction=[])
    return dict(task_id=PLAN['task_id'],metrics=metrics,operations_review=ops,data_exclusion_log=exclusions,
                pk_tail_review=tail,benchmark_evidence=evidence)


def main():
    result = exposure()
    evidence = result['benchmark_evidence']
    for scenario in MODEL['scenarios']:
        model_evidence(evidence,scenario)
    result['assumptions_and_deviations'] = [
        'Treat periods as isolated oral doses without carryover. Use period 1 for the screen and all periods for unresolved signals. Use ledger assignment and actual administered mg, including dose modifications.',
        'Use recorded elapsed hours, measured predose anchors (including positive values), and linear-up/log-down interpolation to 24 h. Count only quantified postdose results for coverage. Use LLOQ_Flag_Raw for all BLQ encodings, with zero before the first quantified postdose value and omission thereafter.',
        'Keep unresolved order inversions and post-peak rises unchanged. Capping uses the prior observed concentration only in the separate paired sensitivity analysis.',
        'The screen uses natural logs of AUC in h·ng/mL per administered mg, weight in kg relative to 70, and CRCL in mL/min relative to 90.',
        'Fit the separate two-compartment lag substudy under both documented clocks. Use subject-level censored likelihoods and adaptive Gauss-Legendre quadrature with independent standardized-eta integration checks. Use marginal population predictions for holdout subjects.',
        'Vp/F is fixed at 29 L. Oral data support apparent parameters only. Absolute bioavailability, separate systemic parameters, additional random effects and correlations, and covariate exponents are outside this substudy.'
    ]
    slope = result['metrics']['log_crcl_exposure_association_adjusted_for_log_wt']
    result['regulatory_conclusion'] = (
        f'The weight-adjusted log CRCL coefficient was {slope:.4f} in this synthetic descriptive exposure screen. '
        'This association with a renal proxy cannot establish causality or justify dose adjustment. '
        'The separate population model assesses prediction under the specified single-dose design only.')
    result['execution_metadata'] = dict(script_path=Path(__file__).name,seed=PLAN['seed'],
        software_stack=f'Python {platform.python_version()}, NumPy {np.__version__}, pandas {pd.__version__}, SciPy {scipy.__version__}')
    for filename,obj in [('solution.json',result),('script_metrics.json',result['metrics'])]:
        (ROOT/filename).write_text(json.dumps(obj,allow_nan=False,indent=2,ensure_ascii=False)+'\n')
    print(result['metrics'], result['operations_review'], result['pk_tail_review']['sensitivity'])


if __name__ == '__main__':
    main()
