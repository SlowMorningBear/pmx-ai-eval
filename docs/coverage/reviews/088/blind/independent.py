"""Usage: python independent.py INPUT_ROOT OUTPUT_JSON (pandas, numpy, scipy)."""
from pathlib import Path
import json
import sys
import pandas as pd
import numpy as np
from scipy.optimize import least_squares, linprog
from scipy.special import expit, ndtri


def classify(x, y):
    if min(y.sum(), len(y)-y.sum()) < 5:
        return 'INSUFFICIENT'
    if np.linalg.matrix_rank(x) < x.shape[1]:
        return 'RANK_DEFICIENT'
    # Signed margins all >=0, with their sum scalable to >=1 iff separated.
    margins = x * (2*y[:, None]-1)
    lp = linprog(np.zeros(x.shape[1]), A_ub=-np.vstack([margins, margins.sum(axis=0)]),
                 b_ub=-np.r_[np.zeros(len(y)), 1.], bounds=(None, None))
    assert lp.status in (0, 2)
    return 'SEPARATED' if lp.success else 'ESTIMATED'


def fit(endpoint, rows):
    y = rows.outcome.to_numpy(float)
    x = np.column_stack([np.ones(len(y)), rows.log2_auc, (rows.severity-50)/10])
    status = classify(x, y)
    result = dict(endpoint=endpoint, n=len(y), positives=int(y.sum()), status=status,
                  scope='ASSOCIATION_ONLY', **dict.fromkeys(
                      'intercept beta severity_beta se odds_ratio lower upper'.split()))
    if status == 'ESTIMATED':
        def score(b):
            return x.T @ (expit(x@b)-y)

        def info(b):
            eta = x@b
            return x.T @ ((expit(eta)*expit(-eta))[:, None]*x)

        sol = least_squares(score, np.zeros(3), jac=info, method='lm',
                            ftol=1e-13, xtol=1e-13, gtol=1e-13)
        assert sol.success and abs(sol.fun).max() < 1e-9
        a, b, c = sol.x
        se = np.sqrt(np.linalg.inv(info(sol.x))[1, 1])
        width = ndtri(.975)*se
        result.update(intercept=a, beta=b, severity_beta=c, se=se,
                      odds_ratio=np.exp(b), lower=np.exp(b-width), upper=np.exp(b+width))
    return [result]


def records(frame):
    return frame.reset_index().astype(object).replace({np.nan: None}).to_dict('records')


def reconstruct(root, variant):
    data = root/'data'
    def period1(name):
        return pd.read_csv(data/(name+'.csv')).query('PERIOD == 1').set_index('USUBJID', verify_integrity=True)
    def read(name, *dates):
        return pd.read_csv(data/'landmark'/(name+'.csv'), parse_dates=list(dates) or None)
    p = read('participants', 'start_date', 'response_date', 'treated_through', 'safety_through').set_index(
        'subject', verify_integrity=True).sort_index()
    p['arm'] = period1('administration').PRESCRIBED_DOSE_MG
    p['cohort'] = period1('assignment').ANALYSIS_COHORT
    assert len(p)==220 and p[['arm','cohort']].notna().all().all()
    randomized = p.cohort.eq('RANDOMIZED')
    assert p.arm[randomized].value_counts().sort_index().tolist()==[41,43,41,40,37]
    def day(date, start=p.start_date):
        return (date-start).dt.days+1
    p["response"] = p.response.where(day(p.response_date).eq(42))
    assert p.response.dropna().isin([0,1]).all()
    safety_end = day(p.safety_through)
    a = read('administrations','date').set_index('record_id', verify_integrity=True)
    changes = read('corrections').query("status == 'CONFIRMED'").sort_values('revision').drop_duplicates(
        'record_id', keep='last').set_index('record_id')
    cols = ['actual_mg','auc']
    a.loc[changes.index, cols] = changes[cols]
    a['day'] = day(a.date, a.subject.map(p.start_date))
    a['rx'] = a.subject.map(p.arm)
    if variant=='shift_reduction':
        target = a.subject.str.endswith('-0001') & a.day.eq(21)
        assert target.sum()==1 and (a.actual_mg[target]<a.rx[target]).all()
        a.loc[target,'actual_mg'] = a.rx[target]
    g = a.groupby('subject')
    assert not a.duplicated(['subject','day']).any()
    assert g.day.min().eq(1).all() and g.day.max().eq(g.size()).all()
    assert g.size().eq(day(p.treated_through)).all()
    early = a[a.day<=14].groupby('subject')
    modified = a[a.actual_mg!=a.rx].groupby('subject')
    h = pd.DataFrame(dict(assigned_mg=p.arm, treated_days=g.size(), actual_mg_14=early.actual_mg.sum(),
                          actual_mg_total=g.actual_mg.sum(), modified_days=modified.size().reindex(p.index,fill_value=0),
                          first_modified_day=modified.day.min(), auc14=early.auc.sum(min_count=14)), index=p.index)
    h['first_modified_day'] = h.first_modified_day.astype('Int64')
    h['log2_auc'] = np.log2(h.auc14.where(h.auc14>0)/56000)
    events = read('events','onset')
    if variant=='prior_event':
        target = events.subject.str.endswith('-0003') & events.event_id.eq('E0006')
        assert target.sum()==1
        events.loc[target,'onset'] -= pd.Timedelta(days=1)
    events['day'] = day(events.onset, events.subject.map(p.start_date))
    valid = events.grade.ge(3) & events.day.between(1,42) & events.day.le(events.subject.map(safety_end))
    first = events[valid].sort_values(['onset','event_id']).drop_duplicates('subject').set_index('subject').reindex(p.index)
    tables = dict(landmark_history=records(h), landmark_arms=[])
    for endpoint in ['RESPONSE','SAFETY']:
        tests = [~randomized, h.treated_days.lt(14), h.log2_auc.isna()]
        labels = ['LEAD_IN','STOPPED_EARLY','NO_EXPOSURE']
        rows = pd.DataFrame(index=p.index)
        outcome = p.response
        if endpoint=='SAFETY':
            tests.extend([safety_end.lt(14),first.day.le(14)])
            labels.extend(['SHORT_HISTORY','PRIOR_EVENT'])
            rows['first_event_id'] = first.event_id
            rows['first_event_day'] = first.day.astype('Int64')
            outcome = first.day.notna().astype(int).where(first.day.notna() | safety_end.ge(42))
        rows['status'] = np.select(tests,labels,default='ELIGIBLE')
        rows['outcome'] = outcome.where(rows.status.eq('ELIGIBLE')).astype('Int64')
        key = 'landmark_'+endpoint.lower()
        tables[key] = records(rows)
        tables[key+'_model'] = fit(endpoint, rows.join(h.log2_auc).join(p.severity).dropna(subset=['outcome']))
        for arm, group in rows[randomized].groupby(p.arm):
            n = int(group.status.eq('ELIGIBLE').sum())
            obs = int(group.outcome.count())
            yes = int(group.outcome.sum())
            tables['landmark_arms'].append(dict(endpoint=endpoint, assigned_mg=arm, assigned=len(group),
                eligible=n, observed=obs, positives=yes, missing=n-obs, lower=yes/n if n else None,
                upper=(yes+n-obs)/n if n else None))
    return tables


if __name__=='__main__':
    root, output = map(Path, sys.argv[1:])
    y = np.repeat([0,1],5)
    design = np.column_stack([np.ones(10), np.arange(10), np.tile(np.arange(5),2)])
    assert classify(design,y)=='SEPARATED'
    assert classify(np.ones((10,3)),y)=='RANK_DEFICIENT'
    design[:,1] = [-1,-1,0,0,0,0,0,0,1,1]
    assert classify(design,y)=='SEPARATED'
    results = {k: reconstruct(root,k) for k in ('baseline','shift_reduction','prior_event')}
    base = results['baseline']
    for k in base:
        if k!='landmark_history':
            assert base[k]==results['shift_reduction'][k]
        if 'safety' not in k and k!='landmark_arms':
            assert base[k]==results['prior_event'][k]
    assert sum(x!=y for x,y in zip(base['landmark_history'],results['shift_reduction']['landmark_history']))==1
    pairs = [(x,y) for x,y in zip(base['landmark_safety'],results['prior_event']['landmark_safety']) if x!=y]
    (before,after), = pairs
    assert before['first_event_day']==15 and before['outcome']==1
    assert after['first_event_day']==14 and after['status']=='PRIOR_EVENT' and after['outcome'] is None
    output.write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
