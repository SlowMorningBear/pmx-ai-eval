import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import odeint
from scipy.optimize import least_squares
from scipy.special import log_ndtr


def solve(root):
    plan = json.loads((root / 'docs/model_plan.json').read_text())
    result = {section: [] for section in plan['model_sections']}
    p = SimpleNamespace(**plan['fixed_parameters'])
    signaling = plan['model_id'] == 'signaling_feedback'
    endpoints = plan['prediction_endpoints']
    grid = sorted(plan['profile_grid'])
    audit = plan['forecast_audit']
    targets = [(k['schedule_id'], k['time']) for k in plan['prediction_targets']]
    audits = [(s,t) for s in audit['schedules'] for t in audit['times']]

    def ledger(name):
        with (root / 'data/model' / ('qsp_' + name + '.csv')).open() as f:
            yield from csv.DictReader(f)

    windows = defaultdict(list)
    for r in ledger('schedule'):
        windows[r['schedule_id']].append(tuple(float(r[k]) for k in ('start','end','level')))

    obs = []
    positives = {e:set() for e in plan['calibration_endpoints']}
    for r in ledger('calibration'):
        s,t,e,status = r['schedule_id'],float(r['time']),r['endpoint'],r['status']
        if s not in plan['calibration_schedules'] or e not in positives or (s,t) in targets:
            continue
        if status not in ('QUANTIFIED','BELOW_LIMIT'):
            continue
        censored = status == 'BELOW_LIMIT'
        if not censored and t > 0:
            positives[e].add(t)
        value = float(r['assay_limit' if censored else 'reported_value'])
        obs.append(((s,t,e),censored,value,float(r['measurement_sd'])))
    nc = sum(r[1] for r in obs)

    def prepare(keys):
        times = defaultdict(set)
        for s,t in keys:
            times[s].add(t)
        segments = {}
        for s,ts in times.items():
            stop = max(ts)
            breaks = sorted({0,stop} | {t for a,b,_ in windows[s] for t in (a,b) if 0<t<stop})
            segments[s] = []
            for left,right in zip(breaks,breaks[1:]):
                level = sum(v for a,b,v in windows[s] if a<=left<b)
                steps = sorted({left,right} | {t for t in ts if left<t<right})
                segments[s].append((steps,level/(p.EC50+level)))
        return segments

    def simulate(segments, a,b,g):
        if signaling:
            initial = (1.,1.,1.)
            def rhs(y,t,q):
                u,d,f = y
                return (a*((1+p.gain)*(1-p.Imax*q)/(1+p.gain*f)-u),b*(u-d),g*(u-f))
            def read(y):
                return y[:2]
        else:
            initial = (1-g,g,1.)
            scale = 1-g+p.relative_biomarker*g
            def rhs(y,t,q):
                x,r,m = y
                growth = 1-(x+r)/p.capacity
                return ((p.growth_sensitive*growth-a*q)*x,
                        (p.growth_less_responsive*growth-p.relative_kill*a*q)*r,
                        b*((x+p.relative_biomarker*r)/scale-m))
            def read(y):
                x,r,m = y
                return (x+r,m,r/(x+r))

        values = {}
        for s,parts in segments.items():
            y = initial
            for e,v in zip(endpoints,read(y)):
                values[s,0,e] = v
            for times,q in parts:
                states = odeint(rhs,y,times,args=(q,),rtol=1e-11,atol=1e-13,mxstep=5000)
                for t,y in zip(times[1:],states[1:]):
                    for e,v in zip(endpoints,read(y)):
                        values[s,t,e] = float(v)
        return values

    calibration = prepare([key[:2] for key,*_ in obs])
    def residual(x,g):
        values = simulate(calibration,*x,g)
        residuals = []
        for key,censored,value,sd in obs:
            z = (value-values[key])/sd
            residuals.append(np.sqrt(-2*log_ndtr(z)) if censored else z)
        return residuals

    fits = {}
    best = None
    kept = []
    assessment = 'INSUFFICIENT_CALIBRATION'
    if all(len(ts)>=2 for ts in positives.values()):
        for g in grid:
            fit = least_squares(residual,plan['initial'],args=(g,),
                                bounds=(plan['lower'],plan['upper']),
                                jac='3-point',diff_step=2e-5,ftol=1e-12,
                                xtol=1e-11,gtol=1e-10,max_nfev=500)
            if not fit.success:
                assessment = 'FIT_FAILED'
                break
            fits[g] = (*fit.x.tolist(),g,float(2*fit.cost))
        else:
            best = min(grid,key=lambda g:fits[g][3])
            kept = [g for g in grid if fits[g][3]-fits[best][3]<=plan['profile_delta']]
            touches = grid[0] in kept or grid[-1] in kept
            assessment = 'PROFILE_TOUCHES_GRID_BOUND' if touches else 'PROFILE_INTERIOR_ON_GRID'

    result['model_scope'].append(dict(model_id=plan['model_id'],context=plan['context'],
                                      profile_assessment=assessment))
    for g in grid:
        a,b,_,dev = fits[g] if kept else (None,)*4
        result['model_profile'].append(dict(grid=g,first=a,second=b,deviance=dev,
                                            retained=(g in kept if kept else None)))

    def summary(values,estimate=None):
        return dict(estimate=values.get(best,estimate), support_min=min(values.values(),default=None),
                    support_max=max(values.values(),default=None))

    for i,name in enumerate(plan['parameter_names']):
        result['model_fit'].append(dict(statistic=name,**summary({g:fits[g][i] for g in kept})))
    stats = dict(objective_deviance=fits[best][3] if kept else None,
                 supported_grid_points=len(kept) or None,
                 quantified_rows=len(obs)-nc,censored_rows=nc)
    for name,value in stats.items():
        result['model_fit'].append(dict(statistic=name,**summary({},value)))

    forecasts = prepare(targets+audits)
    trajectories = {g:simulate(forecasts,*fits[g][:3]) for g in kept}
    for s,t in targets+audits:
        for e in endpoints:
            key = dict(schedule_id=s,time=t,endpoint=e)
            values = {g:trajectories[g][s,t,e] for g in kept}
            if (s,t) in targets:
                result['model_prediction'].append(dict(**key,**summary(values)))
                continue
            low_grid = min(kept,key=values.get,default=None)
            high_grid = max(kept,key=values.get,default=None)
            low,high = values.get(low_grid),values.get(high_grid)
            result['model_envelope'].append(dict(**key,low=low,high=high,
                                                  low_grid=low_grid,high_grid=high_grid))
            decision = 'UNAVAILABLE'
            if kept:
                decision = 'QUALIFIED' if high-low<=audit['maximum_width'][e] else 'WITHHOLD'
            result['model_release'].append(dict(**key,decision=decision,
                                                 estimate=values[best] if decision=='QUALIFIED' else None))
    return result


if __name__ == '__main__':
    Path(sys.argv[2]).write_text(json.dumps(solve(Path(sys.argv[1])),allow_nan=False,indent=2)+'\n')
