"""Nine independent refits with two specified source corrections applied in memory."""
from pathlib import Path
from nominal import HERE, CAL, TEST, simulate
import csv
import json
from itertools import product
from types import SimpleNamespace
import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.special import ndtr


def limits(x, sd):
    if np.all(x == 0):
        return 0., 0.
    assert np.all(x > 0)
    mu = np.log(x)

    def quantile(q):
        root = brentq(lambda z: ndtr((z-mu)/sd).mean()-q, mu.min()-9*sd, mu.max()+9*sd)
        return np.exp(root)
    return quantile(.05), quantile(.95)


def run(case):
    root = Path('tasks')/f'd7_tierc_{case}'
    plan = json.loads((root/'docs/model_plan.json').read_text())
    fit = plan['fit']
    grid = plan['holdout_times_h']
    other = 'HOLDOUT_02'

    def accepted(table, scenario):
        with (root/'data/model'/f'pbpk_{table}.csv').open() as file:
            return [r for r in csv.DictReader(file) if r['scenario_id']==scenario
                    and r['record_status']=='ACCEPTED']

    def inputs(scenario):
        phys = {r['parameter']:r['value'] for r in accepted('physiology',scenario)}
        if case == 179 and scenario == other:
            phys['liver_partition'] = 1.90
        assert phys.keys() == plan['physiology_units'].keys()
        events = {}
        source = accepted('events',scenario)
        for kind, n in plan['scenarios'][scenario]['event_counts'].items():
            indexes = sorted(int(r['event_index']) for r in source if r['event_type']==kind)
            assert indexes == list(range(1,n+1))
        for r in source:
            if case == 180 and scenario == other and r['event_type']=='MEAL' and r['event_index']=='2':
                r['actual_time_h'] = 16.25
            events.setdefault(float(r['actual_time_h']),[]).append(r)
        return {k:float(v) for k,v in phys.items()}, events

    scenarios = [CAL, TEST, other]
    raw = {s:inputs(s) for s in scenarios}
    obs = [(float(r['actual_time_h']), r['endpoint'], float(r['value']))
           for r in accepted('observations',CAL) if r['value'] and r['actual_time_h']]
    obs = [(t,k,v) for t,k,v in obs if np.isfinite([t,v]).all() and v>0]
    train = {t for t,k,v in obs}
    unc = plan['uncertainty']
    factors = unc['factors']
    levels = list(product(factors['liver_flow_l_h'],factors['liver_partition']))
    assert len(levels) == 9
    predictions = {s:[] for s in scenarios[1:]}
    checks, event_rows = [], []
    for flow, part in levels:
        def adjusted(s):
            phys, events = raw[s]
            p = SimpleNamespace(**phys)
            p.liver_flow_l_h *= flow
            p.liver_partition *= part
            return p, events

        def objective(theta):
            rows, _ = simulate(*adjusted(CAL), train, theta)
            return np.log([rows[t][k]/v for t,k,v in obs])

        result = least_squares(objective, fit['initial'], bounds=fit['bounds'],
                               jac='3-point', diff_step=3e-5, x_scale='jac',
                               ftol=1e-11, xtol=1e-11, gtol=1e-10)
        assert result.success
        audit = dict(flow=flow, partition=part, theta=result.x.tolist(),
                     log_rmse=np.sqrt(np.mean(result.fun**2)))
        for s in scenarios:
            p, ev = adjusted(s)
            times = train if s == CAL else set(grid)
            rows, jumps = simulate(p, ev, times | set(ev), result.x)
            if (flow,part)==(1,1):
                other_rows, _ = simulate(p, ev, times | set(ev), result.x, crosscheck=True)
                error = max(abs(row[k]-other_rows[t][k]) for t,row in rows.items() for k in row)
                if s != CAL:
                    for jump in jumps:
                        post = other_rows[jump["time_h"]]
                        event_rows.append(dict(source_id=jump["source_id"], scenario_id=s,
                            actual_time_h=jump["time_h"], gut_delta_mg=jump["gut_delta_mg"],
                            bile_delta_mg=jump["bile_delta_mg"], fecal_delta_mg=jump["fecal_delta_mg"],
                            liver_mg=post["liver_mg"], plasma_mg_l=post["plasma_mg_l"]))
                assert error < 1e-6
                audit[s+"_dop853_max_difference"] = error
            assert sorted(j['time_h'] for j in jumps)==sorted(t for t in ev for r in ev[t])
            for t, row in rows.items():
                dose = sum(float(r['dose_mg']) for u in ev if u<=t
                           for r in ev[u] if r['event_type']=='DOSE')
                assert row['dose_to_date_mg']==dose
            audit[s] = dict(jumps=len(jumps), max_abs_mass_residual_mg=max(
                abs(r['mass_residual_mg']) for r in rows.values()))
            if s != CAL:
                predictions[s].append(rows)
            elif (flow,part)==(1,1):
                stats = dict(zip(fit['parameter_names'],result.x), analysis_id=CAL,
                             calibration_rows=len(obs), log_rmse=audit['log_rmse'],
                             max_training_mass_residual_mg=max(abs(rows[t]['mass_residual_mg']) for t in train))
                if case==180:
                    stats['first_meal_recycling_product']=result.x[1]*p.meal_emptying_fraction
        checks.append(audit)
        print(case, flow, part, audit['log_rmse'],flush=True)

    points = []
    for scenario, runs in predictions.items():
        for t in grid:
            def values(key):
                return np.array([run[t][key] for run in runs]).reshape(3,3)
            low, high = limits(values('plasma_mg_l'),unc['plasma_log_assay_sd'])
            liver = values('hepatic_tissue_mg_l')
            auc = values('plasma_auc_mg_h_l')
            row = dict(runs[levels.index((1,1))][t], scenario_id=scenario,
                       plasma_lower_mg_l=low, plasma_upper_mg_l=high,
                       hepatic_lower_mg_l=liver.min(), hepatic_upper_mg_l=liver.max(),
                       flow_auc_effect_mg_h_l=np.ptp(auc.mean(axis=1)),
                       partition_auc_effect_mg_h_l=np.ptp(auc.mean(axis=0)))
            assert row.keys()==plan['model_sections']['model_prediction']['properties'].keys()
            points.append(row)
    print(case,len(points),max(a[s]['max_abs_mass_residual_mg'] for a in checks for s in scenarios))
    return dict(model_fit=[stats],model_prediction=points,model_events=event_rows,checks=checks)


if __name__=='__main__':
    for case in (180,179):
        (HERE/f'ensemble_{case}.json').write_text(json.dumps(run(case),indent=2,allow_nan=False)+'\n')
