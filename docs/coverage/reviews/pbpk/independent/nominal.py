"""Independent nominal reduced PBPK checks for cases 179 and 180."""
from pathlib import Path
from types import SimpleNamespace
import csv
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.integrate import odeint, solve_ivp
from scipy.linalg import expm
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
CAL, TEST = "CALIBRATION", "HOLDOUT_01"


def simulate(p, events, times, theta, *, crosscheck=False):
    induction = hasattr(p, "induction_ec50_mg_l")
    bv, lv = p.blood_volume_l, p.liver_volume_l
    le = lv * p.liver_partition
    me = p.muscle_volume_l * p.muscle_partition

    def rates(y, t):
        gut, blood, liver, muscle, _, _, aux, _, _ = y
        c, cl = blood/bv, liver/le
        jl = p.liver_flow_l_h * (c-cl)
        jm = p.muscle_flow_l_h * (c-muscle/me)
        a, f = gut*p.absorption_h_inv, gut*p.intestinal_loss_h_inv
        out = theta[0]*cl
        if induction:
            out *= aux
            met = out
            change = theta[2]*(1 + theta[1]*cl/(p.induction_ec50_mg_l+cl) - aux)
        else:
            change = theta[1]*out
            met = out - change
        return [-a-f, -jl-jm, jl+a-out, jm, met, f, change, c, liver/lv]

    if not induction:
        matrix = np.array([rates(col, 0) for col in np.eye(9)]).T
    y = np.zeros(9)
    y[6] = float(induction)
    total = 0.
    rows, audit = {}, []
    times = set(times)
    # Integrate only between jumps. Interior assay times use LSODA interpolation.
    boundaries = sorted({0., max(times)} | {t for t in events if t <= max(times)})
    names = ['gut_mg','blood_mg','liver_mg','muscle_mg','metabolized_mg',
             'fecal_mg','enzyme_ratio' if induction else 'bile_mg',
             'plasma_auc_mg_h_l','hepatic_auc_mg_h_l']

    def record(t, z):
        residual = sum(z[:6 if induction else 7]) - total
        assert abs(residual) < 1e-7
        if t in times:
            rows[t] = dict(zip(names, z), time_h=t, dose_to_date_mg=total,
                           mass_residual_mg=residual, plasma_mg_l=z[1]/bv,
                           hepatic_tissue_mg_l=z[2]/lv)

    for i, t in enumerate(boundaries):
        if i:
            start = boundaries[i-1]
            grid = [start] + sorted(u for u in times if start < u < t) + [t]
            if crosscheck:
                result = solve_ivp(lambda h, vector: rates(vector,h), (start,t), y,
                                   method="DOP853", dense_output=True, max_step=.025, atol=1e-13, rtol=1e-11)
                assert result.success
                states = result.sol(grid).T
            elif induction:
                states = odeint(rates, y, grid, atol=1e-13, rtol=2e-12, mxstep=30000)
            else:
                states = [expm((u-start)*matrix) @ y for u in grid]
            for u, z in zip(grid[1:-1], states[1:-1]):
                record(u, z)
            y = states[-1].copy()
        for event in events.get(t, []):
            before = y.copy()
            dose = 0.
            if event['event_type'] == 'DOSE':
                dose = float(event['dose_mg'])
                assert dose > 0
                total += dose
                y[0] += dose
                assert np.all(y[1:] == before[1:])
            else:
                assert not induction and event['event_type'] == 'MEAL'
                released = y[6]*p.meal_emptying_fraction
                y[6] -= released
                y[0] += released*p.return_fraction
                y[5] += released*(1-p.return_fraction)
                assert abs(y[6] - before[6]*(1-p.meal_emptying_fraction)) < 1e-10
            delta = y-before
            assert abs(sum(delta)-dose) < 1e-10
            assert np.all(delta[[1,2,3,4,7,8]] == 0)
            audit.append(dict(source_id=event['source_id'], time_h=t,
                              gut_delta_mg=delta[0], fecal_delta_mg=delta[5],
                              bile_delta_mg=delta[6] if not induction else None))
        record(t, y)
    assert rows.keys() == times
    return rows, audit


def check(case):
    root = Path('tasks')/f'd7_tierc_{case}'
    plan = json.loads((root/'docs/model_plan.json').read_text())
    fit = plan['fit']

    def accepted(table, scenario):
        with (root/'data/model'/f'pbpk_{table}.csv').open() as file:
            return [r for r in csv.DictReader(file) if r['scenario_id']==scenario
                    and r['record_status']=='ACCEPTED']

    def inputs(scenario):
        phys = {r['parameter']:float(r['value']) for r in accepted('physiology',scenario)}
        assert phys.keys() == plan['physiology_units'].keys()
        events = {}
        source = accepted('events',scenario)
        for kind, n in plan['scenarios'][scenario]['event_counts'].items():
            indexes = sorted(int(r['event_index']) for r in source if r['event_type']==kind)
            assert indexes == list(range(1,n+1))
        for r in source:
            events.setdefault(float(r['actual_time_h']),[]).append(r)
        return SimpleNamespace(**phys), events

    train = inputs(CAL)
    obs = [(float(r['actual_time_h']), r['endpoint'], float(r['value']))
           for r in accepted('observations',CAL) if r['value'] and r['actual_time_h']]
    obs = [(t,k,v) for t,k,v in obs if np.isfinite([t,v]).all() and v>0]
    for key, n in fit['minimum_distinct_times'].items():
        assert len({t for t,k,v in obs if k==key}) >= n
    times = {t for t,k,v in obs}

    def objective(theta):
        rows, _ = simulate(*train, times, theta)
        return np.log([rows[t][k]/v for t,k,v in obs])

    result = least_squares(objective, fit['initial'], bounds=fit['bounds'],
                           jac='3-point', diff_step=3e-5, x_scale='jac',
                           ftol=1e-11, xtol=1e-11, gtol=1e-10)
    assert result.success
    calibration, jumps = simulate(*train, times, result.x)
    stats = dict(zip(fit['parameter_names'],result.x), analysis_id=CAL,
                 calibration_rows=len(obs), log_rmse=np.sqrt(np.mean(result.fun**2)),
                 max_training_mass_residual_mg=max(abs(r['mass_residual_mg'])
                                                   for r in calibration.values()))
    if case == 180:
        stats['first_meal_recycling_product'] = result.x[1]*train[0].meal_emptying_fraction
    pred, hold_jumps = simulate(*inputs(TEST), plan['holdout_times_h'], result.x)
    rows = [dict(scenario_id=TEST, **pred[t]) for t in plan['holdout_times_h']]
    for r in hold_jumps:
        assert r['time_h'] in pred
    print(case, stats, rows[-1], max(abs(r['mass_residual_mg']) for r in rows))
    return dict(model_fit=[stats], model_prediction=rows, jumps=jumps+hold_jumps)


if __name__ == '__main__':
    for case in (179,180):
        (HERE/f'nominal_{case}.json').write_text(json.dumps(check(case),indent=2,allow_nan=False)+'\n')
