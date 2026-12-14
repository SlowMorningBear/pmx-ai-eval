"""Independent standalone QSP profiles. From the repository root run baseline.py with OPENBLAS_NUM_THREADS=1."""
import csv
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.special import log_ndtr

HERE = Path(__file__).resolve().parent


def load(case):
    folder = Path('tasks') / f'd3_tierc_{int(case):03d}'
    plan = json.loads((folder / 'docs/model_plan.json').read_text())
    windows = defaultdict(list)
    with (folder / 'data/model/qsp_schedule.csv').open() as f:
        for row in csv.DictReader(f):
            windows[row['schedule_id']].append(tuple(float(row[k]) for k in ('start', 'end', 'level')))
    with (folder / 'data/model/qsp_calibration.csv').open() as f:
        rows = list(csv.DictReader(f))
    return plan, windows, rows


def simulate(plan, windows, params, times):
    """Single trajectory as {time: {endpoint: mean}}, windows list of (start,end,level)."""
    p, q, g = params
    c = plan['fixed_parameters']
    if plan['model_id'] == 'signaling_feedback':
        y = np.ones(3)
        gain = c['gain']

        def output(u, d, f):
            return dict(upstream_ratio=u, downstream_ratio=d)

        def rhs(t, state):
            u, d, f = state
            return (p*((1+gain)*(1-c['Imax']*effect)/(1+gain*f)-u), q*(u-d), g*(u-f))
    elif plan['model_id'] == 'tumor_response_resistance':
        y = np.array([1-g, g, 1.])
        rel = c['relative_biomarker']

        def output(s, r, b):
            return dict(tumor_burden_ratio=s+r, response_biomarker_ratio=b,
                        less_responsive_fraction=r/(s+r))

        def rhs(t, state):
            s, r, b = state
            growth = 1-(s+r)/c['capacity']
            return ((c['growth_sensitive']*growth-p*effect)*s,
                    (c['growth_less_responsive']*growth-c['relative_kill']*p*effect)*r,
                    q*((s+rel*r)/(1-g+rel*g)-b))
    else:
        raise ValueError(plan['model_id'])

    times = sorted(set(times))
    end = max(times, default=0.)
    cuts = sorted({0., end} | {t for a, b, _ in windows for t in (a, b) if 0 < t < end})
    result = {0.: output(*y)} if 0 in times else {}
    for a, b in zip(cuts, cuts[1:]):
        level = sum(v for start, stop, v in windows if start <= a < stop)
        effect = level/(c['EC50']+level)
        sample = [t for t in times if a < t < b] + [b]
        sol = solve_ivp(rhs, (a, b), y, method='LSODA', t_eval=sample,
                        rtol=1e-11, atol=1e-13)
        if not sol.success:
            raise RuntimeError(sol.message)
        y = sol.y[:, -1]
        for t, state in zip(sample, sol.y.T):
            if t in times:
                result[t] = output(*state)
    return result


def profile(plan, windows, rows, delete=(), multistart=True):
    """delete contains (schedule_id,time) pairs. To change exposures edit windows before calling."""
    targets = [(r['schedule_id'], r['time']) for r in plan['prediction_targets']]
    exclude = set(delete) | set(targets)
    observations = []
    positive = defaultdict(set)
    for row in rows:
        s, t, e = row['schedule_id'], float(row['time']), row['endpoint']
        if (s, t) in exclude or s not in plan['calibration_schedules'] or e not in plan['calibration_endpoints']:
            continue
        if row['status'] not in ('QUANTIFIED', 'BELOW_LIMIT'):
            continue
        cens = row['status'] == 'BELOW_LIMIT'
        value = float(row['assay_limit' if cens else 'reported_value'])
        observations.append((s, t, e, cens, value, float(row['measurement_sd'])))
        if not cens and t > 0:
            positive[e].add(t)
    nc = sum(r[3] for r in observations)
    result = dict(task_id=plan['task_id'], quantified_rows=len(observations)-nc, censored_rows=nc,
                  parameter_names=plan['parameter_names'], best_index=None, fits=[])
    if any(len(positive[e]) < 2 for e in plan['calibration_endpoints']):
        return dict(result, profile_assessment='INSUFFICIENT_CALIBRATION')

    def evaluate(params, points):
        by_schedule = defaultdict(set)
        for s, t, *_ in points:
            by_schedule[s].add(t)
        return {s: simulate(plan, windows.get(s, []), params, ts) for s, ts in by_schedule.items()}

    def residual(x, grid):
        means = evaluate((*x, grid), observations)
        values = []
        for s, t, e, cens, observed, sd in observations:
            z = (observed-means[s][t][e])/sd
            values.append(np.sqrt(-2*log_ndtr(z)) if cens else z)
        return values

    starts = [plan['initial']]
    if multistart:
        starts.append(.25*np.array(plan['lower']) + .75*np.array(plan['upper']))
    fits = result['fits']
    for grid in sorted(plan['profile_grid']):
        attempts = [least_squares(residual, x, args=(grid,), bounds=(plan['lower'],plan['upper']),
                                  x_scale='jac', jac='3-point', diff_step=1e-5, ftol=1e-13, xtol=1e-13, gtol=1e-11, max_nfev=400)
                    for x in starts]
        optimum = min((a for a in attempts if a.success), key=lambda a: a.cost, default=None)
        if optimum is None:
            return dict(result, fits=[], profile_assessment='FIT_FAILED')
        params = [*optimum.x, grid]
        pred = evaluate(params, targets)
        predictions = [dict(schedule_id=s, time=t, endpoint=e, estimate=pred[s][t][e])
                       for s, t in targets for e in plan['prediction_endpoints']]
        fits.append(dict(parameters=params, objective=2*optimum.cost, predictions=predictions,
                         start_objectives=[2*a.cost if a.success else None for a in attempts]))
    best = min(range(len(fits)), key=lambda i: fits[i]['objective'])
    result['best_index'] = best
    for fit in fits:
        fit['retained'] = bool(fit['objective']-fits[best]['objective'] <= plan['profile_delta'])
    edge = fits[0]['retained'] or fits[-1]['retained']
    result['profile_assessment'] = 'PROFILE_TOUCHES_GRID_BOUND' if edge else 'PROFILE_INTERIOR_ON_GRID'
    return result
