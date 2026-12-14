"""Independent schedule precommitment. Run from the repository root."""
import itertools
import json
from pathlib import Path

from verifier import load, profile, simulate

HERE = Path(__file__).resolve().parent
DESIGNS = {
    82: (10, {'EXTENDED': [(0, 18, 1.2)], 'RECHALLENGE': [(0, 6, 1.8), (12, 18, 1.8)]},
         [3, 6, 12, 18, 21, 30, 48], {'upstream_ratio': .070, 'downstream_ratio': .078}),
    85: (13, {'MAINTENANCE': [(0, 24, 1.2)], 'BOOST': [(0, 18, 1.2), (6, 12, 1.2)]},
         [6, 12, 18, 24, 30, 36, 42],
         {'tumor_burden_ratio': .102, 'response_biomarker_ratio': .123, 'less_responsive_fraction': .1})
}


def audit(case, reduced):
    cutoff, schedules, times, budgets = DESIGNS[case]
    plan, windows, rows = load(case)
    assert all(windows.get(k, value) == value for k, value in schedules.items())
    assert set(plan['prediction_endpoints']) == budgets.keys()
    if reduced:
        rows = [r for r in rows if float(r['time']) <= cutoff]
    result = profile(plan, windows, rows)
    fits = result['fits']
    accepted = [f['parameters'] for f in fits if f['retained']]
    best = fits[result['best_index']]['parameters']
    gap = max(abs(x-y) for x,y in (f['start_objectives'] for f in fits))
    assert gap < 1e-5
    grid = [dict(grid=p[2], first=p[0], second=p[1], deviance=f['objective'], retained=f['retained'])
            for f in fits for p in [f['parameters']]]
    # Add marginal-box corners to the joint set as a deliberately invalid control.
    corners = list(itertools.product(*[(min(c), max(c)) for c in zip(*accepted)]))
    envelopes, decisions = [], []
    box_flips = box_differences = 0
    margins = []
    for schedule, pulses in schedules.items():
        trajectories = [(p[2], simulate(plan, pulses, p, times)) for p in accepted]
        invalid = [simulate(plan, pulses, p, times) for p in corners]
        for t, (endpoint, limit) in itertools.product(times, budgets.items()):
            key = dict(schedule_id=schedule, time=t, endpoint=endpoint)
            values = {g: traj[t][endpoint] for g, traj in trajectories}
            low, high = min(values.values()), max(values.values())
            a = min(g for g, v in values.items() if v == low)
            b = min(g for g, v in values.items() if v == high)
            envelopes.append(dict(**key, low=low, high=high, low_grid=a, high_grid=b))
            ok = high-low <= limit
            margins.append(abs(high-low-limit))
            decisions.append(dict(**key, decision='QUALIFIED' if ok else 'WITHHOLD',
                                  estimate=values[best[2]] if ok else None))
            expanded = list(values.values()) + [f[t][endpoint] for f in invalid]
            box_flips += int(ok != (max(expanded)-min(expanded) <= limit))
            box_differences += int(max(low-min(expanded), max(expanded)-high) > .00005)
    released = sum(row['decision']=='QUALIFIED' for row in decisions)
    return dict(model_profile=grid, model_envelope=envelopes, model_release=decisions,
                diagnostics=dict(best_grid=best[2], accepted=len(accepted), start_gap=gap,
                                 quantified=result['quantified_rows'], censored=result['censored_rows'],
                                 min_threshold_margin=min(margins), box_decision_errors=box_flips,
                                 box_range_errors=box_differences, always_withhold_errors=released,
                                 best_only_errors=len(decisions)-released))


if __name__ == '__main__':
    for case in DESIGNS:
        for reduced in (False, True):
            run = f"{case:03d}-{'reduced' if reduced else 'full'}"
            result = audit(case, reduced)
            print(run, result['diagnostics'], flush=True)
            (HERE / (run+'.json')).write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
