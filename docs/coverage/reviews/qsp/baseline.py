"""Compare historical QSP outputs with independently fitted public data."""
import json
from pathlib import Path
from verifier import load, profile


def compare(result, gold):
    fits = result['fits']
    chosen = fits[result['best_index']]
    retained = [f for f in fits if f['retained']]
    assert gold['model_scope'][0]['profile_assessment'] == result['profile_assessment']
    stats = {x['statistic']: x for x in gold['model_fit']}
    for name in ('quantified_rows', 'censored_rows'):
        assert stats[name]['estimate'] == result[name]
    assert stats['supported_grid_points']['estimate'] == len(retained)
    diff = abs(stats['objective_deviance']['estimate'] - chosen['objective'])
    assert diff <= .0001

    def error(row, point, values):
        return max(abs(row['estimate'] - point), abs(row['support_min'] - min(values)),
                   abs(row['support_max'] - max(values)))

    p_error = max(error(stats[key], chosen['parameters'][i], [f['parameters'][i] for f in retained])
                  for i, key in enumerate(result['parameter_names']))
    errors = []
    for i, row in enumerate(gold['model_prediction']):
        for f in retained:
            assert all(row[k] == f['predictions'][i][k] for k in ('schedule_id','time','endpoint'))
        errors.append(error(row, chosen['predictions'][i]['estimate'],
                            [f['predictions'][i]['estimate'] for f in retained]))
    assert len(errors) == len(chosen['predictions'])
    assert max(p_error, *errors) <= .00005
    return dict(retained=len(retained), grid=len(fits), objective_difference=diff,
                max_parameter_error=p_error, max_prediction_error=max(errors), targets=len(errors))


if __name__ == '__main__':
    for case in (82, 85):
        path = Path(f'tasks/d3_tierc_{case:03d}/grader/gold_solution/solution.json')
        result = profile(*load(case))
        assert all(None not in f['start_objectives'] for f in result['fits'])
        print('Max objective gap between starts', max(abs(x-y) for x,y in
              (f['start_objectives'] for f in result['fits'])))
        print(case, compare(result, json.loads(path.read_text())['benchmark_evidence']))
