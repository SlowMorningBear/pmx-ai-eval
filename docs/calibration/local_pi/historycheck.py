"""Run at repository root. Individual historical cohorts, original scores only."""
from pathlib import Path
import json
from statistics import mean
from collections import defaultdict

def read(stem):
    return json.loads(Path(f'docs/calibration/v3_{stem}.json').read_text())

profiles = ('low', 'medium', 'high')
def report(label, records):
    cases = defaultdict(dict)
    for key, profile, score in records:
        assert profile in profiles and profile not in cases[key]
        cases[key][profile] = score
    complete = [key for key, scores in cases.items() if scores.keys() == set(profiles)]
    print(label, 'matched', len(complete), 'of', len(cases), *profiles)
    for key in complete:
        print(key, *(cases[key][p] for p in profiles))
    for p in profiles:
        scores = [cases[key][p] for key in complete]
        print(p, 'total', round(sum(scores), 2), 'mean', round(mean(scores), 2))

batch = read('batch_calibration')
report('batch', ((r['task_id'], p, r['score']) for p in profiles for r in batch['profiles'][p]['results']))
for p in profiles:
    rows = batch['profiles'][p]['results']
    print(batch['profiles'][p]['configuration'], sum(r['submitted'] for r in rows), 'submitted',
          sum(r['replay_status']=='completed' for r in rows), 'completed')
supp = read('low_supplement')
assert supp['frozen_snapshot'] == batch['snapshot']
rows = supp['first_submission']['results']
assert {r['task_id'] for r in rows} == {r['task_id'] for r in batch['profiles']['low']['results'] if r['replay_status']!='completed'}
print('low supplement alone',len(rows),mean(r['score'] for r in rows),sum(r['replay_status']=='completed' for r in rows),'completed')
for name in ['exploratory_results', 'model_agent_runs']:
    report(name, ((r['task_id'],r.get('reasoning_effort',r['profile']),r['final_score']) for r in read(name)['results']))
report('modeled validation', ((r['task_id'],r['profile'],r['original_submission']['baseline']['score']) for r in read('modeled_validation_runs')['runs']))
report('catalog transfer baseline', ((r['task_id'],r['reasoning_effort'],r['baseline']['score']) for r in read('catalog_transfer_runs')['trials']))
report('route bridge pilot', ((r['target'],r['profile'],r['score']) for r in read('route_bridge_runs')['original_runs']))
sel = read('model_selection_runs')
report('selection pilot including exploratory low', ((r['case_id'],r['profile'],r['score']) for r in sel['first_matched_higher_runs']+sel['exploratory_low_runs']))
for r in read('interaction_dossier_runs')['fresh_agent_runs']:
    print('dossier',r['case_id'],r['profile'],r['repeat'],r['score'],r['replay_status'])
