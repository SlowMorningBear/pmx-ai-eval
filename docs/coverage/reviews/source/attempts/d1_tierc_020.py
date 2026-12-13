import csv
import json
import math
from collections import defaultdict
from datetime import datetime
from itertools import combinations
from pathlib import Path

root = Path(__file__).parent
plan = json.loads((root / 'docs/source_plan.json').read_text())
study = json.loads((root / 'docs/analysis_plan.json').read_text())


def rows(path):
    with (root / path).open(newline='') as stream:
        yield from csv.DictReader(stream)


def check(condition, detail):
    if not condition:
        raise ValueError(f'Invalid source: {detail}')


def key(row):
    return row['USUBJID'], int(row['PERIOD']), float(row['NOMTIME'])


def utc(value):
    dt = datetime.fromisoformat(value.replace('Z', '+00:00'))
    check(dt.tzinfo is not None, value)
    return dt


assign = {(r['USUBJID'], int(r['PERIOD'])): r for r in rows('data/assignment.csv')}
admin = {(r['USUBJID'], int(r['PERIOD'])): r for r in rows('data/administration.csv')}
samples = {}
profiles = defaultdict(list)
for r in rows(study['primary_data']):
    if int(r['Ev_Flag']) != 0:
        continue
    s, p, t = k = (r['Subj_Identifier'], int(r['Period_Num']), float(r['Nom_Hr']))
    check(k not in samples and (s, p) in assign, k)
    samples[k] = dict(subject=s, period=p, nominal=t, actual=float(r['Act_Time_hr']),
                      concentration=float(r['CONC_ng_mL']), inverted=False,
                      mismatch=r['Trt_Arm_Raw'] != assign[s, p]['ASSIGNED_TREATMENT'])
    profiles[s, p].append(k)

for keys in profiles.values():
    for a, b in combinations(sorted(keys), 2):
        if samples[a]['actual'] > samples[b]['actual']:
            samples[a]['inverted'] = samples[b]['inverted'] = True

baseline = {key(r) for r in rows('data/sample_adjudication.csv')
            if r['DECISION'] in ('EXCLUDE_SAMPLE', 'EXCLUDE_SAMPLE_ONLY')}
chains = defaultdict(list)
ids = set()
for r in rows(plan['history']):
    k = key(r)
    event = r['source_id']
    check(event and event not in ids and k in samples, (event, k))
    ids.add(event)
    chains[k].append(r)

for k, chain in chains.items():
    chain.sort(key=lambda r: int(r['version']))
    previous = ''
    when = None
    for i, r in enumerate(chain, 1):
        stamp = utc(r['effective_utc'])
        check(int(r['version']) == i and r['supersedes'] == previous, k)
        check(when is None or stamp > when, k)
        check(r['field'] == chain[0]['field'], k)
        expected = {('identity', 1): 'CONFIRMED', ('identity', 2): 'UNRESOLVED',
                    ('shape', 1): 'OPEN'}
        check(expected.get((r['field'], i)) == r['status'], k)
        previous, when = r['source_id'], stamp


def integrate(points, end):
    if not end or points[0][0] != 0 or end > points[-1][0]:
        return None
    area = 0.
    for (t, x), (u, y) in zip(points, points[1:]):
        dt = min(end, u) - t
        if x > y > 0:
            rate = math.log(y / x) / (u - t)
            area += x * math.expm1(rate * dt) / rate
        else:
            area += dt * (x + (y - x) * dt / (u - t) / 2)
        if u >= end:
            break
    return area


def endpoints(used):
    if not used:
        return None, None, None
    by_time = defaultdict(list)
    for row in used:
        by_time[row['actual']].append(row['concentration'])
    cmax = max((r['concentration'] for r in used if r['actual'] > 0), default=None)
    points = sorted((t, math.fsum(vals)/len(vals)) for t, vals in by_time.items())
    last = max((t for t, c in points if c > 0), default=None)
    return cmax, integrate(points, last), integrate(points, plan['window_h'])


decisions, periods, population, summary = [], [], [], []
for view, config in plan['views'].items():
    through = utc(config['through'])
    sources = defaultdict(list)
    keep = 'keep_' + view.lower()
    for k, sample in sorted(samples.items()):
        event = status = 'NONE'
        action = 'EXCLUDE' if k in baseline else 'RETAIN'
        if k in chains:
            active = next((r for r in reversed(chains[k]) if utc(r['effective_utc']) <= through), None)
            if active:
                event, status = active['source_id'], active['status']
                sources[k[:2]].append(event)
                if status == 'CONFIRMED':
                    action = 'EXCLUDE'
                elif status == 'UNRESOLVED':
                    action = 'SENSITIVITY_EXCLUDE' if config['exclude_unresolved'] else 'RETAIN_FLAG'
                elif k not in baseline:
                    action = 'RETAIN_FLAG'
            decisions.append(dict(view=view, subject=k[0], period=k[1], nominal=k[2],
                                  event=event, status=status, action=action))
        sample[keep] = action not in ('EXCLUDE', 'SENSITIVITY_EXCLUDE')

    included = []
    missing = excluded = 0
    for sp, a in sorted(assign.items()):
        s, p = sp
        dose = float(admin[sp]['ADMINISTERED_DOSE_MG'])
        cohort = a['ANALYSIS_COHORT']
        raw = profiles[sp]
        used = [samples[k] for k in raw if samples[k][keep]]
        missing += not raw
        excluded += len(raw) - len(used)
        peak, last, window = endpoints(used)
        reason = ('NO_RECORDS' if not raw else 'ALL_EXCLUDED' if not used else
                  'NO_WINDOW' if window is None else 'COMPLETE')
        period = dict(view=view, subject=s, period=p, arm=a['ASSIGNED_TREATMENT'],
                      cohort=cohort, dose=dose, modified=dose != float(admin[sp]['PRESCRIBED_DOSE_MG']),
                      n_raw=len(raw), n_used=len(used), reason=reason, cmax=peak, last=last,
                      window=window, sources='|'.join(sorted(sources[sp])) or 'NONE')
        periods.append(period)
        if p == 1:
            why = ('OUTSIDE_COHORT' if cohort != 'PK_COHORT' else
                   'MISSING_PROFILE' if not used else 'INCOMPLETE_ENDPOINT'
                   if (peak or 0) <= 0 or (last or 0) <= 0 else 'INCLUDED')
            population.append(dict(view=view, subject=s, sequence=a['SEQUENCE'],
                                   included=why == 'INCLUDED', reason=why))
            if why == 'INCLUDED':
                included.append(period)

    for endpoint, field in [('CMAX', 'cmax'), ('AUCLAST', 'last'), ('WINDOW', 'window')]:
        logs = [math.log(r[field]) for r in included if (r[field] or 0) > 0]
        summary.append(dict(view=view, endpoint=endpoint, assigned=len({s for s, p in assign}),
                            missing=missing, excluded=excluded, n=len(logs),
                            estimate=math.exp(math.fsum(logs)/len(logs)) if logs else None,
                            lower=None, upper=None, scope='DESCRIPTIVE' if logs else 'INSUFFICIENT'))

output = dict(source_samples=[samples[k] for k in sorted(samples)], source_decisions=decisions,
              source_periods=periods, source_population=population, source_summary=summary)
(root / 'review.json').write_text(json.dumps(output, indent=2, allow_nan=False) + '\n')
