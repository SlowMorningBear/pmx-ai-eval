#!/usr/bin/env python3
"""Observed two-period DDI analysis, including all-profile PK review."""
import csv
import json
import platform
from collections import defaultdict
from math import exp, expm1, fsum, isfinite, log, sqrt
from pathlib import Path
from statistics import fmean
from typing import NamedTuple

import scipy
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parent
PLAN = json.loads((ROOT / 'docs/analysis_plan.json').read_text())
ROLES = {PLAN['reference_treatment']: 'R', PLAN['test_treatment']: 'T'}
ENDPOINTS = {'AUCLAST': 'auclast_h_ng_ml', 'CMAX': 'cmax_ng_ml'}


class Sample(NamedTuple):
    time: float
    nominal: float
    value: float | None
    blq: bool


def records(path):
    with (ROOT / path).open(newline='') as f:
        yield from csv.DictReader(f)


def key(r):
    return r['USUBJID'], int(r['PERIOD'])


def ledger(name):
    entries = {}
    for row in records('data/' + name + '.csv'):
        k = key(row)
        if k in entries:
            raise ValueError(f'Duplicate ledger entry for {k}')
        entries[k] = row
    return entries


def observations(assignment):
    adjudicated = {(*key(r), float(r['NOMTIME'])): r
                   for r in records('data/sample_adjudication.csv')
                   if r['DECISION'] in ('EXCLUDE_SAMPLE', 'EXCLUDE_SAMPLE_ONLY')}
    profiles, exclusions, discrepancies = defaultdict(list), [], 0
    for row in records(PLAN['primary_data']):
        if row['EVID'] != '0':
            continue
        k = key(row)
        discrepancies += row['TRT'] != assignment[k]['ASSIGNED_TREATMENT']
        nominal = float(row['NOMTIME'])
        action = adjudicated.get((*k, nominal))
        if action:
            exclusions.append(dict(usubjid=k[0], period=k[1], nominal_h=nominal,
                                   action_taken='EXCLUDE_SAMPLE', defect_type=action['REASON'],
                                   rationale=action['SOURCE'] + ' confirmed ' + action['REASON']))
            continue
        blq = row['BLOQ'] == '1'
        value = float(row['DV']) if not blq and row['MDV'] == '0' and row['DV'] else None
        profiles[k].append(Sample(float(row['TIME']), nominal, value, blq))
    return profiles, exclusions, discrepancies


def positive(x):
    return x is not None and isfinite(x) and x > 0


def integrate(points, end):
    """Points ordered by actual time. Cut off the final segment by its own interpolation."""
    if len(points) < 2 or points[-1][0] < end:
        return None
    areas = []
    for (a, ca), (b, cb) in zip(points, points[1:]):
        if a >= end:
            break
        dt = min(end, b) - a
        if b == a:
            continue
        if ca > cb > 0:
            slope = log(cb / ca) / (b - a)
            areas.append(ca * expm1(slope * dt) / slope)
        else:
            areas.append(dt * (ca + 0.5 * (cb - ca) * dt / (b - a)))
    return fsum(areas)


def nca(samples):
    quantified = [s for s in samples if s.time > 0 and positive(s.value)]
    first = min((s.time for s in quantified), default=float('inf'))
    values = defaultdict(list)
    for s in samples:
        if s.blq and s.time < first:
            values[s.time].append(0.0)
        elif s.value is not None and isfinite(s.value) and s.time >= 0:
            values[s.time].append(s.value)
    # All observed profiles have a recorded time-zero anchor in this study.
    points = sorted((time, fmean(v)) for time, v in values.items())
    predose = fmean(values[0]) if 0 in values else None
    last_auc = window_auc = None
    if quantified and predose is not None:
        last = max(s.time for s in quantified)
        last_auc = integrate(points, last)
        window_auc = integrate(points, PLAN['exposure_window_h']) if last >= PLAN['exposure_window_h'] else None
    return dict(predose_ng_ml=predose, cmax_ng_ml=max((s.value for s in quantified), default=None),
                auclast_h_ng_ml=last_auc, auc_window_h_ng_ml=window_auc)


def review(profiles):
    findings, observed, capped = [], [], []
    for (subject, period), samples in sorted(profiles.items()):
        def flag(a, b, signal, reason):
            findings.append(dict(usubjid=subject, period=period, earlier_nominal_h=a.nominal,
                                 later_nominal_h=b.nominal, signal=signal,
                                 action='RETAIN_AND_REVIEW', rationale=reason))

        valid = [s for s in samples if min(s.nominal, s.time) > 0 and positive(s.value)]
        if not valid:
            continue
        scheduled = sorted(valid, key=lambda s: (s.nominal, s.time))
        for a, b in zip(scheduled, scheduled[1:]):
            if b.nominal > a.nominal and b.time < a.time:
                flag(a, b, 'SAMPLE_ORDER_INVERSION',
                     f'Recorded time decreases from {a.time:g} to {b.time:g} h in nominal order. '
                     'No source correction was supplied.')
        ordered = sorted(valid, key=lambda s: (s.time, s.nominal))
        peak = max(ordered, key=lambda s: s.value)
        threshold = max(PLAN['lloq_ng_ml'], 0.02 * peak.value)
        limits = {}
        for i, (a, b) in enumerate(zip(ordered, ordered[1:]), 1):
            if (peak.time < a.time < b.time and b.value >= 1.5 * a.value
                    and b.value - a.value >= threshold):
                limits[i] = a.value
                flag(a, b, 'POST_PEAK_RISE',
                     f'After the peak at {peak.time:g} h, concentration rose from {a.value:g} '
                     f'to {b.value:g} ng/mL at recorded times {a.time:g} and {b.time:g} h. '
                     'Cause unresolved.')
        if limits:
            times = range(ordered.index(peak), len(ordered))
            for result, replace in [(observed, {}), (capped, limits)]:
                points = [(ordered[i].time, replace.get(i, ordered[i].value)) for i in times]
                result.append(integrate(points, ordered[-1].time))

    def gmean(values):
        return exp(fmean(map(log, values))) if values else None
    return dict(findings=findings, sensitivity=dict(n_profiles=len(observed),
                observed_tail_auc_gmean_h_ng_ml=gmean(observed),
                capped_tail_auc_gmean_h_ng_ml=gmean(capped)))


def analysis_sets(assignment, dosing, profiles):
    exposure = {}
    for k, samples in sorted(profiles.items()):
        trt = assignment[k]['ASSIGNED_TREATMENT']
        exposure[k] = dict(usubjid=k[0], period=k[1], assigned_treatment=trt,
                           treatment_role=ROLES.get(trt),
                           prescribed_dose_mg=float(dosing[k]['PRESCRIBED_DOSE_MG']),
                           administered_dose_mg=float(dosing[k]['ADMINISTERED_DOSE_MG']),
                           **nca(samples))
    population, windows = [], []
    for subject in sorted({k[0] for k in assignment}):
        first = assignment[subject, 1]
        seq, cohort = first['SEQUENCE'], first['ANALYSIS_COHORT']
        person = dict(usubjid=subject, sequence=seq, cohort=cohort)
        for p in (1, 2):
            k = subject, p
            x = exposure.get(k, {})
            person[f'period_{p}_has_profile'] = bool(x)
            dosed = positive(x.get('administered_dose_mg'))
            if p == 1:
                included = cohort != 'EXPLORATORY_LEAD_IN' and dosed
                windows.append(dict(usubjid=subject, assigned_cohort=cohort,
                                    eligible_cmax=included and positive(x['cmax_ng_ml']),
                                    eligible_window_auc=included and positive(x['auc_window_h_ng_ml'])))
            person[f'period_{p}_eligible'] = (
                dosed and cohort == 'RANDOMIZED' and seq in ('RT', 'TR')
                and assignment[k]['SEQUENCE'] == seq and x['treatment_role'] == seq[p-1]
                and x['administered_dose_mg'] == x['prescribed_dose_mg']
                and x['predose_ng_ml'] is not None and isfinite(x['predose_ng_ml'])
                and all(positive(x[j]) for j in (*ENDPOINTS.values(), 'auc_window_h_ng_ml')))
        person['included_in_primary_pairs'] = person['period_1_eligible'] and person['period_2_eligible']
        population.append(person)
    return population, windows, exposure


def estimate(endpoint, exposure, population):
    summaries = []
    for sequence in ('RT', 'TR'):
        randomized = [r for r in population if r['cohort'] == 'RANDOMIZED' and r['sequence'] == sequence]
        differences = []
        for person in randomized:
            if person['included_in_primary_pairs']:
                logs = {role: log(exposure[person['usubjid'], p][ENDPOINTS[endpoint]])
                        for p, role in enumerate(sequence, 1)}
                differences.append(logs['T'] - logs['R'])
        mean = fmean(differences) if differences else None
        ss = fsum((x - mean)**2 for x in differences) if differences else None
        summaries.append(dict(scenario='OBSERVED', endpoint=endpoint, sequence=sequence,
                              n_randomized=len(randomized), n_finite_pairs=len(differences),
                              mean_log_test_reference=mean, centered_sum_squares=ss))
    rt, tr = (s['n_finite_pairs'] for s in summaries)
    df = variance = effect = se = period = cv = ratio = lower = upper = None
    decision = 'INSUFFICIENT_PAIRED_EVIDENCE'
    if min(rt, tr) >= 2:
        df = rt + tr - 2
        variance = sum(s['centered_sum_squares'] for s in summaries) / df
        a, b = (s['mean_log_test_reference'] for s in summaries)
        effect = (a + b) / 2
        period = exp((a - b) / 2)
        cv = sqrt(expm1(variance / 2))
        se = sqrt(variance * (1 / rt + 1 / tr)) / 2
        half = student_t.ppf(0.95, df) * se
        ratio, lower, upper = exp(effect), exp(effect - half), exp(effect + half)
        decision = 'EXPOSURE_RATIOS_ONLY'
    common = dict(endpoint=endpoint, residual_df=df, gmr=ratio, ci90_lower=lower, ci90_upper=upper)
    model = dict(**common, n_rt=rt, n_tr=tr, period2_vs_period1_ratio=period, within_subject_cv=cv)
    audit = dict(**common, scenario='OBSERVED', n_finite_pairs=rt+tr, decision=decision,
                 pooled_log_contrast_variance=variance, log_treatment_effect=effect, log_treatment_se=se)
    return summaries, model, audit


def main():
    assert PLAN['dose_comparison'] == 'DDI'
    assignment, dosing = ledger('assignment'), ledger('administration')
    assert assignment.keys() == dosing.keys()
    profiles, exclusions, discrepancies = observations(assignment)
    population, windows, exposure = analysis_sets(assignment, dosing, profiles)
    operations = dict(
        n_assigned_subjects=len(population),
        n_randomized_subjects=sum(r['cohort'] == 'RANDOMIZED' for r in population),
        n_exploratory_subjects=sum(r['cohort'] == 'EXPLORATORY_LEAD_IN' for r in population),
        n_documented_dose_modifications=sum(float(d['PRESCRIBED_DOSE_MG']) != float(d['ADMINISTERED_DOSE_MG'])
                                           for d in dosing.values()),
        n_confirmed_samples_excluded=len(exclusions),
        n_assigned_treatment_discrepancies=discrepancies,
        n_primary_evaluable_first_period_auc_window=sum(w['eligible_window_auc'] for w in windows),
        n_primary_evaluable_first_period_cmax=sum(w['eligible_cmax'] for w in windows))
    models, summaries, audits = [], [], []
    metrics = dict(n_primary_pairs=sum(r['included_in_primary_pairs'] for r in population))
    for endpoint, prefix in [('AUCLAST', 'auc'), ('CMAX', 'cmax')]:
        seq, model, audit = estimate(endpoint, exposure, population)
        summaries.extend(seq)
        models.append(model)
        audits.append(audit)
        assert audit['n_finite_pairs'] == metrics['n_primary_pairs']
        for name in ('gmr', 'ci90_lower', 'ci90_upper'):
            metrics[f'{prefix}_{name}'] = model[name]
    metrics['decision'] = audits[0]['decision']
    evidence = dict(population=population, window_analysis_set=windows, subject_exposure=list(exposure.values()),
                    crossover_sequence_summary=summaries, crossover_model=models, crossover_interval_audit=audits)
    conclusion = 'The complete randomized pairs do not support a period-adjusted DDI estimate.'
    if metrics['decision'] == 'EXPOSURE_RATIOS_ONLY':
        estimates = [f"{m['endpoint']} {m['gmr']:.4f} (90% CI {m['ci90_lower']:.4f}–{m['ci90_upper']:.4f})"
                     for m in models]
        conclusion = (f"Among {metrics['n_primary_pairs']} complete randomized pairs, period-adjusted "
                      "geometric mean ratios for victim with inhibitor versus victim alone were "
                      + ' and '.join(estimates) + '. The DDI plan specifies estimation only. '
                      'No bioequivalence or clinical significance threshold was applied.')
    solution = dict(task_id=PLAN['task_id'], metrics=metrics, data_exclusion_log=exclusions,
                    operations_review=operations, pk_tail_review=review(profiles), benchmark_evidence=evidence,
                    regulatory_conclusion=conclusion,
                    assumptions_and_deviations=[
                        'The ledger defines treatment and dose. Lead-in profiles are exploratory. Reduced doses '
                        'remain in profile summaries and cannot contribute to primary pairs.',
                        'Each infusion is isolated. Recorded time-zero observations anchor integration. '
                        'AUClast ends at the last quantified sample. Terminal BLQ does not establish coverage. '
                        'Both periods must cover 24 h but AUClast is not truncated to 24 h.',
                        'Unresolved records remain at reported times and concentrations. Only the supplemental '
                        'tail analysis caps flagged rises. No source-supported sample exclusions were listed.',
                        'The DDI analysis uses no oral BE predose cutoff. The two sequence means receive equal '
                        'weight and their centered log differences share a pooled residual variance.'],
                    execution_metadata=dict(script_path=Path(__file__).name, seed=PLAN['seed'],
                        software_stack=f'Python {platform.python_version()}, SciPy {scipy.__version__}'))
    for filename, result in [('solution.json', solution), ('script_metrics.json', metrics)]:
        (ROOT / filename).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
