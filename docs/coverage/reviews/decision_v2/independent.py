"""Standalone stdlib reconstruction for the six public study states."""
import csv, gzip, json, sys
from collections import Counter, defaultdict
from math import exp, expm1, log, sqrt, comb, pi, fsum, isfinite
from statistics import fmean, geometric_mean, NormalDist
from pathlib import Path


def rows(path):
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt') as stream:
        yield from csv.DictReader(stream)


def integrate(samples):
    first = min((t for t,c in samples if t>0 and c), default=0)
    values = defaultdict(list)
    for t,c in samples:
        if c is not None or t < first:
            values[t].append(c or 0)
    if not any(t>=24 and max(v)>0 for t,v in values.items()):
        return None
    points = sorted((t,fmean(v)) for t,v in values.items())
    assert points[0][0] == 0
    auc = 0
    for (t,a),(u,b) in zip(points,points[1:]):
        h = min(24,u)-t
        if a>b>0:
            k = log(b/a)/(u-t)
            auc += a*expm1(k*h)/k
        else:
            auc += h*(a+(b-a)*h/(2*(u-t)))
        if u>=24:
            break
    return auc if isfinite(auc) and auc>0 else None


def profiles(path):
    plan = json.loads((path/'docs/analysis_plan.json').read_text())
    data = path/'data'
    def ledger(name):
        return [r for r in rows(data/(name+'.csv')) if r['PERIOD']=='1']
    assigned = {r['USUBJID'] for r in ledger('assignment') if r['ANALYSIS_COHORT']!='EXPLORATORY_LEAD_IN'}
    excluded = {(r['USUBJID'],float(r['NOMTIME'])) for r in ledger('sample_adjudication')
                if r['DECISION'] in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
    group = {}
    key = 'ORGAN_GROUP' if plan['population']=='renal' else 'ASSIGNED_DOSE_LEVEL'
    samples = defaultdict(list)
    for r in rows(path/plan['primary_data']):
        s = r['Subj_Identifier']
        if r[key]:
            group.setdefault(s,r[key])
        if r['Period_Num']!='1' or r['Ev_Flag']!='0' or (s,float(r['Nom_Hr'])) in excluded:
            continue
        if r['LLOQ_Flag_Raw']=='1':
            c = None
        elif r['Mdv_Flag']=='0':
            c = float(r['CONC_ng_mL'])
        else:
            continue
        samples[s].append((float(r['Act_Time_hr']),c))
    result = {}
    for r in ledger('administration'):
        s = r['USUBJID']
        if s in assigned:
            assert s not in result and r['ADMINISTRATION_STATUS']=='ADMINISTERED'
            result[s] = (group[s],float(r['PRESCRIBED_DOSE_MG']),float(r['ADMINISTERED_DOSE_MG']),integrate(samples[s]))
    assert result.keys()==assigned
    return result


def renal(data):
    groups = {}
    for label in ('NORMAL','MILD','MODERATE','SEVERE'):
        records = [(a,d) for g,p,d,a in data.values() if g==label and d>0]
        vals = [a/d for a,d in records if a]
        groups[label] = dict(dosed=len(records), observed=len(vals), missing=len(records)-len(vals),
                             gm=geometric_mean(vals) if vals else None)
    ref = groups['NORMAL']
    for label,r in groups.items():
        if label=='NORMAL' or not (r['gm'] and ref['gm']):
            continue
        ratio = r['gm']/ref['gm']
        # Each imputed group shifts its log mean by +/- missing fraction * log(f).
        w = sum(g['missing']/g['dosed'] for g in (r,ref))
        r.update(ratio=ratio, lower=ratio/2**w, upper=ratio*2**w,
                 f=1 if ratio==1 else exp(abs(log(ratio))/w) if w else None)
    return groups


def tail(n,k,p):
    return fsum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))


def lower(n,k):
    if not k:
        return 0
    a,b = 0,1
    for _ in range(55):
        mid = (a+b)/2
        if tail(n,k,mid)<.025:
            a = mid
        else:
            b = mid
    return (a+b)/2


def direct(data,dose):
    assigned = [(p,d,a) for g,p,d,a in data.values() if float(g)==dose]
    matched = [a for p,d,a in assigned if min(p,d)>0 and abs(p-d)<=.01 and abs(p-dose)<=.01]
    vals = [a for a in matched if a]
    n,k = len(vals),sum(a>=12000 for a in vals)
    # Smallest success count whose upper tail at p=.90 is <=.025.
    need = next((j+1 for j in range(n,0,-1) if tail(n,j,.9)>.025),1)
    if need>n:
        need = None
    return dict(assigned=len(assigned),matched=len(matched),eligible=n,hits=k,
                observed_pct=100*k/n if n else None,
                exact_pct=[100*lower(n,k),100*(1-lower(n,n-k))] if n else None,
                minimum_hits=need,additional_hits=max(0,need-k) if need else None),vals


def outcome(path,ids):
    counts = defaultdict(Counter)
    for r in rows(path/'outcomes.csv.gz'):
        assert r['subject'] not in ids and r['panel']=='OUT-200' and r['task']=='d8_tierc_200'
        ids.add(r['subject'])
        x = log(float(r['auc_h_ng_ml'])/12000)
        assert abs(x-round(x))<1e-8 and r['response'] in ('0','1') and r['toxicity'] in ('0','1')
        counts[round(x)][int(r['response']),int(r['toxicity'])] += 1
    assert set(counts)==set(range(-2,3))
    obs,expect,var,errors = [],[],[],[]
    for x,table in counts.items():
        assert table.total()==12000
        cells = Counter()
        for i in range(-200,201):
            u = i/20
            w = exp(-u*u/2)/sqrt(2*pi)/20
            a = 1/(1+exp(.15-1.45*x-.55*u))
            b = 1/(1+exp(2.30-.85*x-.65*u))
            for j in (0,1):
                for k in (0,1):
                    cells[j,k] += w*(a if j else 1-a)*(b if k else 1-b)
        p,q = cells[1,0]+cells[1,1],cells[0,1]+cells[1,1]
        score = {(j,k):(j-p)*(k-q) for j,k in cells}
        mu = sum(cells[c]*score[c] for c in cells)
        expect.append(mu)
        var.append(sum(cells[c]*(score[c]-mu)**2 for c in cells))
        obs.append(sum(table[c]*score[c] for c in cells)/12000)
        errors.extend(abs(table[c]/12000-cells[c]) for c in cells)
    se = sqrt(fmean(var)/60000)
    return dict(dependence=fmean(obs),expected=fmean(expect),se=se,max_cell_error=max(errors),
                outcome_support=max(errors)<=.025 and abs(fmean(obs)-fmean(expect))<=4*se)


def oral(path,data):
    direct100,vals = direct(data,100)
    direct150,_ = direct(data,150)
    path = path/'data/trial'
    assert json.loads((path/'crossover_source.json').read_text()) == dict(
        task='d8_tierc_200',analyte='same_synthetic_parent',formulation='same_oral',assay='plasma_ng_ml',
        lloq_ng_ml=.5,auc_unit='h*ng/mL',window_h=[0,24],integration='actual_linear_up_log_down',
        complete_windows=True,full_washout=True,adjudication='same_as_primary')
    ids = set(data)
    cal,val,ref = [],[],[]
    design = Counter()
    for r in rows(path/'crossover.csv'):
        dose = int(r['test_mg'])
        assert r['subject'] not in ids and int(r['ref_mg'])==100
        ids.add(r['subject'])
        design[r['split'],dose,r['sequence']] += 1
        a,b = float(r['ref_auc_h_ng_ml']),float(r['test_auc_h_ng_ml'])
        assert min(a,b)>0
        if dose==150:
            val.append(log(b/a))
        else:
            ref.append(a)
            cal.append((log(dose/100),log(b/a)))
    assert design=={('validation' if d==150 else 'calibration',d,s):80 if d==150 else 60
                    for d in (75,125,150) for s in ('RT','TR')}
    xx = fsum(x*x for x,y in cal)
    slope = fsum(x*y for x,y in cal)/xx
    sd = sqrt(fsum((y-slope*x)**2 for x,y in cal)/(len(cal)-1))
    errors = [y-slope*log(1.5) for y in val]
    bias,rmse = fmean(errors),sqrt(fmean(e*e for e in errors))
    coverage = fmean(abs(e)<=NormalDist().inv_cdf(.95)*sd for e in errors)
    lo,hi = min(ref),max(ref)
    pool = [v for v in vals if lo<=v<=hi]
    fraction = len(pool)/len(vals)
    ok = (slope>0 and sd>0 and abs(bias)<=.05 and rmse<=.22 and .80<=coverage<=.98
          and len(pool)>=100 and fraction>=.9)
    diagnostic = outcome(path,ids)
    return dict(direct100=direct100,direct150=direct150,slope=slope,residual_sd=sd,slope_se=sd/sqrt(xx),
                bias=bias,rmse=rmse,coverage=coverage,overlap=len(pool),fraction=fraction,lower=lo,upper=hi,
                donors100=len(pool if ok else vals),mean100=fmean(pool if ok else vals),
                donors150=len(pool) if ok else 0,mean150=fmean(pool)*exp(slope*log(1.5)+sd**2/2) if ok else None,
                bridge_support=ok,selection_supported=ok and diagnostic['outcome_support'],**diagnostic)


if __name__=='__main__':
    results = {}
    for path in sorted(Path(sys.argv[1]).iterdir()):
        data = profiles(path)
        results[path.name] = renal(data) if path.name.startswith('110') else oral(path,data)
    print(json.dumps(results,indent=2,allow_nan=False))
