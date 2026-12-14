import csv
import json
from pathlib import Path
from collections import defaultdict
from math import log, exp, expm1, sqrt, inf
from statistics import fmean, variance
from scipy.integrate import solve_ivp
from scipy.stats import t


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def historical(d):
    admin = {r['USUBJID']: r for r in rows(d/'administration.csv') if r['PERIOD']=='1'}
    excluded = {(r['USUBJID'],float(r['NOMTIME'])) for r in rows(d/'sample_adjudication.csv')
                if r['PERIOD']=='1' and r['DECISION'] in ('EXCLUDE_SAMPLE','EXCLUDE_SAMPLE_ONLY')}
    samples = defaultdict(list)
    demographics = {}
    for r in rows(d/'raw_edc_extract.csv'):
        if r['Period_Num']!='1':
            continue
        s = r['Subj_Identifier']
        demographics[s] = r
        if r['Ev_Flag']!='0' or (s,float(r['Nom_Hr'])) in excluded:
            continue
        if r['LLOQ_Flag_Raw']=='1':
            c = None
        elif r['Mdv_Flag']=='0':
            c = float(r['CONC_ng_mL'])
        else:
            continue
        samples[s].append((float(r['Act_Time_hr'])-float(admin[s]['DOSE_START_H']),c))
    for assignment in rows(d/'assignment.csv'):
        if assignment['PERIOD']=='1':
            s = assignment['USUBJID']
            r, a = demographics[s], admin[s]
            yield (s,r['PED_COHORT'].replace('ADULT_REF','ADULT'),float(r['BodyWt_kg']),
                   float(a['PRESCRIBED_DOSE_MG']),float(a['ADMINISTERED_DOSE_MG']),samples[s])


def prospective(d):
    admin = {r['subject']: float(r['actual']) for r in rows(d/'administration.csv')}
    excluded = {r['specimen'] for r in rows(d/'adjudication.csv') if r['action']=='EXCLUDE'}
    samples = defaultdict(list)
    for r in rows(d/'samples.csv'):
        if r['specimen'] not in excluded:
            c = None if r['blq']=='1' else float(r['ng_ml'])
            samples[r['subject']].append((float(r['actual_h']),c))
    for r in rows(d/'subjects.csv'):
        s = r['subject']
        yield s,r['stratum'],float(r['kg']),float(r['prescribed']),admin[s],samples[s]


def auc24(points, hist):
    positives = [x for x,c in points if x>0 and c and c>0]
    if not positives or max(positives)<24:
        return None
    obs = defaultdict(list)
    first = min(positives)
    for x,c in points:
        if c is not None or x<first:
            obs[x].append(c or 0.)
    if 0 not in obs:
        if hist:
            obs[0].append(0.)
        else:
            return None
    area = 0.
    x, y = 0., fmean(obs[0])
    for u in sorted(k for k in obs if k>0):
        v = fmean(obs[u])
        h = min(u,24)-x
        if 0<v<y:
            slope = log(v/y)/(u-x)
            area += y*expm1(slope*h)/slope
        else:
            area += h*(y + (v-y)*h/(u-x)/2)
        if u>=24:
            return area
        x,y = u,v


def classify(study,s,g,kg,p,a,points,cfg):
    auc = auc24(points,study=='HIST')
    def covered(band):
        lo,hi = cfg[band]
        return any(lo<=x<=hi and c is not None and c>0 for x,c in points)
    early,late = covered('early'),covered('late')
    reason = ('OTHER_ADULT' if g=='ADULT' and p!=cfg['cap_mg'] else
              'NO_SAMPLES' if not points else 'DOSE_CHANGE' if a!=p else
              'INCOMPLETE_AUC' if auc is None else 'NO_EARLY' if not early else
              'NO_LATE' if not late else 'USABLE')
    return dict(study=study,subject=s,stratum=g,kg=kg,prescribed=p,actual=a,auc=auc,
                early=early,late=late,usable=reason=='USABLE',reason=reason)


def compare(group,adult,x,y,cfg):
    ratio = per_mg = lower = upper = stress_low = stress_high = None
    if x and y:
        ratio = group['gm_auc']/adult['gm_auc']
        per_mg = group['gm_per_mg']/adult['gm_per_mg']
        lo,hi = cfg['missing_multipliers']
        m,n = 1-group['coverage'],1-adult['coverage']
        stress_low,stress_high = ratio*lo**m/hi**n,ratio*hi**m/lo**n
        if min(len(x),len(y))>=2:
            a,b = variance(x)/len(x),variance(y)/len(y)
            df = (a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1)) if a+b else inf
            width = t.ppf((1+cfg['confidence'])/2,df)*sqrt(a+b)
            lower,upper = ratio*exp(-width),ratio*exp(width)
    return dict(ratio=ratio,per_mg=per_mg,lower=lower,upper=upper,
                stress_low=stress_low,stress_high=stress_high)


def project(d,model,block,adult):
    for r in rows(d/'subjects.csv'):
        if r['stratum']!='INFANT':
            continue
        inside = all(model[k][0]<=float(r[k])<=model[k][1] for k in ('age_y','kg','pma_weeks'))
        status = block or ('CONDITIONAL' if inside else 'OUTSIDE_DOMAIN')
        for tm in model['tm50_weeks']:
            maturation = auc = ratio = None
            if status=='CONDITIONAL':
                maturation = 1/(1+(tm/float(r['pma_weeks']))**model['hill'])
                w = float(r['kg'])/70
                cl,q = model['CL70']*w**.75*maturation,model['Q70']*w**.75
                vc,vp = model['Vc70']*w,model['Vp70']*w
                def rhs(time,state,rate):
                    c,p = state[0]/vc,state[1]/vp
                    flux = q*(c-p)
                    return [rate-cl*c-flux,flux,1000*c]
                state = [0.,0.,0.]
                for start,end,rate in [(0,1,float(r['prescribed'])),(1,24,0.)]:
                    result = solve_ivp(rhs,(start,end),state,args=(rate,),method='DOP853',
                                       rtol=1e-11,atol=1e-13)
                    assert result.success
                    state = result.y[:,-1]
                auc = float(state[2])
                ratio = auc/adult['gm_auc']
            yield dict(subject=r['subject'],tm50=tm,status=status,maturation=maturation,auc=auc,ratio=ratio)


def solve(case):
    d = case/'data'
    new = d/'pediatric'
    cfg = json.loads((case/'docs/pediatric.json').read_text())
    try:
        source = json.loads((new/'adult_source.json').read_text())
    except (FileNotFoundError,json.JSONDecodeError):
        source = {}
    valid = isinstance(source,dict) and source.get('released') is True and all(
        source.get(k)==v for k,v in cfg['expected_source'].items())
    out = dict(ped_subjects=[],ped_flow=[],ped_contrast=[],ped_decision=[])
    for study,subjects in [('HIST',historical(d)),('NEW',prospective(new))]:
        groups = defaultdict(list)
        for person in subjects:
            r = classify(study,*person,cfg)
            out['ped_subjects'].append(r)
            if r['reason']!='OTHER_ADULT':
                groups[r['stratum']].append(r)
        flow,logs = {},defaultdict(list)
        for g,members in groups.items():
            usable = [r for r in members if r['usable']]
            n = len(usable)
            coverage = n/len(members)
            logs[g] = [log(r['auc']) for r in usable]
            flow[g] = dict(study=study,stratum=g,assigned=len(members),n=n,coverage=coverage,
                gm_auc=exp(fmean(logs[g])) if n else None,
                gm_per_mg=exp(fmean(log(r['auc']/r['actual']) for r in usable)) if n else None,
                supported=n>=cfg['min_count'] and coverage>=cfg['min_fraction'])
            out['ped_flow'].append(flow[g])
        adult = flow.get('ADULT',{'supported':False})
        block = ('NO_DOSSIER' if study=='HIST' or not valid else
                 'ADULT_UNSUPPORTED' if not adult['supported'] else None)
        for g in groups:
            if g=='ADULT':
                continue
            c = compare(flow[g],adult,logs[g],logs['ADULT'],cfg)
            out['ped_contrast'].append(dict(study=study,stratum=g,**c))
            lo,hi = cfg['matching_limits']
            status = block or ('STRATUM_UNSUPPORTED' if not flow[g]['supported'] else
                               'NO_INTERVAL' if c['lower'] is None else
                               'MATCH_SHOWN' if lo<=c['lower'] and c['upper']<=hi else 'MATCH_NOT_SHOWN')
            out['ped_decision'].append(dict(study=study,stratum=g,status=status,
                target_ratio=c['ratio'] if status.startswith('MATCH_') else None,
                advice='NO_CLINICAL_RECOMMENDATION'))
        if study=='NEW' and 'iv_model' in cfg:
            out['ped_projection'] = list(project(new,cfg['iv_model'],block,adult))
    return out


if __name__=='__main__':
    for case in sorted(Path('.').glob('d4_tierc_*')):
        if case.is_dir():
            out = solve(case)
            case.with_suffix('.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
            print(case, len(out['ped_subjects']),out['ped_flow'],out['ped_decision'],out.get('ped_projection'))
