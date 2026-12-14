from independent import *

def row(table):
    with open('../draw1/'+table+'.csv') as f:
        return [r for r in csv.DictReader(f) if r['dose_id']=='D-MEAL001-2']

a,d,m = [row(k)[0] for k in ('assignment','dose','meal')]
for clock,ok in [('07:24:59',False),('07:25:00',True),('07:35:00',True),('07:35:01',False)]:
    r = eligibility(a,d,dict(m,start_utc='2026-01-12T'+clock+'Z'),'2026-01-05T08:00:00Z')
    assert r['reasons']==([] if ok else ['FED_LEAD'])
rows = row('samples')
rows[-2]['status']='BLQ'
q = profile(rows,100)
assert q['Cmax'] and q['AUClast'] and q['common_window'] and q['rate'] is q['AUCinf'] is None
for r in rows[-4:]:
    r.update(status='QUANTIFIED',ng_ml=str(100*math.exp(-.001*float(r['time_h']))))
q = profile(rows,100)
assert q['fraction']>.2 and q['half_life'] and q['CL_F'] is q['Vz_F'] is q['AUCinf'] is None
assert contained(.8,1.25) and not contained(.799999999,1.25)
assert decision(None,False)==decision(True,None)=='INSUFFICIENT'
a,b=[json.loads(Path(f+'.json').read_text()) for f in ('original','revised')]
assert {k for k in a['periods'] if a['periods'][k]!=b['periods'][k]}=={'D-MEAL001-2'}
assert all(a['periods'][k][e]==b['periods'][k][e] for e in endpoints for k in a['periods'])
assert len(a['periods'])==len(b['periods'])==48
groups = {}
for p in b['periods'].values():
    if p['subject'] in ('MEAL002','MEAL003','MEAL004'):
        groups.setdefault(p['subject'],[]).append(p)
for e in primary:
    assert contrast(groups,e)['ratio'] is None
    assert b['descriptive']['FASTED'][e]['n']==24 and b['descriptive']['FED'][e]['n']==23
    v=b['effects'][e]
    assert len(set(v['ids']))==23 and 'MEAL001' not in v['ids']
    naive=sum((1 if p['condition']=='FED' else -1)*math.log(p[e])
              for p in b['periods'].values() if p['subject'] in v['ids'])/v['n']
    assert abs(naive-v['estimate'])>5e-7
