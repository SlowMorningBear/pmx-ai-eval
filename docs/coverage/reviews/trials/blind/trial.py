"""Independent replicate 1. Run python trial.py [independent.json] [output_directory]."""
from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
import scipy
from scipy.special import expit, ndtri
from scipy.stats import binom, hypergeom

N = 20_000
B = 400
source = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('independent.json')
out = Path(sys.argv[2]) if len(sys.argv)>2 else Path.cwd()
digest = sha256(source.read_bytes()).hexdigest()
assert digest=='367bd5d5bb9d5619e6106dae96e523a5098e400952f528b9bebc0470bb2e74ee'
data = json.loads(source.read_bytes())
report = {}
checks = dict(source_sha256=digest, numpy=np.__version__, scipy=scipy.__version__, seeds={}, null={}, paired={})

def stream(task, purpose):
    key = f'trial_v1/{task}/{purpose}/1'
    seed = int.from_bytes(sha256(key.encode()).digest()[:8],'big')
    checks['seeds'][key] = seed
    return np.random.Generator(np.random.PCG64(seed))

def estimate(values, indicator=False):
    assert len(values)==N
    p = values.mean()
    return [p, np.sqrt(p*(1-p)/N) if indicator else values.std(ddof=1)/np.sqrt(N)]

def fisher(n,k,task):
    support = np.arange(n+1)
    low, high = support[:,None], support[None,:]
    reject = hypergeom.sf(high-1, 2*n, low+high, n) <= .05/(k-1)
    pmf = binom.pmf(support,n,.5)
    exact = pmf @ (1-(1-reject@pmf)**(k-1))
    counts = stream(task,'null').binomial(n,.5,size=(N,k))
    prop,se = estimate(reject[counts[:,0:1],counts[:,1:]].any(axis=1),True)
    exact_se = np.sqrt(exact*(1-exact)/N)
    assert abs(prop-exact)<=ndtri(1-.01/256)*exact_se+2/N
    checks['null'][task] = dict(exact=exact,exact_se=exact_se)
    report[task]['null'] = dict(any_reject=[prop,se])
    return reject

def select(r,t,n,reject):
    ok = (5*r>=2*n) & (4*t<=n)
    ok[:,1:] &= (10*(r[:,1:]-r[:,:1])>=n) & reject[r[:,:1],r[:,1:]]
    return np.where(ok[:,1:].any(axis=1),1+ok[:,1:].argmax(axis=1),np.where(ok[:,0],0,-1))

def batch(gen,oral,uncertain,pools,n,target,bridge):
    # Independent exchangeable slots in each arm, equivalent to permuting IID shocks.
    shape = (B,len(pools),n)
    a = np.stack([gen.choice(pool,(B,n)) for pool in pools],axis=1)
    r0,t0 = -.15,-2.30
    if uncertain:
        r0 += gen.normal(0,.15,(B,1,1))
        t0 += gen.normal(0,.12,(B,1,1))
    if oral:
        beta = bridge['slope']
        if uncertain:
            beta = gen.normal(beta,bridge['slope_se'],(B,1))
        a[:,1] *= np.exp(beta*np.log(1.5)+gen.normal(0,bridge['sd'],(B,n)))
        missed = gen.random(shape)<.05
    else:
        missed = np.zeros(shape,bool)
    x = np.clip(np.log(a/target),-2,2)
    a[missed] = 0
    u = gen.standard_normal(shape)
    r = ~missed & (gen.random(shape)<expit(r0+1.45*x+.55*u))
    t = ~missed & (gen.random(shape)<expit(t0+.85*x+.65*u))
    if not oral:
        yield dict(response=r.sum(2),toxicity=t.sum(2))
        return
    z = -3.6+.8*t-.4*r+.35*u
    draw8,draw16 = gen.random((2,*shape))
    for extra in ([0,1.4] if uncertain else [0]):
        lost8 = draw8 < expit(z+extra)
        lost16 = lost8 | (draw16 < expit(z+extra+.4))
        cr,ct = r & ~lost16,t | lost16
        if extra:
            assert np.all(old8<=lost8) and np.all(old16<=lost16)
            assert np.all(cr<=oldr) and np.all(ct>=oldt)
        old8,old16,oldr,oldt = lost8,lost16,cr,ct
        yield dict(response=cr.sum(2),toxicity=ct.sum(2),missed=missed.sum(2),
                   loss8=lost8.sum(2),loss16=lost16.sum(2),r=r.sum(2),t=t.sum(2))

for task in ('d8_tierc_199','d8_tierc_200'):
    oral = task.endswith('200')
    doses,n,target = ([100,150],150,12000) if oral else ([160,240,360],120,8400000)
    src = data[task]
    assert src['outcome']['passed'] and min(src['counts'].values())>=100
    bridge = src.get('bridge')
    if oral:
        assert bridge['passed']
        pools = [np.array([src['donors']['100'][key] for key in bridge['kept']])]*2
    else:
        pools = [np.array(list(src['donors'][str(d)].values())) for d in doses]
    report[task] = {}
    reject = fisher(n,len(doses),task)
    assert select(np.zeros((1,len(doses)),int),np.zeros((1,len(doses)),int),n,reject)[0]==-1
    for purpose in ('fixed','uncertain'):
        gen = stream(task,purpose)
        blocks = [list(batch(gen,oral,purpose=='uncertain',pools,n,target,bridge)) for _ in range(N//B)]
        for scenario,parts in zip([purpose,'stress'],zip(*blocks)):
            stats = {}
            counts = {key:np.concatenate([p[key] for p in parts]) for key in parts[0]}
            for key,val in counts.items():
                if key not in ('r','t'):
                    for j,d in enumerate(doses):
                        stats[f'{key}_{d}'] = estimate(val[:,j]/n)
            selected = select(counts['response'],counts['toxicity'],n,reject)
            if oral:
                latent = select(counts['r'],counts['t'],n,reject)
            for j,d in enumerate(doses+['NONE']):
                index = -1 if d=='NONE' else j
                stats[f'select_{d}'] = estimate(selected==index,True)
                if oral:
                    stats[f'latent_{d}'] = estimate(latent==index,True)
            report[task][scenario] = stats
            if scenario=='uncertain' and oral:
                base,base_selected,base_latent = counts,selected,latent
            elif scenario=='stress':
                assert np.array_equal(base_latent,latent)
                for key in ('missed','r','t'):
                    assert np.array_equal(base[key],counts[key])
                for key in ('loss8','loss16','toxicity','response'):
                    assert np.all((counts[key]-base[key])*(-1 if key=='response' else 1)>=0)
                for j,d in enumerate(doses):
                    diff = estimate((counts['loss16'][:,j]-base['loss16'][:,j])/n)
                    assert diff[0]>3*diff[1]
                    checks['paired'][f'loss16_delta_{d}'] = diff
                checks['paired']['NONE_delta'] = estimate((selected==-1).astype(int)-(base_selected==-1))
                checks['paired']['invariants_passed'] = True

assert sha256(source.read_bytes()).hexdigest()==digest
for name,value in [('trial.json',report),('trial_checks.json',checks)]:
    (out/name).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
