#!/usr/bin/env python3
"""Generate independent statsmodels 0.14.6 fixtures for the v0.346 upstream audit."""
from pathlib import Path
import numpy as np
from statsmodels.stats import gof, proportion, rates, weightstats

rng = np.random.default_rng(346)
path = Path(__file__).resolve().parents[1] / 'test/data/upstream_inference_reference.txt'

def write(f, *items):
    def fmt(x):
        if isinstance(x, str):
            return x
        return format(float(x), '.17g')
    print(' '.join(fmt(x) for item in items for x in np.atleast_1d(item).ravel()), file=f)

with path.open('w') as f:
    cases = []
    for compare, methods in [('ratio', ['score','wald','score-log','wald-log','sqrt','exact-cond','cond-midp','etest-score','etest-wald']),
                             ('diff', ['score','wald','waldccv','etest-score','etest-wald'])]:
        for method in methods:
            for i in range(4 if method.startswith('etest') else 12):
                c1, c2 = rng.integers(1, 50, size=2)
                e1, e2 = rng.uniform(3, 40, size=2)
                low, upp = (0.7, 1.4) if compare == 'ratio' else (-0.3, 0.2)
                if i % 5 == 0: upp = low
                cases.append((c1,e1,c2,e2,low,upp,method,compare))
    cases += [(0, 1, 0, 1, 1, 1, 'exact-cond', 'ratio'), (0, 8, 3, 8, .7, 1.4, 'exact-cond','ratio')]
    write(f,len(cases))
    for c1,e1,c2,e2,low,upp,method,compare in cases:
        res = rates.nonequivalence_poisson_2indep(c1,e1,c2,e2,low,upp,method=method,compare=compare)
        a = rates.test_poisson_2indep(c1,e1,c2,e2,value=low,method=method,compare=compare,alternative='smaller')
        b = rates.test_poisson_2indep(c1,e1,c2,e2,value=upp,method=method,compare=compare,alternative='larger')
        write(f,c1,e1,c2,e2,low,upp,method,compare,res.statistic,res.pvalue,a.statistic,a.pvalue,b.statistic,b.pvalue)
    cases = [(p,h,a) for p in [0.,1e-12,.01,.2,.5,.9,1.] for h in [.001,.01,.05,.2] for a in [.001,.05,.2,.9]]
    write(f,len(cases))
    for p,h,a in cases:
        write(f,p,h,a,proportion.samplesize_confint_proportion(p,h,a))
    write(f,144)
    for i in range(144):
        n = int(rng.integers(2,20)); p = rng.lognormal(0,2,n); q = rng.lognormal(0,2,n)
        p *= 10.**int(rng.integers(-80,80)); q *= 10.**int(rng.integers(-80,80))
        if i%7==0: q=p.copy()
        nobs = int(rng.integers(3,1000)); df=n-1
        write(f,n,nobs,df); write(f,p); write(f,q)
        write(f,*(gof.chisquare_effectsize(p,q,correction=c,cohen=b) for c in [None,(nobs,df)] for b in [True,False]))
    write(f,144)
    for i in range(144):
        n,m=rng.integers(5,42,2); m=0 if i%3==0 else m
        x=rng.normal(size=n); y=rng.normal(loc=.5,scale=1.8,size=m) if m else None
        ddof=[0.,1.,.5,2.,-1.,3.25][i%6]; val=float(rng.uniform(-1,1)); alpha=[.01,.05,.1,.4][i%4]
        alt=['two-sided','larger','smaller'][i//2%3]; mode=['pooled','unequal'][i%2]; low,upp=-.7,.8
        t,p=weightstats.ztest(x,y,val,alt,mode,ddof)
        ci=weightstats.zconfint(x,y,val,alpha,alt,'pooled',ddof)
        pv,a,b=weightstats.ztost(x,low,upp,y,mode,ddof)
        write(f,n,m,ddof,val,alpha,alt,mode,low,upp); write(f,x)
        if m: write(f,y)
        write(f,t,p,*ci,pv,*a,*b)
print(path)
