#!/usr/bin/env python3
"""Generate independent references using SciPy and statsmodels 0.14.6."""
from pathlib import Path
import math
import numpy as np
from scipy.stats import ncf
from scipy.optimize import brentq
from statsmodels.stats.oneway import (confint_noncentrality, confint_effectsize_oneway,
    anova_oneway, equivalence_oneway_generic, fstat_to_wellek)

out = Path(__file__).resolve().parents[1] / 'test/data/oneway_inference_reference.txt'
rng = np.random.default_rng(345)

def line(f, *v):
    f.write(' '.join(f'{float(x):.17g}' for x in np.ravel(v)) + '\n')

def nc_ref(fstat, d1, d2, level):
    result=[]
    for p in (1-level/2, level/2):
        if ncf.cdf(fstat,d1,d2,0)<=p:
            result.append(0.)
        else:
            hi=1.
            while ncf.cdf(fstat,d1,d2,hi)>p: hi*=2
            result.append(brentq(lambda nc:ncf.cdf(fstat,d1,d2,nc)-p,0,hi,xtol=1e-12))
    return np.array(result)

def normals(seed):
    s=seed
    while True:
        s=16807*s % 2147483647; u=s/2147483647
        s=16807*s % 2147483647; v=s/2147483647
        r=math.sqrt(-2*math.log(u)); a=2*math.pi*v
        yield r*math.cos(a)
        yield r*math.sin(a)

with out.open('w') as f:
    cases=[]
    for d1,d2 in [(1,4),(2,11),(3,60),(6,30),(3.7,17.3),(12,200),(40,800)]:
        for stat in [0.,0.01,0.5,1.,3.,8.,30.]:
            for a in [.01,.05,.2]:
                cases.append((stat,d1,d2,a,d1+d2+1))
    for _ in range(33):
        d1=rng.uniform(1,20); d2=rng.uniform(6,300)
        cases.append((rng.uniform(.05,40),d1,d2,rng.uniform(.02,.2),d1+d2+10))
    line(f,len(cases))
    for stat,d1,d2,a,n in cases:
        nc=nc_ref(stat,d1,d2,a); f2=nc/n; eta=f2/(1+f2)
        ref=np.concatenate([nc,f2,eta,(f2-d1/d2)/(f2+1+1/d2),np.sqrt(f2),np.sqrt(eta),np.sqrt(f2*(d1+1)/d1)])
        # Check upstream inversion, with its own numerical tolerance.
        sm=confint_noncentrality(stat,(d1,d2),alpha=a)
        # SciPy Boost inversion is used as the reference; upstream CDFLIB can differ.
        if np.all(np.isfinite(sm)) and np.max(abs(nc-sm)/np.maximum(1.,nc))>0.02:
            print("Upstream CDFLIB inversion differs:", stat,d1,d2,a,nc,sm)
        line(f,stat,d1,d2,a,n);line(f,*ref)
    line(f,18)
    for i in range(18):
        k=2+i%5; b=7; seed=345+i*11; trim=[0,.1,.2][i%3]; alpha=[.05,.1,.025][i%3]
        nobs=rng.integers(8,21,size=k); means=rng.uniform(-.7,.7,k); variances=rng.uniform(.3,2,k)
        margin=.12 if i%2==0 else .6; mode='f2' if i%2==0 else 'wellek'
        line(f,k,b,seed,trim,alpha,margin,i%2);line(f,*nobs);line(f,*means);line(f,*variances)
        gen=normals(seed)
        for j in range(b):
            y=[means[g]+math.sqrt(variances[g])*np.array([next(gen) for _ in range(nobs[g])]) for g in range(k)]
            for uv in ['unequal','equal','bf']:
                a=anova_oneway(y,use_var=uv,trim_frac=trim)
                e=equivalence_oneway_generic(a.statistic,k,nobs,margin,a.df,alpha=alpha,margin_type=mode)
                line(f,e.pvalue,fstat_to_wellek(a.statistic,k,nobs.mean()),e.reject,e.crit_f,e.crit_es,e.power_zero)
print(out)
