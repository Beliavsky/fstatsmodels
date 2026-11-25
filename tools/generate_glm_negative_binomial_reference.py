#!/usr/bin/env python3
"""Deterministic statsmodels 0.14.6 reference fixtures for fixed-alpha NB2 GLM.

Each case includes offsets, exposures, frequency weights, and variance weights.
No Python source is copied into the Fortran implementation.
"""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from scipy.stats import nbinom

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / 'test' / 'fixtures' / 'glm_negative_binomial_reference.dat'
rng=np.random.default_rng(971392)

def put(handle, a):
    z=np.asarray(a,dtype=float).flatten(order='F')
    handle.write(' '.join(f'{v:.17e}' for v in z)+'\n')

cases=[]
for case in range(48):
    n=45+case%6*13
    p=2+case%3
    alpha=[0.12,0.35,0.8,1.5,2.8,0.6][case%6]
    insert=(case%2==0)
    x=rng.normal(size=(n,p))*.65
    # Sometimes pass an intercept explicitly; other cases require prepending it.
    if not insert:
        x[:,0]=1.0
    design=np.column_stack([np.ones(n),x]) if insert else x.copy()
    coeff=np.array([.15]+[.25*(-1)**i/(1+i*.3) for i in range(design.shape[1]-1)])
    off=rng.normal(0,.14,n) if case%4!=0 else np.zeros(n)
    exposure=rng.uniform(.75,1.4,n) if case%5!=0 else np.ones(n)
    freq=rng.integers(1,4,n).astype(float) if case%3==0 else np.ones(n)
    var=rng.uniform(.55,1.65,n) if case%4==1 else np.ones(n)
    true_mu=np.exp(design@coeff+off+np.log(exposure))
    y=rng.negative_binomial(1/alpha, 1/(1+alpha*true_mu)).astype(float)
    model=sm.GLM(y,design,family=sm.families.NegativeBinomial(alpha=alpha),
                 offset=off,exposure=exposure,freq_weights=freq,var_weights=var)
    res=model.fit(maxiter=500,tol=1e-13,scale=1.0)
    assert np.all(np.isfinite(res.params))
    assert res.scale==1.0
    cases.append((n,p,alpha,insert,y,x,off,exposure,freq,var,res))

with TARGET.open('w') as fout:
    fout.write(f'{len(cases)}\n')
    for n,p,alpha,insert,y,x,off,exposure,freq,var,res in cases:
        fout.write(f'{n} {p} {alpha:.17e} {int(insert)}\n')
        for arr in (y,x,off,exposure,freq,var,res.params,res.cov_params(),res.bse,
                    res.fittedvalues,nbinom.pmf(0,1/alpha,1/(1+alpha*res.fittedvalues))):
            put(fout,arr)
        put(fout,[res.llf,res.deviance,res.pearson_chi2,res.aic,res.bic_llf,res.df_resid])
print('wrote',len(cases),'cases to',TARGET,'size',TARGET.stat().st_size)
