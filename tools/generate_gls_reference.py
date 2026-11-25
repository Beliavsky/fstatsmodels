#!/usr/bin/env python3
"""Generate independently checked statsmodels.GLS 0.14.6 regression fixtures.

Deterministic RNG; runs without invoking Fortran or its solvers.
"""
from pathlib import Path
import numpy as np
import statsmodels.api as sm

ROOT=Path(__file__).resolve().parents[1]
OUTPUT=ROOT/'test'/'fixtures'/'gls_reference.dat'
SEED=20261123
CASES=220

def line(file, vals):
    a=np.asarray(vals).ravel()
    file.write(' '.join(f'{v:.17e}' for v in a)+'\n')

rng=np.random.default_rng(SEED)
counts={}
with OUTPUT.open('w',encoding='ascii') as out:
    out.write(f'{CASES}\n')
    for case in range(CASES):
        n=int(rng.integers(8, 30))
        k=int(rng.integers(1, min(n-4,6)))
        mode=1+case%4  # 1 full, 2 diagonal, 3 scalar, 4 identity
        addconst=int(case%3==0)
        x=rng.normal(size=(n,k))
        x[:,0]+=np.linspace(-0.6,1.0,n)
        if case%7==0:
            # Already-constant design; add_constant must not duplicate it.
            x[:,0]=1.0
        if case%23==0 and k>=2:
            # Singular design: duplicated regressor exercises rank-aware SVD.
            x[:,-1]=x[:,0]
        X=sm.add_constant(x,has_constant='skip') if addconst else x
        beta=rng.normal(size=X.shape[1])
        y=X@beta+rng.normal(size=n)*rng.uniform(.2,.9)
        if mode==1:
            sd=np.exp(rng.normal(scale=.45,size=n))
            rho=float(rng.choice([-.65,-.3,.0,.55,.85]))
            # Mixed correlated/independent errors with positive definite Sigma.
            s=.18* np.eye(n) + np.outer(sd,sd)*rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
            if case%9==0:
                a=rng.normal(size=(n,n))
                s=s+(a@a.T)/n*.4
            s*=float(np.exp(rng.normal(scale=1.2)))
            counts['full']=counts.get('full',0)+1
        elif mode==2:
            s=np.diag(np.exp(rng.normal(size=n)))
            counts['diagonal']=counts.get('diagonal',0)+1
        elif mode==3:
            s=np.eye(n)*float(np.exp(rng.normal(scale=1.8)))
            counts['scalar']=counts.get('scalar',0)+1
        else:
            s=np.eye(n)
            counts['identity']=counts.get('identity',0)+1
        sigma={1:s,2:np.diag(s),3:s[0,0],4:None}[mode]
        model=sm.GLS(y,X,sigma=sigma)
        fit=model.fit()
        params=np.asarray(fit.params)
        assert np.all(np.isfinite(params))
        p=params.size
        out.write(f'{n} {k} {mode} {addconst} {p}\n')
        line(out,y)
        for row in x: line(out,row)
        for row in s: line(out,row)
        line(out,params)
        line(out,fit.bse)
        line(out,fit.pvalues)
        for row in fit.cov_params(): line(out,row)
        line(out,fit.fittedvalues)
        line(out,fit.resid)
        line(out,fit.wresid)
        logdet=np.linalg.slogdet(s)[1]
        stats=[fit.ssr,fit.scale,fit.llf,fit.aic,fit.bic,fit.rsquared,
               fit.rsquared_adj,fit.centered_tss,fit.fvalue,fit.f_pvalue,logdet]
        line(out,stats)
        out.write(f'{int(fit.df_model)} {int(fit.df_resid)} {int(fit.model.k_constant)}\n')
print('Wrote',OUTPUT,'cases',CASES,counts,'bytes',OUTPUT.stat().st_size)
