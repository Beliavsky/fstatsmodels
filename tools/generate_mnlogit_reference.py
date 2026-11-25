#!/usr/bin/env python3
"""Generate reproducible multinomial-logit reference values with statsmodels 0.14.6.

The fixture includes independent likelihood, score, Hessian, MLE covariance,
probabilities, and information-criterion values. No Python is needed at runtime.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'mnlogit_reference.dat'
RNG = np.random.default_rng(20261123)
CASES = 60


def write_values(fp, values):
    fp.write(' '.join(f'{float(v):.17e}' for v in np.asarray(values).ravel())+'\n')


def softmax(values):
    z=np.column_stack((np.zeros(values.shape[0]),values))
    z-=np.max(z,axis=1,keepdims=True)
    ep=np.exp(z)
    return ep/ep.sum(axis=1,keepdims=True)


with OUT.open('w') as f:
    f.write(str(CASES)+'\n')
    for ix in range(CASES):
        j=3+ix%3  # 3, 4, and 5 outcome classes
        k=2+(ix//3)%3  # intercept plus 1-3 covariates
        n=100+(ix%5)*28+(ix//15)*8
        z=RNG.normal(size=(n,k-1))
        X=np.column_stack([np.ones(n),z])
        true_params=RNG.normal(scale=0.24,size=(k,j-1))
        true_params[0,:]=RNG.normal(scale=0.20,size=j-1)
        pp=softmax(X@true_params)
        y=(RNG.uniform(size=n)[:,None]>np.cumsum(pp,axis=1)).sum(axis=1).astype(int)
        # Guarantee all categories, avoiding an ambiguous statsmodels baseline.
        for cl in range(j):
            if not np.any(y==cl):
                y[cl]=cl
        mod=sm.MNLogit(y,X)
        res=mod.fit(method='newton',maxiter=150,tol=1e-12,disp=False)
        if not bool(res.mle_retvals['converged']):
            raise RuntimeError(f'Reference optimization did not converge in case {ix}')
        if not np.all(np.isfinite(res.bse)):
            raise RuntimeError(f'Singular reference information in case {ix}')
        trial=res.params+RNG.normal(scale=0.11,size=(k,j-1))
        trial_flat=np.asarray(trial).reshape(-1,order='F')
        trial_ll=mod.loglike(trial_flat)
        trial_score=mod.score(trial_flat)
        trial_info=-mod.hessian(trial_flat)
        predicted=np.asarray(res.predict(X))
        add=int(ix%5==0)
        f.write(f'{n} {k} {j} {add}\n')
        for yi, row in zip(y,X):
            f.write(str(yi)+' '+' '.join(f'{v:.17e}' for v in row)+'\n')
        write_values(f,trial_flat)
        write_values(f,[trial_ll])
        write_values(f,trial_score)
        for row in trial_info:write_values(f,row)
        write_values(f,res.params.reshape(-1,order='F'))
        write_values(f,res.bse.reshape(-1,order='F'))
        write_values(f,res.pvalues.reshape(-1,order='F'))
        for row in np.asarray(res.cov_params()): write_values(f,row)
        for row in predicted:write_values(f,row)
        write_values(f,[res.llf,res.llnull,res.llr,res.prsquared,res.aic,res.bic])
        f.write(f'{int(res.df_model)} {int(res.df_resid)}\n')
print(f'Wrote {CASES} MNLogit statsmodels 0.14.6 reference cases to {OUT}')
