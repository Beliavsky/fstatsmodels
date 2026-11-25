#!/usr/bin/env python3
"""Generate reproducible censored local-linear kernel references from statsmodels 0.14.6.

The older KernelCensoredReg implementation squeezes the exogenous array for
one predictor, so all Python parity fixtures use two or three predictors.
The Fortran tests additionally check single-predictor behavior independently.
"""
from pathlib import Path
import numpy as np
import statsmodels
from statsmodels.nonparametric.kernel_regression import KernelCensoredReg

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/censored_kernel_reference.dat'
rng = np.random.default_rng(20261124)
assert statsmodels.__version__ == '0.14.6', statsmodels.__version__


def vec(f, x):
    a = np.asarray(x, dtype=float).ravel()
    f.write(' '.join(f'{z:.17e}' for z in a) + '\n')


cases = []
for case in range(48):
    k = 2 + (case % 2)
    n = 23 + (case * 7) % 37
    m = 3 + case % 4
    x = rng.normal(loc=0.0, scale=0.85, size=(n, k))
    # Uncorrelated, mildly nonlinear regression surface with noise.
    latent = 0.45 + 0.78*x[:, 0] - 0.39*x[:, 1] + 0.2*np.sin(1.3*x[:, 0])
    if k == 3:
        latent += 0.24*x[:, 2]
    latent += rng.normal(scale=0.26, size=n)
    cap = float(np.quantile(latent, 0.55 + 0.08*(case%3)))
    if case % 7 == 0:
        # Exercise nontrivial Kaplan-Meier redistribution when an event lies
        # above the exact censoring code used by statsmodels.
        y = latent.copy()
        y[np.argsort(abs(latent-cap))[:(n//7)]] = cap
    else:
        y = np.minimum(latent, cap)
    bw = rng.uniform(0.45, 1.45, size=k)
    xpred = rng.normal(scale=0.9, size=(m, k))
    kr = KernelCensoredReg(y, x, var_type='c'*k, reg_type='ll', bw=bw, censor_val=cap)
    mean, slopes = kr.fit(xpred)
    weights = np.zeros(n)
    weights[kr.sortix] = kr.W_in.ravel()
    cv = float(np.squeeze(kr.cv_loo(bw, kr._est_loc_linear)))
    assert np.isfinite(mean).all() and np.isfinite(slopes).all() and np.isfinite(cv)
    cases.append((n,k,m,cap,bw,y,x,xpred,weights,mean,slopes,cv))

with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for n,k,m,cap,bw,y,x,xpred,weights,mean,slopes,cv in cases:
        f.write(f'{n} {k} {m} {cap:.17e}\n')
        vec(f,bw)
        vec(f,y)
        for j in range(k): vec(f,x[:,j])
        for j in range(k): vec(f,xpred[:,j])
        vec(f,weights)
        vec(f,mean)
        for j in range(k): vec(f,slopes[:,j])
        vec(f,[cv])
print(f'Generated {len(cases)} statsmodels {statsmodels.__version__} datasets in {OUT}')
