#!/usr/bin/env python3
"""Reproducible GP-1/GP-2 regression fixtures from statsmodels 0.14.6.

Use original statsmodels likelihood, score, Hessian, and GP distribution; the
Fortran formulas are independent and are compared numerically by the test.
"""
from __future__ import annotations
import warnings
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from statsmodels.discrete.discrete_model import GeneralizedPoisson
from statsmodels.distributions.discrete import genpoisson_p

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'generalized_poisson_reference.dat'
RNG = np.random.default_rng(20261123210)
TARGET = 32


def write(fp, data):
    fp.write(' '.join(f'{float(v):.17e}' for v in np.asarray(data).ravel()) + '\n')


def fit_model(model, start):
    n = model.endog.size
    def fun(theta):
        return -float(model.loglike(theta)) / n
    def jac(theta):
        return -model.score(theta) / n
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        result = minimize(fun, start, jac=jac, method='BFGS', options={'gtol': 1e-11, 'maxiter': 300})
    theta = result.x
    for _ in range(10):
        gradient = model.score(theta)
        if max(abs(gradient)) / n < 2e-10:
            break
        hess = model.hessian(theta)
        direction = np.linalg.solve(-hess, gradient)
        old = model.loglike(theta)
        scale = 1.0
        while scale > 1e-12:
            candidate = theta + scale * direction
            trial = model.loglike(candidate)
            if np.isfinite(trial) and trial > old:
                theta = candidate
                break
            scale /= 2
        else:
            break
    return theta

with OUT.open('w') as f:
    f.write(f'{TARGET}\n')
    num = 0
    attempts = 0
    while num < TARGET:
        attempts += 1
        if attempts > 8 * TARGET:
            raise RuntimeError('Insufficient admissible convergent GP data sets')
        p = 1 + num % 2
        k = 2 + (num // 4) % 2
        n = 125 + 17 * (num % 4)
        intercept = int(num % 5 == 0)
        has_off = int(num % 3 != 1)
        has_exp = int(num % 4 != 1)
        x = np.column_stack((np.ones(n), RNG.normal(scale=.75, size=(n, k-1))))
        beta = np.r_[0.75+0.06*(num%3), RNG.normal(scale=.22, size=k-1)]
        off = RNG.normal(scale=.13, size=n) if has_off else np.zeros(n)
        exp = RNG.uniform(.78, 1.38, size=n) if has_exp else np.ones(n)
        combined = off+np.log(exp)
        mu = np.exp(x @ beta+combined)
        alpha = .10+.045*(num%5)
        # Invert statsmodels' own GP-1/GP-2 distribution on an ample support grid.
        grid = np.arange(600, dtype=int)
        pmf = genpoisson_p.pmf(grid[None, :], mu[:, None], alpha, p)
        cdf = np.cumsum(pmf, axis=1)
        if not np.all(np.isfinite(cdf)) or min(cdf[:, -1]) < 1 - 3e-8:
            print('Incomplete GP probability grid; minimum tail sum:',min(cdf[:,-1])); continue
        uniforms = RNG.uniform(.0001, .9999, n)
        y = (uniforms[:, None] > cdf).sum(axis=1).astype(int)
        model = GeneralizedPoisson(y, x, p=p, offset=combined)
        start = np.r_[beta, .15]
        with np.errstate(all='ignore'):
            theta = fit_model(model, start)
        score = model.score(theta)
        info = -model.hessian(theta)
        if (max(abs(score)) / n > 1e-8 or np.linalg.eigvalsh(info).min() < 1.e-4
                or theta[-1] < 0.005 or theta[-1] > 3.0 or not np.all(np.isfinite(info))):
            print(f'Skip attempt {attempts}: p={p},alpha={theta[-1]:.3g},grad={max(abs(score))/n:.2g}',flush=True)
            continue
        cov = np.linalg.inv(info)
        bse = np.sqrt(np.diag(cov))
        trial = theta + RNG.normal(scale=.06, size=k+1)
        trial[-1] = max(.04, trial[-1])
        trial_ll = model.loglike(trial)
        trial_score = model.score(trial)
        trial_info = -model.hessian(trial)
        fitted_mu = np.exp(x@theta[:-1]+combined)
        fitted_var = fitted_mu*(1+theta[-1]*fitted_mu**(p-1))**2
        probs = genpoisson_p.pmf(np.arange(7)[None,:],fitted_mu[:,None],theta[-1],p)
        # Extra verification that the Python statsmodels Hessian is actually
        # the derivative of its score to numerical precision.
        if num==0 or num==1:
            for j in range(k+1):
                h = 1e-5
                v = np.zeros(k+1);v[j] = h
                approx = -(model.score(trial+v)-model.score(trial-v))/(2*h)
                assert np.allclose(approx,trial_info[:,j],rtol=1e-7,atol=1e-6)
        f.write(f'{n} {k} {p} {intercept} {has_off} {has_exp}\n')
        for i in range(n):
            f.write(f'{y[i]} ')
            write(f, [*x[i],off[i],exp[i]])
        write(f,trial)
        write(f,[trial_ll])
        write(f,trial_score)
        for row in trial_info: write(f,row)
        write(f,theta)
        write(f,bse)
        for row in cov: write(f,row)
        write(f,fitted_mu)
        write(f,fitted_var)
        for row in probs: write(f,row)
        write(f,[model.loglike(theta),-2*model.loglike(theta)+2*(k+1),
                 -2*model.loglike(theta)+np.log(n)*(k+1)])
        f.write(f'{k if intercept else k} {n-k-1}\n')  # df_model adjusted by intercept separately in test
        num += 1
        print(f'Generated {num}/{TARGET} p={p}, n={n}, alpha={theta[-1]:.4f}, grad={max(abs(score))/n:.2g}',flush=True)
print(f'Wrote {TARGET} statsmodels v0.14.6 reference data sets to {OUT}')

# Separate fixed-parameter underdispersion checks.  These are not optimizers:
# each count is well within the finite-support region for negative alpha.
UNDER=ROOT/'test'/'fixtures'/'generalized_poisson_underdispersion.dat'
with UNDER.open('w') as f:
    f.write('8\n')
    for case in range(8):
        p=1+case%2
        n=24+3*(case%4)
        z=np.linspace(-1.,1.,n)
        x=np.column_stack([np.ones(n),z])
        y=np.mod(np.arange(n)*3+case,6)
        off=.04*np.cos(np.arange(n)*.7)
        exposure=.9+ .2*np.sin(np.arange(n)*.3)**2
        alpha=-.11 if p==1 else -.085
        theta=np.array([1.10+.02*case,.09,alpha])
        comb=off+np.log(exposure)
        mu=np.exp(x@theta[:2]+comb)
        a=1+alpha*mu**(p-1)
        b=mu+alpha*mu**(p-1)*y
        assert np.all(a>0.5) and np.all(b>0.5)
        model=GeneralizedPoisson(y,x,p=p,offset=comb)
        ll=model.loglike(theta)
        score=model.score(theta)
        info=-model.hessian(theta)
        prob=genpoisson_p.pmf(np.arange(6)[None,:],mu[:,None],alpha,p)
        f.write(f'{n} 2 {p}\n')
        for i in range(n):
            f.write(f'{y[i]} ')
            write(f,[*x[i],off[i],exposure[i]])
        write(f,theta);write(f,[ll]);write(f,score)
        for row in info: write(f,row)
        for row in prob: write(f,row)
print(f'Wrote 8 negative-dispersion reference cases to {UNDER}')
