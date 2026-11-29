#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Reference shape tests via direct primal optimization of positive weights."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2
from statsmodels.emplike.descriptive import DescStat
ROOT = Path(__file__).resolve().parents[1]


def shape_and_jac(a, w):
    # w=n*p; normalize for trial evaluations off the simplex.
    s = w.sum()
    q = w/s
    mu = q @ a
    d = a-mu
    m2, m3, m4 = (q @ d**k for k in (2, 3, 4))
    dm2 = (d*d-m2)/s
    dm3 = (d**3-m3-3*m2*d)/s
    dm4 = (d**4-m4-4*m3*d)/s
    skew = m3/m2**1.5
    pearson = m4/m2**2
    return np.array([skew, pearson-3]), np.array([
        dm3/m2**1.5-1.5*skew*dm2/m2,
        dm4/m2**2-2*pearson*dm2/m2])


def primal(a, mode, target, starts):
    n = len(a)
    idx = [[0], [1], [0, 1]][mode-1]
    cons = [{'type':'eq', 'fun':lambda w: w.mean()-1,
             'jac':lambda w: np.ones(n)/n},
            {'type':'eq', 'fun':lambda w: shape_and_jac(a,w)[0][idx]-target[idx],
             'jac':lambda w: shape_and_jac(a,w)[1][idx]}]
    candidates = []
    for w in starts:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            r = minimize(lambda w: -2*np.log(w).sum(), w,
                         jac=lambda w: -2/w, method='SLSQP', constraints=cons,
                         bounds=[(1e-9,n)]*n,
                         options={'ftol': 1e-12, 'maxiter': 800})
        if max(abs(r.x.mean()-1), np.max(abs(cons[1]['fun'](r.x)))) < 2e-8:
            jac = np.vstack([cons[0]['jac'](r.x), cons[1]['jac'](r.x)])
            grad = -2/r.x
            mult = np.linalg.lstsq(jac.T, grad, rcond=None)[0]
            if np.max(np.abs(grad-jac.T@mult)) < 5e-5:
                candidates.append(r)
    if not candidates:
        raise RuntimeError(f'Primal optimization failed: {mode} {target}')
    r = min(candidates, key=lambda q: q.fun)
    return max(0.,r.fun), r.x/n


def main():
    rng = np.random.default_rng(470235)
    cases = []
    upstream = 0
    max_upstream = 0.
    upstream_nan = 0
    upstream_other = 0
    upstream_by_mode = [0,0,0]
    for i in range(32):
        n = [20, 31, 48, 75][i%4]
        kind = i%6
        a = [lambda: rng.normal(size=n), lambda: rng.gamma(2, size=n),
             lambda: rng.standard_t(5,size=n), lambda: rng.uniform(-2,3,size=n),
             lambda: rng.lognormal(0,.65,size=n),
             lambda: rng.normal(size=n)+2*(rng.random(n)>.75)][kind]()
        if i>=28:
            a = rng.normal(size=n)
            a[:2]=[-3.1,3.3]
        if i%7==0:
            a = np.round(a,1)
        a = (a-a.mean())/a.std()
        w = np.exp((.17 if i%3 else .50)*rng.normal(size=n))
        if 24<=i<28:
            w = np.exp(1.15*rng.normal(size=n))
        if i%8==0 and i<24:
            w = np.ones(n)
        w /= w.mean()
        empirical = shape_and_jac(a,np.ones(n))[0]
        desired = shape_and_jac(a,w)[0]
        for mode in (1,2,3):
            target = desired.copy()
            if i%8!=0 and i%5==0:
                target = empirical+1.5*(desired-empirical)
            if i>=28:
                target = np.zeros(2)
            stat, weights = primal(a,mode,target,[np.ones(n),w])
            df = 2 if mode==3 else 1
            pvalue = chi2.sf(stat,df)
            mu = weights@a
            var = weights@(a-mu)**2
            scale = [1., .003, 130., 1.5, .5, 10000.][i%6]
            shift = [0., 12., -50., 0., 100., 1e6][i%6]
            x = shift+scale*a
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                try:
                    desc=DescStat(4*a)  # positive rescaling avoids negative variance trial at unit scale
                    if mode==1:
                        ss=desc.test_skew(target[0])[0]
                    elif mode==2:
                        ss=desc.test_kurt(target[1])[0]
                    else:
                        ss=desc.test_joint_skew_kurt(*target)[0]
                    err=abs(ss-stat)/max(1.,stat)
                    if np.isfinite(err) and err<2e-5:
                        upstream+=1
                        upstream_by_mode[mode-1]+=1
                        max_upstream=max(max_upstream,err)
                    elif not np.isfinite(ss):
                        upstream_nan+=1
                    else:
                        upstream_other+=1
                except (ValueError, FloatingPointError, np.linalg.LinAlgError, OverflowError):
                    upstream_other+=1
            cases.append((mode,x,target,stat,pvalue,shift+scale*mu,scale**2*var,weights))
    path=ROOT/'test'/'fixtures'/'emplike_shape_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for mode,x,t,stat,p,mu,var,w in cases:
            f.write(f'{mode} {len(x)} '+' '.join(f'{v:.17e}' for v in [*t,stat,p,mu,var])+'\n')
            for xx,ww in zip(x,w):
                f.write(f'{xx:.17e} {ww:.17e}\n')
    print(f'{len(cases)} independent primal cases; {upstream} also match statsmodels, max scaled upstream error {max_upstream:.3e}')
    print(f'Upstream matches by skew/kurt/joint: {upstream_by_mode}; nonfinite: {upstream_nan}; other: {upstream_other}')

if __name__=='__main__':
    main()
