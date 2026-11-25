#!/usr/bin/env python3
"""Create reproducible statsmodels 0.14.6 extreme-value-copula numerical oracles.

These fixtures are generated from the Python public interfaces and include
pseudo-maximum-likelihood solutions from scipy.optimize, independently of
Fortran's Nelder-Mead implementation.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.stats import norm
from scipy.special import expit, logit
from statsmodels.distributions.copula.extreme_value import ExtremeValueCopula
from statsmodels.distributions.copula.depfunc_ev import AsymLogistic, HR, AsymMixed

root = Path(__file__).resolve().parents[1]
output = root / 'test' / 'fixtures'
output.mkdir(exist_ok=True)
rng = np.random.default_rng(223030)
functions = {1: AsymLogistic(), 2: HR(), 3: AsymMixed()}

def model(k):
    return ExtremeValueCopula(functions[k])

def cond21(k, pars, u, v):
    x, y = -np.log(u), -np.log(v)
    t = x / (x + y)
    a = functions[k](t, *pars)
    deriv = functions[k].deriv(t, *pars)
    c = np.exp(-(x + y) * a)
    return c/u * (a + (1-t)*deriv)

def data_from_conditional(k, pars, n, seed):
    gen = np.random.default_rng(seed)
    u = gen.uniform(.01, .99, n)
    p = gen.uniform(.01, .99, n)
    v = np.array([brentq(lambda v_: cond21(k, pars, u_, v_)-p_,
                          1e-11, 1-1e-11, xtol=2e-13)
                  for u_, p_ in zip(u, p)])
    return np.column_stack((u, v))

def parse_z(k, z):
    if k == 2:
        return (float(np.exp(np.clip(z[0], -7, 7))),)
    return tuple(np.clip(expit(z), 1e-9, 1-1e-9))

def optimize_reference(k, data, start):
    cop = model(k)
    def objective(z):
        pars = parse_z(k, z)
        with np.errstate(all='ignore'):
            pdf = np.asarray(cop.pdf(data, args=pars))
            if not np.all(np.isfinite(pdf)) or np.any(pdf <= 0):
                return 1e90
            return -np.log(pdf).sum()
    starts = [np.log(start[0]) if k == 2 else logit(start),
              np.log(.9) if k == 2 else logit([.85, .85, .6])]
    starts = [np.atleast_1d(z) for z in starts]
    answers = [minimize(objective, z, method='Nelder-Mead',
                        options={'maxiter': 2200, 'xatol': 1e-9, 'fatol': 1e-10})
               for z in starts]
    result = min(answers, key=lambda ans: ans.fun)
    return -float(result.fun), parse_z(k, result.x)

cases = []
for k in (1,2,3):
    for idx in range(24):
        if k == 1:
            pars = (float(rng.uniform(.1, 1)), float(rng.uniform(.1, 1)),
                    float(rng.uniform(.15,.98)))
        elif k == 2:
            pars = (float(np.exp(rng.uniform(np.log(.19),np.log(3.5)))),)
        else:
            theta = float(rng.uniform(.15,.85))
            low = -theta/3 + .006
            high = (1-theta)/2 - .006
            pars = (theta, float(rng.uniform(low, high)))
        n = 52
        t = rng.uniform(.001,.999,n)
        u = rng.uniform(.015,.985,n)
        v = rng.uniform(.015,.985,n)
        if idx%3 == 0:
            u[:4] = [0.0001, .9999, .001, .99]
            v[:4] = [.99, .0001, .999, .01]
        dep = functions[k]
        cop = model(k)
        data = np.column_stack((u,v))
        d0 = dep(t,*pars)
        d1 = dep.deriv(t,*pars)
        d2 = dep.deriv2(t,*pars)
        cdf = cop.cdf(data, args=pars)
        pdf = cop.pdf(data, args=pars)
        logpdf = cop.logpdf(data, args=pars)
        cond_21 = np.array([cond21(k, pars, u_, v_) for u_,v_ in data])
        x,y = -np.log(u), -np.log(v)
        t_uv = x/(x+y)
        a_uv = dep(t_uv, *pars)
        first = dep.deriv(t_uv,*pars)
        cond_12 = np.asarray(cdf) / v * (a_uv - t_uv*first)
        if k == 2:
            # statsmodels' literal A + (1-t)A' loses many digits when
            # Huesler-Reiss density is extremely small. Evaluate the exact
            # equivalent factors Phi(lambda-g) and Phi(lambda+g) instead.
            lam=pars[0]
            g=np.log((1-t_uv)/t_uv)/(2*lam)
            zp=lam+g
            zm=lam-g
            curvature=(norm.pdf(zp)+norm.pdf(zm))/(2*lam*t_uv*(1-t_uv))
            positive=norm.cdf(zm)*norm.cdf(zp)+t_uv*(1-t_uv)*curvature/(x+y)
            logpdf=-(x+y)*a_uv-np.log(u)-np.log(v)+np.log(positive)
            pdf=np.exp(logpdf)
            cond_21=np.asarray(cdf)/u*norm.cdf(zm)
            cond_12=np.asarray(cdf)/v*norm.cdf(zp)
        assert np.min(pdf)>=0 and np.all(np.isfinite(pdf)),(k,idx)
        rows = np.column_stack((t,u,v,d0,d1,d2,cdf,pdf,logpdf,cond_21,cond_12))
        cases.append((k,pars,2-2*float(dep(.5,*pars)),rows))

path=output/'extreme_value_copula_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)}\n')
    for k,pars,tail,rows in cases:
        padded=(*pars,*(0. for _ in range(3-len(pars))))
        f.write(f'{k:d} '+ ' '.join(f'{v:.17e}' for v in (*padded,tail)) + f' {len(rows)}\n')
        for row in rows:
            f.write(' '.join(f'{float(x):.17e}' for x in row)+'\n')
print('Wrote',len(cases),'models,',sum(len(rows) for _,_,_,rows in cases),'points to',path)

fit_cases=[]
for k,pars,seed in [
    (2,(.42,),111), (2,(.8,),222), (2,(1.35,),333),
    (1,(.7,.9,.53),444), (1,(.9,.68,.62),555), (1,(.76,.86,.36),666)]:
    data = data_from_conditional(k,pars,110,seed)
    llhat,phat = optimize_reference(k,data,pars)
    fit_cases.append((k,pars,llhat,phat,data))
    print('Fit case',k,pars,'reference',phat,'LL',llhat,flush=True)
pathfit=output/'extreme_value_copula_fit_reference.dat'
with pathfit.open('w') as f:
    f.write(f'{len(fit_cases)}\n')
    for k,pars,ll,phat,data in fit_cases:
        padded=(*pars,*(0. for _ in range(3-len(pars))))
        f.write(f'{k} {len(data)} '+' '.join(f'{v:.17e}' for v in (*padded,ll))+'\n')
        for u,v in data:
            f.write(f'{u:.17e} {v:.17e}\n')
print('Wrote',len(fit_cases),'fit cases to',pathfit)
