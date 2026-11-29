#!/usr/bin/env python3
"""Reference MPS fits, independent SciPy optimization and derivative calculations."""
from pathlib import Path
import numpy as np
from scipy import stats, optimize, special
from statsmodels.sandbox.distributions.estimators import logmps

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(281)

def distribution(family, b):
    if family == 1:
        return stats.norm(loc=b[0], scale=np.exp(b[1]))
    if family == 2:
        return stats.logistic(loc=b[0], scale=np.exp(b[1]))
    if family == 3:
        return stats.expon(scale=np.exp(b[0]))
    if family == 4:
        return stats.weibull_min(c=np.exp(b[0]), scale=np.exp(b[1]))
    raise ValueError(family)

def objective(b, family, x, counts):
    dist = distribution(family, b)
    lc, ls = dist.logcdf(x), dist.logsf(x)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        lower = lc[1:] <= ls[:-1]
        a = np.where(lower, lc[1:], ls[:-1])
        z = np.where(lower, lc[:-1], ls[1:]) - a
        ld = np.r_[lc[0], a + np.log(-np.expm1(z)), ls[-1]]
        return -np.dot(counts, ld - np.log(counts)) / counts.sum()

def reference_gradient(b, family, x, counts):
    # Fourth-order numerical derivative, independent of the Fortran callback derivatives.
    h = 2e-4 * np.maximum(1, np.abs(b))
    ret = []
    for i, hi in enumerate(h):
        d = np.zeros_like(b); d[i] = hi
        f = lambda z: objective(z, family, x, counts)
        ret.append((f(b-2*d)-8*f(b-d)+8*f(b+d)-f(b+2*d))/(12*hi))
    return np.array(ret)

def reference_hessian(b, family, x, counts):
    h = 5e-4 * np.maximum(1, np.abs(b))
    ret = []
    for i, hi in enumerate(h):
        d = np.zeros_like(b); d[i] = hi
        ret.append((reference_gradient(b+d,family,x,counts)-reference_gradient(b-d,family,x,counts))/(2*hi))
    hess = np.array(ret).T * counts.sum()
    return (hess+hess.T)/2

def line(f, a):
    f.write(' '.join(f'{v:.17e}' for v in np.ravel(a))+'\n')

cases = []
for family in range(1,5):
    for rep in range(18):
        n = [24,61,137][rep%3]
        true = np.array([0.7+0.2*(rep%4), -0.2+0.15*(rep%3)]) if family in (1,2) else (
            np.array([0.6]) if family==3 else np.array([0.35,0.5]))
        sample = distribution(family,true).rvs(size=n,random_state=rng)
        tied = rep%3==1
        if tied:
            sample = np.round(sample,1) if family in (1,2) else np.maximum(0.05,np.round(sample,1))
        x, counts = np.unique(sample,return_counts=True); counts = np.r_[counts,1]
        assert (len(x)<n)==tied
        start = true + rng.uniform(-0.45,0.45,len(true))
        f = lambda b: objective(b,family,x,counts)
        g = lambda b: reference_gradient(b,family,x,counts)
        opt = optimize.minimize(f,start,jac=g,method='BFGS',options={'gtol':1e-10})
        root = optimize.root(g,opt.x,tol=1e-10)
        b = root.x
        assert np.max(np.abs(g(b)))<1e-8
        hess = reference_hessian(b,family,x,counts)
        assert np.linalg.eigvalsh(hess).min()>0
        cov = np.linalg.inv(hess)
        m = n+1; moran = m*f(b)
        mu = m*(special.digamma(m)+np.euler_gamma)
        var = m*np.pi**2/6-m*m*special.polygamma(1,m)
        gof = n+(moran+len(b)/2-mu)/np.sqrt(var/(2*n))
        p = stats.chi2.sf(gof,n)
        if not tied:
            # The statsmodels function takes shape, loc and scale directly.
            pars = [b[0],np.exp(b[1])] if family in (1,2) else ([0,np.exp(b[0])] if family==3 else [np.exp(b[0]),0,np.exp(b[1])])
            dist = [stats.norm,stats.logistic,stats.expon,stats.weibull_min][family-1]
            np.testing.assert_allclose(logmps(pars,x,dist),f(b),rtol=2e-11,atol=2e-11)
        cases.append((family,n,len(b),int(tied),sample,start,b,f(start),g(start),f(b),cov,gof,p))
# Extreme-tail objective references (log CDF / survival must not lose spacings).
with (ROOT/'test/fixtures/mps_reference.dat').open('w') as f:
    f.write(str(len(cases))+'\n')
    for family,n,k,tied,x,start,b,f0,g0,fun,cov,gof,p in cases:
        f.write(f'{family} {n} {k} {tied}\n')
        for item in (x,start,b,[f0],g0,[fun],cov,[gof,p]): line(f,item)
    tail_cases = [(1,np.array([-12.,-11.,-9.,0.,9.,11.,12.])),(2,np.array([-1000.,-999.,-60.,0.,60.,999.,1000.])),(3,np.array([1e-12,2e-12,0.3,100.,900.,901.]))]
    f.write(str(len(tail_cases))+'\n')
    for family,x in tail_cases:
        b = np.zeros(1 if family==3 else 2); w=np.ones(len(x)+1)
        f.write(f'{family} {len(x)} {len(b)}\n')
        for item in (x,b,[objective(b,family,x,w)],reference_gradient(b,family,x,w)): line(f,item)
print(f'{len(cases)} reference optima, {sum(not c[3] for c in cases)} direct statsmodels objective comparisons, {len(tail_cases)} extreme-tail cases')
