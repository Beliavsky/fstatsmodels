#!/usr/bin/env python3
"""Reproducible clustered IV/GMM fixtures, independent full-matrix derivatives."""
from pathlib import Path
import numpy as np
from scipy.optimize import root, minimize
from scipy.stats import chi2
from statsmodels.stats.sandwich_covariance import S_crosssection, cov_cluster
from statsmodels.sandbox.regression.gmm import IV2SLS
from statsmodels.regression.linear_model import OLS

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(27400)


def fmt(f, a):
    a = np.asarray(a)
    if a.ndim <= 1:
        f.write(' '.join(format(float(v), '.17g') for v in np.atleast_1d(a))+'\n')
    else:
        for row in a:
            fmt(f, row)


def evaluate(b, y, x, z, group, model, centered, corrected):
    n, l = z.shape
    k = len(b)
    ng = group.max()+1
    fitted = x@b if model == 1 else np.exp(x@b)
    jac = x if model == 1 else x*fitted[:, None]
    m = z*(y-fitted)[:, None]
    g = m.mean(0)
    d = z.T@jac/n
    fac = ng/(ng-1)*(n-1)/(n-k) if corrected else 1.
    def aggregate(v):
        if centered:
            v = v-v.mean(0)
        sums = np.zeros((ng, l), dtype=v.dtype)
        np.add.at(sums, group, v)
        return sums
    a = aggregate(m)
    s = fac*a.T@a/n
    ds = []
    for j in range(k):
        dm = aggregate(-z*jac[:, j, None])
        ds.append(fac*(dm.T@a+a.T@dm)/n)
    return g, d, s, ds, fitted


def cue(b, *args):
    g, d, s, ds, _ = evaluate(b, *args)
    v = np.linalg.solve(s, g)
    return g@v, -2*d.T@v-np.array([v@a@v for a in ds])


def fixed_fit(start, w, args):
    y, x, z, group, model, centered, corrected = args
    if model == 1:
        d = z.T@x/len(y)
        return np.linalg.solve(d.T@w@d, d.T@w@(z.T@y/len(y)))
    def fun(b):
        g, d, _, _, _ = evaluate(b, *args)
        return g@w@g, -2*d.T@w@g
    opt = minimize(fun, start, jac=True, method='BFGS', options={'gtol': 1e-11})
    sol = root(lambda b: fun(b)[1], opt.x, tol=1e-11)
    assert np.max(abs(fun(sol.x)[1])) < 1e-9
    return sol.x


def result(f, b, w, args, valid):
    y, x, z, group, model, centered, corrected = args
    g, d, s, _, fitted = evaluate(b, *args)
    m = z*(y-fitted)[:, None]
    if centered:
        m -= m.mean(0)
    ng = group.max()+1
    fac = ng/(ng-1)*(len(y)-1)/(len(y)-len(b)) if corrected else 1.
    np.testing.assert_allclose(s, fac*S_crosssection(m, group)/len(y), atol=2e-13, rtol=1e-12)
    bread = np.linalg.inv(d.T@w@d)
    cov = bread@d.T@w@s@w@d@bread/len(y)
    j = len(y)*g@w@g
    p = chi2.sf(j, z.shape[1]-len(b)) if valid else 1.
    for a in (b, cov, g, w, s, [j, p], fitted):
        fmt(f, a)
    if model == 1 and x.shape[1] == z.shape[1] and not centered:
        if np.allclose(x, z):
            ref = cov_cluster(OLS(y,x).fit(), group, use_correction=corrected)
            np.testing.assert_allclose(cov, ref, rtol=1e-10, atol=1e-12)


cases = [(model, centered, corrected, rep) for model in (1, 2)
         for centered in (False, True) for corrected in (False, True) for rep in range(3)]
path = ROOT/'test/fixtures/ivgmm_cluster_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)}\n')
    for model, centered, corrected, rep in cases:
        ng = 30+rep*9
        group = np.repeat(np.arange(ng), rng.integers(2, 8, ng))
        rng.shuffle(group)
        n = len(group)
        k = 2+(rep==1)
        l = k+2 if rep!=2 else k
        z = np.column_stack((np.ones(n), rng.normal(size=(n,l-1))))
        e = rng.normal(size=n)+0.65*rng.normal(size=ng)[group]
        x = np.column_stack((np.ones(n), 0.9*z[:,1]+0.28*e))
        if k==3:
            x = np.column_stack((x, 0.8*z[:,2]+0.2*rng.normal(size=n)))
        if model==1 and rep==2:
            # Just-identified OLS is a special case of IV; compare upstream CR covariance.
            x=z.copy()
        true = np.array([0.3,0.45,-0.2][:k])
        mean=x@true if model==1 else np.exp(x@true)
        y=mean+0.25*e*(1+0.15*abs(z[:,1]))
        start = IV2SLS(y,x,z).fit().params if model==1 else true+np.array([0.07,-0.05,0.04][:k])
        trial = start+np.array([0.12,-0.09,0.07][:k])
        labels = rng.permutation(np.arange(ng))*317-5001
        f.write(f'{model} {n} {k} {l} {ng} {int(centered)} {int(corrected)}\n')
        for i in range(n):
            f.write(f'{labels[group[i]]} ')
            fmt(f, np.r_[y[i],x[i],z[i]])
        fmt(f,start); fmt(f,trial)
        args = (y,x,z,group,model,centered,corrected)
        obj, grad = cue(trial,*args)
        cs = np.array([cue(trial+1e-25j*ei,*args)[0].imag/1e-25 for ei in np.eye(k)])
        np.testing.assert_allclose(grad,cs,rtol=1e-10,atol=1e-11)
        fmt(f,obj); fmt(f,grad)
        w = np.linalg.inv(z.T@z/n)
        b = start.copy()
        for stage in range(1,5):
            b = fixed_fit(b,w,args)
            if stage in (1,2,4):
                result(f,b,w,args,stage>1 and l>k)
            w = np.linalg.inv(evaluate(b,*args)[2])
        opt = minimize(lambda b:cue(b,*args),start,jac=True,method='BFGS',options={'gtol':1e-11})
        sol = root(lambda b:cue(b,*args)[1],opt.x,tol=1e-11)
        b = sol.x
        assert np.max(abs(cue(b,*args)[1]))<1e-9
        scalar = minimize(lambda b:cue(b,*args)[0],start,method='Nelder-Mead',
                          options={'xatol':1e-10,'fatol':1e-13,'maxiter':2000})
        np.testing.assert_allclose(b,scalar.x,atol=2e-7,rtol=2e-7)
        w = np.linalg.inv(evaluate(b,*args)[2])
        result(f,b,w,args,l>k)
        if model==1:
            args2 = (y,x,z,group,model,False,corrected)
            w = np.linalg.inv(z.T@z/n)
            result(f,start,w,args2,False)
print(f'Generated {len(cases)} data sets, {len(cases)*4+12} fits; cluster cross-products, OLS CR covariance, complex-step and scalar CUE checked.')
