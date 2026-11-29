#!/usr/bin/env python3
"""Independent softmax contrasts and complex-step Jacobians; cross-check statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import softmax, logsumexp
from scipy.stats import norm
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
AT = ['overall', 'mean', 'median', 'zero', 'all']
METHOD = ['dydx', 'eydx', 'dyex', 'eyex']

def contrasts(theta, x, cols, kinds, method, k, j):
    b = np.column_stack([np.zeros(k), theta.reshape(k, j-1, order='F')])
    def pred(z):
        eta = z @ b
        lp = eta - logsumexp(eta, axis=1, keepdims=True)
        return np.exp(lp), lp
    p, _ = pred(x)
    c = b.T[None, :, :] - (p @ b.T)[:, None, :]
    e = c.transpose(0, 2, 1)[:, cols, :]
    if method[:2] == 'dy':
        e = e * p[:, None, :]
    if method[2:] == 'ex':
        e = e * x[:, cols, None]
    for v, (h, typ) in enumerate(zip(cols, kinds)):
        if typ == 0:
            continue
        x0 = x.copy(); x1 = x.copy()
        if typ == 1:
            x0[:, h] = 0; x1[:, h] = 1; scale = 1
        else:
            x0[:, h] -= 1; x1[:, h] += 1; scale = .5
        a, la = pred(x0); b1, lb = pred(x1)
        e[:, v, :] = scale * ((lb-la) if method[:2] == 'ey' else (b1-a))
    return e

def reference(fit, x, at, method, dummy, count, alpha, new):
    n, k = x.shape; j = fit.params.shape[1]+1
    cols = np.flatnonzero(np.ptp(x, axis=0) != 0)
    kinds = []
    for h in cols:
        z = x[:, h]
        binary = z.min() == 0 and z.max() == 1 and np.all(z == np.rint(z))
        integer = z.min() >= 0 and np.all(z == np.rint(z))
        kinds.append(1 if dummy and binary else 2 if count and integer and not binary else 0)
    design = x if new is None else new
    if at == 'mean': design = design.mean(axis=0, keepdims=True)
    elif at == 'median': design = np.median(design, axis=0, keepdims=True)
    elif at == 'zero':
        design = x[:1].copy(); design[:, cols] = 0
    theta = fit.params.ravel(order='F')
    def calc(t):
        e = contrasts(t, design, cols, kinds, method, k, j)
        return e if at == 'all' else e.mean(axis=0)
    eff = calc(theta)
    if at == 'all': return cols, kinds, design, [eff]
    # The analytic map is differentiated independently by complex perturbation.
    jac = np.column_stack([calc(theta.astype(complex) + 1e-25j * v).imag.ravel(order='F') / 1e-25
                           for v in np.eye(len(theta))])
    cv = jac @ fit.cov_params() @ jac.T
    se = np.sqrt(np.maximum(0, np.diag(cv))).reshape(eff.shape, order='F')
    z = np.divide(eff, se, out=np.full_like(eff, np.nan), where=se>0)
    pv = 2 * norm.sf(abs(z)); ci = norm.isf(alpha/2) * se
    return cols, kinds, design, [eff, jac, cv, se, z, pv, eff-ci, eff+ci]

def line(f, data):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(data).ravel(order='F'))+'\n')

def main():
    rng = np.random.default_rng(8252)
    direct = failures = disagree = total = 0
    with (ROOT/'test/fixtures/mnlogit_marginal_effects_reference.dat').open('w') as f:
        f.write('12\n')
        for ds in range(12):
            n=120+ds*13; j=2+ds%4; added=int(ds%3==0); intercept=ds%3!=2
            x = np.column_stack([rng.normal(size=n), rng.integers(0,2,size=n), rng.integers(0,5,size=n)])
            if ds%2: x = np.column_stack([x, rng.uniform(.2, 3, n)])
            if intercept: x = np.column_stack([np.ones(n),x])
            k=x.shape[1]
            beta=rng.normal(0,.24,(k,j-1))
            p=softmax(np.column_stack([np.zeros(n),x@beta]),axis=1)
            y=np.array([rng.choice(j,p=pi) for pi in p])
            fit=sm.MNLogit(y,x).fit(method='newton',disp=False,tol=1e-13,maxiter=100)
            assert fit.mle_retvals['converged']
            cases=[(a,m,False,False,.05,None) for a in AT for m in METHOD]
            cases += [(a,m,d,c,.1,None) for a in ['overall','mean','all'] for m in ['dydx','eydx']
                      for d,c in [(True,False),(False,True),(True,True)]]
            new=x[[0,n//2,-1]].copy(); new[:,int(intercept)]=[-.7,.4,1.2]
            cases += [('overall','dydx',True,True,.01,new),('all','eydx',True,True,.05,new)]
            f.write(f'{n} {k} {j} {added} {len(cases)}\n')
            for i in range(n): line(f,[y[i],*x[i]])
            line(f,fit.params);line(f,fit.cov_params())
            for at,method,dummy,count,alpha,new in cases:
                cols,kinds,design,refs=reference(fit,x,at,method,dummy,count,alpha,new)
                # The reference file has the evaluation design only for explicit atexog.
                f.write(f'{AT.index(at)+1} {METHOD.index(method)+1} {int(dummy)} {int(count)} '
                        f'{0 if new is None else len(new)} {len(cols)} {len(design)} {alpha:.17g}\n')
                line(f,cols+1);line(f,kinds)
                if new is not None: line(f,new)
                for val in refs: line(f,val)
                total+=1
                if new is not None: continue
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        r=fit.get_margeff(at=at,method=method,dummy=dummy,count=count)
                    same=np.allclose(r.margeff,refs[0],rtol=2e-8,atol=1e-10)
                    if at!='all': same=same and np.allclose(r.margeff_cov,refs[2],rtol=5e-6,atol=2e-9)
                    if same: direct+=1
                    else: disagree+=1
                except (ValueError, IndexError, TypeError, FloatingPointError):
                    failures+=1
            print(f'Dataset {ds+1}: n={n}, k={k}, J={j}',flush=True)
    print(f'{total} cases; {direct} full direct statsmodels matches; {disagree} differing; {failures} upstream errors; 24 explicit designs')

if __name__ == '__main__':
    main()
