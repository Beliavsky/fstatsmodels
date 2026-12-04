#!/usr/bin/env python3
"""Weighted GLM elastic net: split-variable optimization and upstream scores.

Refits use fixed dispersion, as in the existing Fortran API; multiplying
normalized_cov_params by the requested scale gives the reference covariance.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/glm_power_weighted_regularized_reference.dat'
rng = np.random.default_rng(3732026)
cases = []
direct = attempts = refits = 0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for fam, power in [(1, 0), (1, 1), (1, -1), (2, 0), (2, 1), (2, -1), (2, -2), (3, 0)]:
        for j in range(12):
            n, k = 64 + 2*j, 5
            ins = j % 2 == 0
            refit = j % 4 != 3
            mode = j % 3
            p = {1: 2., 2: 3., 3: [1.2, 1.5, 1.8][j % 3]}[fam]
            phi = [1., .7, 1.4, 1.][j % 4]
            l1 = [1., .55, 0., .3][j % 4]
            x = np.c_[np.ones(n), rng.uniform(-.65, .65, (n, k-1))]
            off = rng.uniform(-.06, .06, n)
            expo = rng.uniform(.85, 1.15, n) if power == 0 else np.ones(n)
            base = off + np.log(expo)
            beta = np.array([.2 if power == 0 else 1.15, .35, -.24, .0, .0])
            start = np.array([0. if power == 0 else 1., 0., 0., 0., 0.])
            mu = np.exp(x @ beta + base) if power == 0 else (x @ beta + base)**(1/power)
            if fam == 1:
                y = rng.gamma(8., mu/8.)
            elif fam == 2:
                y = rng.wald(mu, np.full(n, 9.))
            else:
                count = rng.poisson(mu**(2-p)/(.6*(2-p)))
                y = rng.gamma(count*(2-p)/(p-1), .6*(p-1)*mu**(p-1))
            fw = rng.integers(1, 4, n).astype(float) if mode != 1 else rng.uniform(.25, 2.5, n)
            if mode == 2:
                fw[::7] = 0.
            vw = rng.uniform(.35, 2., n)
            if j in (0, 6):
                vw[:] = 1.
            if j in (1, 7):
                fw[:] = 1.
            iw = fw*vw
            family = {1: sm.families.Gamma, 2: sm.families.InverseGaussian, 3: sm.families.Tweedie}[fam]
            link = {0: sm.families.links.Log, 1: sm.families.links.Identity,
                    -1: sm.families.links.InversePower, -2: sm.families.links.InverseSquared}[power]()
            family = family(link=link, **({'var_power': p, 'eql': True} if fam == 3 else {}))
            # statsmodels 0.14.6 has a 0/0 in Hessian factors for zero frequencies;
            # remove zero rows in the reference model, but retain physical n in the penalty.
            active = fw > 0
            model = sm.GLM(y[active], x[active], family=family, offset=base[active],
                           freq_weights=fw[active], var_weights=vw[active])
            a = np.full(k, .05 + .02*(j % 3))
            a[0] = 0. if j % 2 == 0 else .015
            if j % 3 == 1:
                a[1:] *= np.linspace(.6, 1.4, k-1)
            l, ridge = a*l1, a*(1-l1)
            def means(b):
                eta = x @ b + base
                return np.exp(eta) if power == 0 else eta**(1/power)
            def smooth(b, r=ridge):
                eta = x @ b + base
                if (power != 0 and np.min(eta) <= 1e-10) or (power == 0 and np.max(abs(eta)) > 40):
                    return 1e30, np.zeros(k)
                m = means(b)
                dev = family.deviance(y, m, var_weights=vw, freq_weights=fw)
                return dev/(2*n*phi) + .5*(r @ (b*b)), -model.score(b, scale=phi)/n + r*b
            def split(z):
                b = z[:k]-z[k:]
                f, g = smooth(b)
                return f+l@(z[:k]+z[k:]), np.r_[g+l, -g+l]
            cons = [] if power == 0 else [LinearConstraint(np.c_[x, -x], 1e-8-base, np.inf)]
            opt = minimize(split, np.r_[np.maximum(start,0),np.maximum(-start,0)], jac=True,
                           method='SLSQP', bounds=[(0,None)]*(2*k), constraints=cons,
                           options={'ftol':1e-13, 'maxiter':1000})
            b = opt.x[:k]-opt.x[k:]
            b[abs(b)<1e-7] = 0.
            selected = np.flatnonzero((b != 0) | (l == 0))
            def polish(b, r, pen):
                def eq(v):
                    c = np.zeros(k); c[selected] = v
                    return smooth(c,r)[1][selected]+pen
                c = np.zeros(k)
                if len(selected):
                    rr = root(eq,b[selected],tol=1e-11)
                    assert np.max(abs(eq(rr.x))) < 2e-8
                    c[selected] = rr.x
                if power != 0:
                    assert min(x@c+base)>0
                return c
            b = polish(b,ridge,l[selected]*np.sign(b[selected]))
            obj,g = smooth(b)
            penalty = a@(l1*abs(b)+.5*(1-l1)*b*b)
            obj += l@abs(b)
            assert np.max(np.where(b != 0, abs(g+l*np.sign(b)),np.maximum(abs(g)-l,0))) < 2e-8
            if phi == 1. and l1 > 0. and fam != 3 and np.all(active):
                attempts += 1
                try:
                    sr = model.fit_regularized(alpha=a, L1_wt=l1, start_params=start.copy(),
                                               maxiter=500, cnvrg_tol=1e-11)
                    if np.max(abs(sr.params-b)) < 4e-6:
                        direct += 1
                except (ValueError, ArithmeticError):
                    pass
            bf = b.copy(); cov = np.zeros((k,k))
            if refit:
                bf = polish(b,np.zeros(k),np.zeros(len(selected)))
                if len(selected):
                    m = means(bf)
                    der = m if power == 0 else m/(power*(x@bf+base))
                    xx = x[:,selected]
                    cov[np.ix_(selected,selected)] = np.linalg.inv(xx.T@((iw*der**2/m**p/phi)[:,None]*xx))
                    reduced = sm.GLM(y[active],xx[active],family=family,offset=base[active],
                                     freq_weights=fw[active],var_weights=vw[active])
                    rs = reduced.fit(start_params=bf[selected],scale=phi,maxiter=300,tol=1e-11)
                    np.testing.assert_allclose(rs.params,bf[selected],atol=3e-7,rtol=3e-7)
                    np.testing.assert_allclose(rs.cov_params(),cov[np.ix_(selected,selected)],atol=3e-7,rtol=3e-7)
                    refits += 1
            fm = means(bf)
            dev = family.deviance(y,fm,var_weights=vw,freq_weights=fw)
            pear = np.sum(iw*(y-fm)**2/fm**p)
            ll = model.loglike(bf,scale=phi) if fam != 3 else 0.
            cases.append((fam,power,n,k,ins,phi,l1,refit,p,mode,y,x[:,1:] if ins else x,off,expo,fw,vw,
                          a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected))

def fmt(a):
    return ' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel())+'\n'

with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for fam,power,n,k,ins,phi,l1,refit,p,mode,y,x,off,expo,fw,vw,a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected in cases:
        f.write(f'{fam} {power} {n} {k} {int(ins)} {phi:.17g} {l1:.17g} {int(refit)} {p:.17g} {mode} {len(selected)}\n')
        for row in (y,off,expo,fw,vw,a,start,*x,b,bf,fm,[dev,pear,ll,obj,penalty],*cov):
            f.write(fmt(row))
        if len(selected):
            f.write(' '.join(str(v+1) for v in selected)+'\n')
print(f'{len(cases)} references, {refits} upstream selected-model refits, {direct}/{attempts} direct regularized agreements')
