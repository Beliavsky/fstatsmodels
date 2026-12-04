#!/usr/bin/env python3
"""Reference non-log Gamma and inverse-Gaussian GLMs (statsmodels 0.14.6).
The extreme-unit cases transform direct Python fits analytically. All margins
are computed independently using the inverse-link derivative and Jacobian.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/glm_links_reference.dat'
rng = np.random.default_rng(3692026)
link_specs = [(2, 1, -1, sm.families.links.InversePower),
              (2, 2, 1, sm.families.links.Identity),
              (3, 1, -1, sm.families.links.InversePower),
              (3, 2, 1, sm.families.links.Identity),
              (3, 3, -2, sm.families.links.InverseSquared)]
cases = []
for p, code, a, cls in link_specs:
    for j in range(24):
        n = 60 + 7*j
        k = 1 + j%3
        x0 = rng.uniform(-1, 1, size=(n,k))
        # Some designs have a binary predictor and a count predictor.
        if j%4 == 0:
            x0[:,0] = rng.integers(0,2,n)
            if k>1: x0[:,1] = rng.integers(0,4,n)
        mode = j%3
        if mode == 2:
            # Positive first column, no intercept, with a feasible model.
            x0[:,0] += 2
            x = x0.copy(); d = x.copy(); add = False
            beta = np.array([0.75, .04, -.03][:k])
            inds = np.arange(k)
        else:
            d = np.column_stack((np.ones(n),x0))
            add = mode == 0
            x = x0.copy() if add else d.copy()
            beta = np.array([1.4, .12, -.055, .035][:k+1])
            inds = np.arange(1,k+1)
        offset = rng.uniform(-.08,.08,n) if j%4 else np.zeros(n)
        eta = d@beta + offset
        mu = eta**(1/a)
        phi = .035 + .025*(j%6)
        y = rng.gamma(1/phi, mu*phi) if p == 2 else rng.wald(mu, 1/phi)
        family = (sm.families.Gamma if p==2 else sm.families.InverseGaussian)(link=cls())
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            r = sm.GLM(y,d,family=family,offset=offset).fit(start_params=beta,
                maxiter=2000, tol=1e-13, tol_criterion='params', atol=1e-13, rtol=1e-13)
        if not r.converged or np.min(d@r.params+offset)<=0:
            raise RuntimeError(f'Python fit failed {(p,code,j)}')
        if j%5 == 0:
            # Independent verification of the score equations.
            score = r.model.score(r.params, scale=1)
            assert np.max(abs(score))/n < 1e-10
        ys = [1., 1., 1., 1e-24, 1e24, 1.][j%6]
        dscale = np.ones(d.shape[1]); xscale = np.ones(x.shape[1])
        if j%6 in (3,4):
            dscale[inds] = 10.**np.linspace(-9,9,len(inds)) if len(inds)>1 else 1e-9
            xscale = dscale[1:] if add else dscale
        fac = ys**a/dscale
        cov = r.cov_params()*np.outer(fac,fac)
        ep = d@r.params+offset
        der = (1/a)*ep**(1/a-1)
        curv = (1/a)*(1/a-1)*ep**(1/a-2)
        margeff = r.params[inds]*np.mean(der)
        jac = r.params[inds,None]*np.mean(curv[:,None]*d,axis=0)
        jac[np.arange(len(inds)),inds] += np.mean(der)
        mcov = jac@r.cov_params()@jac.T
        # Direct Python get_margeff checks where offsets are absent.
        if np.all(offset==0):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                marg = sm.GLM(y,d,family=family).fit(start_params=r.params,tol=1e-12).get_margeff()
            np.testing.assert_allclose(marg.margeff,margeff,rtol=2e-7,atol=1e-10)
            np.testing.assert_allclose(marg.margeff_cov,mcov,rtol=2e-5,atol=1e-9)
        mfac = ys/dscale[inds]
        stats = np.array([r.scale*ys**(2-p),r.deviance*ys**(2-p),r.pearson_chi2*ys**(2-p),
                          r.llf-n*np.log(ys),r.aic+2*n*np.log(ys),r.bic_llf+2*n*np.log(ys)])
        cases.append((p,code,n,x.shape[1],len(beta),int(add),int(j%2==1),len(inds),
                      ys, y*ys, x*xscale, offset*ys**a, beta*fac, fac, r.params*fac, cov,
                      r.fittedvalues*ys,r.scale*r.fittedvalues**p*ys**2,stats,mfac,
                      margeff*mfac,mcov*np.outer(mfac,mfac)))

def line(a):
    return ' '.join(format(float(v), '.17g') for v in np.ravel(a))+'\n'
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for p,code,n,k,kp,add,start,nm,ys,y,x,off,beta,fac,params,cov,means,var,stats,mfac,me,mcov in cases:
        f.write(f'{p} {code} {n} {k} {kp} {add} {start} {nm} {ys:.17g}\n')
        for arr in (y,off): f.write(line(arr))
        for row in x: f.write(line(row))
        for arr in (beta,fac,params): f.write(line(arr))
        for row in cov: f.write(line(row))
        for arr in (means,var,stats,mfac,me): f.write(line(arr))
        for row in mcov: f.write(line(row))
print(f'Wrote {len(cases)} direct reference fits (including transformed-unit cases) to {OUT}')
