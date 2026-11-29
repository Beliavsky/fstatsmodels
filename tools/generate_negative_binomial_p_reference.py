#!/usr/bin/env python3
"""NB1/NB2 references from statsmodels 0.14.6, SciPy and high-precision mpmath."""
from pathlib import Path
import warnings
import numpy as np
import scipy.stats as st
from scipy.optimize import minimize, root
from statsmodels.discrete.discrete_model import NegativeBinomialP
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'negative_binomial_p_reference.dat'
rng = np.random.default_rng(20261125246)
mp.mp.dps = 70

def line(f, a):
    f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel()) + '\n')

def fit_reference(y, x, off, expo, p, initial):
    mod = NegativeBinomialP(y, x, p=p, offset=off, exposure=expo)
    def objective(t):
        if abs(t[-1]) > 20 or np.max(abs(x @ t[:-1] + off + np.log(expo))) > 80:
            return 1.e100, np.zeros_like(t)
        raw = np.r_[t[:-1], np.exp(t[-1])]
        g = mod.score(raw)
        g[-1] *= raw[-1]
        return -mod.loglike(raw)/len(y), -g/len(y)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        opt = minimize(objective, np.r_[initial[:-1], np.log(initial[-1])], jac=True,
                       method='BFGS', options={'gtol': 1e-10, 'maxiter': 350})
        sol = root(lambda t: objective(t)[1], opt.x, tol=1.e-10)
        t = sol.x if np.max(abs(objective(sol.x)[1])) < np.max(abs(objective(opt.x)[1])) else opt.x
        raw = np.r_[t[:-1], np.exp(t[-1])]
        if np.max(abs(objective(t)[1])) > 5.e-8 or raw[-1] < 0.002:
            return None
        info = -mod.hessian(raw)
        if np.min(np.linalg.eigvalsh(info)) <= 0 or not np.all(np.isfinite(info)):
            return None
        direct = mod.fit(start_params=initial, method='bfgs', maxiter=400, gtol=1.e-9, disp=False)
        match = np.max(abs(direct.params-raw)/(1+abs(raw))) < 2.e-6
    return mod, raw, np.linalg.inv(info), match

cases = []
direct_count = 0
for p in (1, 2):
    for j in range(24):
        n = 75+5*(j%13); k = 1+j%4
        # Larger means on the last four fits, including the asymptotic PMF branch.
        large = j >= 20
        for attempt in range(60):
            x = np.column_stack([np.ones(n), rng.normal(size=(n,k-1))])
            beta = np.r_[6.7 if large else (-0.15+0.24*(j%7)), rng.uniform(-.45,.45,k-1)]
            # NB1 needs dispersion proportional to mean for large-count cases.
            alpha = (80.+30*(j%4) if p==1 else 0.15+0.10*(j%4)) if large else (0.7+0.35*(j%6) if p==1 else 0.30+0.16*(j%6))
            off = rng.uniform(-.35,.35,n) if j%3 else np.zeros(n)
            expo = np.exp(rng.uniform(-.6,.6,n)) if j%4 else np.ones(n)
            mu = np.exp(x@beta+off)*expo
            r = mu**(2-p)/alpha
            y = rng.negative_binomial(r,r/(r+mu))
            res = fit_reference(y,x,off,expo,p,np.r_[beta,alpha])
            if res is not None:
                break
        else:
            raise RuntimeError((p,j,'no positive interior solution'))
        mod, pars, cov, match = res
        direct_count += int(match)
        mu = np.exp(x@pars[:-1]+off)*expo
        var = mu+pars[-1]*mu**p
        trial = pars.copy(); trial[:-1] += rng.uniform(-.15,.15,k); trial[-1] *= 1.25
        llobs = mod.loglikeobs(trial)
        sobs = mod.score_obs(trial)
        info = -mod.hessian(trial)
        mu_t = np.exp(x@trial[:-1]+off)*expo
        r_t = mu_t**(2-p)/trial[-1]
        counts = np.array([0,1,2,4,7,512,513,1200] if large else [0,1,2,3,4,8,16])
        prob = st.nbinom.pmf(counts[None,:],r_t[:,None],(r_t/(r_t+mu_t))[:,None])
        np.testing.assert_allclose(llobs, st.nbinom.logpmf(y,r_t,r_t/(r_t+mu_t)), atol=1.e-7, rtol=1.e-10)
        cases.append((p,n,k,y,x,off,expo,pars,cov,mod.loglike(pars),mu,var,trial,llobs,sobs,info,counts,prob))

# Independent high-precision likelihood/gradient/Hessian references at single observations,
# including the switch from direct summation to asymptotic harmonic sums.
stress = []
for p in (1,2):
    for y, mu, alpha in [(0,.2,.8),(1,2.,1.e-8),(512,500.,.02),(513,500.,.02),
                         (1500,1000.,.001),(2000000,2.e6,.01),(1000000,1.e6,1.e-8),
                         (200000000,2.e8,.6),(2000000,1.e5,100.),(1000,.001,10.)]:
        beta=mp.mpf(float(mp.log(mp.mpf(str(mu))))); a=mp.mpf(float(alpha))
        def ll(b,aa):
            m=mp.exp(b); r=m**(2-p)/aa
            return mp.loggamma(y+r)-mp.loggamma(r)-mp.loggamma(y+1)+y*mp.log(m)-(y+r)*mp.log(m+r)+r*mp.log(r)
        l=ll(beta,a);g=[mp.diff(ll,(beta,a),(1,0)),mp.diff(ll,(beta,a),(0,1))]
        h=[-mp.diff(ll,(beta,a),(2,0)),-mp.diff(ll,(beta,a),(1,1)),-mp.diff(ll,(beta,a),(1,1)),-mp.diff(ll,(beta,a),(0,2))]
        stress.append((p,y,float(beta),alpha,float(l),[float(v) for v in g],[float(v) for v in h]))
with OUT.open('w') as f:
    f.write(f'{len(cases)} {len(stress)}\n')
    for p,n,k,y,x,off,expo,pars,cov,ll,mu,var,trial,llobs,sobs,info,counts,prob in cases:
        f.write(f'{p} {n} {k} {len(counts)}\n')
        f.write(' '.join(map(str,y))+'\n')
        for arr in (x,off,expo,pars,cov,ll,mu,var,trial,llobs,sobs,info): line(f,arr)
        f.write(' '.join(map(str,counts))+'\n'); line(f,prob)
    for p,y,beta,alpha,ll,g,h in stress:
        f.write(f'{p} {y}\n'); line(f,[beta,alpha,ll]);line(f,g);line(f,h)
print(f'{len(cases)} fit/derivative references, {direct_count} direct statsmodels BFGS matches; {len(stress)} high-precision stress cases')
