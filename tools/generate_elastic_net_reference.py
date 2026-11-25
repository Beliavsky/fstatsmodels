#!/usr/bin/env python3
"""Generate deterministic OLS/GLM elastic-net comparisons against statsmodels 0.14.6.

The Fortran test reads the full results, not source-controlled precomputed claims.
Gaussian uses OLS.fit_regularized(profile_scale=False), rather than the
profile-scale GLM Gaussian likelihood. The latter has a different penalty target.
"""
from pathlib import Path
import argparse
import numpy as np
import statsmodels.api as sm
from scipy.special import expit, gammaln
from scipy.optimize import minimize

root = Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--output',type=Path,default=root/'test'/'fixtures'/'elastic_net_reference.dat')
args=parser.parse_args()
cases=[]
for family in ('gaussian','binomial','poisson'):
    for seed in (12, 31, 76):
        rng=np.random.default_rng(seed + 100*('gaussian','binomial','poisson').index(family))
        n=64+seed%13
        t=np.linspace(-1.0,1.0,n)
        x=np.column_stack((np.ones(n),t, np.sin(2.1*t)+0.2*t,
                           np.cos(3.3*t)+0.1*rng.normal(size=n)))
        beta=np.array([0.15,0.95,-0.62,0.27]) if family=='gaussian' else (
            np.array([-0.1,0.75,-0.35,0.44]) if family=='binomial'
            else np.array([0.3,0.47,-0.25,0.38]))
        offset=0.18*np.sin(1.9*t+0.1*seed) if seed != 12 else np.zeros(n)
        exposure=np.exp(0.2*np.cos(4*t-0.2)) if family=='poisson' and seed!=12 else np.ones(n)
        eta=x@beta+offset+(np.log(exposure) if family=='poisson' else 0)
        if family=='gaussian': y=eta+0.12*rng.normal(size=n)
        if family=='binomial': y=rng.binomial(1,expit(eta)).astype(float)
        if family=='poisson': y=rng.poisson(np.exp(eta)).astype(float)
        for k,l1 in enumerate((0.0,0.30,0.75,1.0)):
            avec=np.full(x.shape[1],(0.017,0.040,0.080,0.125)[k])
            if seed!=12:
                avec[0]=0.0 # unpenalized intercept, common practical use case
            if seed==76: avec[-1]*=1.7
            if family=='gaussian':
                model=sm.OLS(y-offset,x)
            elif family=='binomial':
                model=sm.GLM(y,x,offset=offset,family=sm.families.Binomial())
            else:
                # statsmodels 0.14.6 mishandles simultaneous exposure and offset in fit_regularized.
                # Their exact equivalent is a single combined offset.
                model=sm.GLM(y,x,offset=offset+np.log(exposure),family=sm.families.Poisson())
            fit=model.fit_regularized(alpha=avec,L1_wt=l1,maxiter=3000,cnvrg_tol=1e-11,zero_tol=1e-12)
            fitted_beta=np.asarray(fit.params)
            assert np.all(np.isfinite(fitted_beta)),(family,seed,l1)
            if l1==0.0:
                # Older statsmodels uses finite stopping tolerances for ridge fits.
                # Refine the same smooth objective to its numerical stationary point.
                additive=offset+(np.log(exposure) if family=='poisson' else 0)
                def fun(b):
                    et0=x@b+additive
                    if family=='gaussian':
                        f0=0.5*np.mean((y-et0)**2); mu0=et0
                    elif family=='binomial':
                        f0=np.mean(np.logaddexp(0,et0)-y*et0); mu0=expit(et0)
                    else:
                        mu0=np.exp(et0); f0=np.mean(mu0-y*et0)
                    return f0+0.5*np.sum(avec*b*b), x.T@(mu0-y)/n+avec*b
                sol=minimize(fun,fitted_beta,jac=True,method='BFGS',options={'gtol':1e-12, 'maxiter':1000})
                if np.max(np.abs(sol.jac))>2e-8:
                    raise RuntimeError(f'Ridge reference did not reach stationarity: {family}, {seed}, {sol.jac}')
                fitted_beta=sol.x
            et=x@fitted_beta+offset+(np.log(exposure) if family=='poisson' else 0)
            if family=='gaussian':
                pred=et
                obj=np.mean((y-pred)**2)/2
                ll=-0.5*np.sum((y-pred)**2)-0.5*n*np.log(2*np.pi)
            elif family=='binomial':
                pred=expit(et)
                obj=np.mean(np.logaddexp(0,et)-y*et)
                ll=np.sum(y*et-np.logaddexp(0,et))
            else:
                pred=np.exp(et)
                obj=np.mean(pred-y*et)
                ll=np.sum(y*et-pred-gammaln(y+1))
            obj+=np.sum(avec*(l1*np.abs(fitted_beta)+(1-l1)/2*fitted_beta**2))
            cases.append((family,seed,l1,avec,y,offset,exposure,x,fitted_beta,pred,obj,ll))
            print(f'{family:8s} seed={seed} l1={l1:.2f}: beta={np.round(fitted_beta,6)} obj={obj:.9f}',flush=True)

args.output.parent.mkdir(parents=True,exist_ok=True)
with args.output.open('w') as f:
    f.write(f'{len(cases)}\n')
    def floats(vals):f.write(' '.join(f'{float(v):.17e}' for v in np.ravel(vals))+'\n')
    for family,seed,l1,avec,y,offset,exposure,x,beta,pred,obj,ll in cases:
        n,p=x.shape
        f.write(f'{n} {p} {1+ ("gaussian","binomial","poisson").index(family)}\n')
        floats([l1]);floats(avec);floats(y);floats(offset);floats(exposure)
        for row in x:floats(row)
        floats(beta);floats(pred);floats([obj,ll])
print('Wrote',len(cases),'cases to',args.output)
