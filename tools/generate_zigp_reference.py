#!/usr/bin/env python3
"""Deterministic ZIGP-1/ZIGP-2 likelihood, inference and prediction reference data.

Uses Python statsmodels 0.14.6 likelihood/score with independently checked
finite-difference information and SciPy fitted optima. This is reference data,
not translated Python source.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from statsmodels.distributions.discrete import zigenpoisson, genpoisson_p
from statsmodels.discrete.count_model import ZeroInflatedGeneralizedPoisson

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT/'test'/'fixtures'/'zigp_reference.dat'

def write(fh, values):
    values=np.asarray(values).ravel()
    fh.write(' '.join(f'{v:.17e}' for v in values)+'\n')

def fit_reference(model, start):
    def objective(params):
        with np.errstate(all='ignore'):
            f=float(model.loglike(params))
        return -f if np.isfinite(f) else 1.0e90
    def jac(params):
        with np.errstate(all='ignore'):
            g=np.asarray(model.score(params),float)
        return -g if np.all(np.isfinite(g)) else np.zeros(len(params))
    for method in ['BFGS','L-BFGS-B']:
        options = {'maxiter':1500, 'gtol':1e-7} if method=='BFGS' else {'maxiter':1500,'ftol':1e-14,'gtol':1e-9}
        with np.errstate(all='ignore'):
            opt=minimize(objective,start,jac=jac,method=method,options=options)
        score_norm=np.max(np.abs(jac(opt.x)))/len(model.endog)
        if np.isfinite(opt.fun) and score_norm < 4e-7:
            return opt.x,score_norm
    raise RuntimeError(f'Failed to optimize case (grad/n={score_norm}): {opt.message}, {opt.x}')

def info_numeric(model,theta,h=3e-5):
    k=len(theta)
    hessian=np.zeros((k,k))
    for j in range(k):
        step=h*max(1.0,abs(theta[j]))
        plus=theta.copy();minus=theta.copy()
        plus[j]+=step;minus[j]-=step
        hessian[:,j]=-(model.score(plus)-model.score(minus))/(2.0*step)
    return (hessian+hessian.T)/2

def create():
    cases=[]
    for ci in range(18):
        p=1+ci%2
        withgate=(ci%3!=0)
        q=2 if withgate else 1
        k=3 if ci%4==0 else 2
        offset_flag=(ci%3==1 or ci%4==3)
        exposure_flag=(ci%4==2 or ci%4==3)
        add_intercept=(ci%3==0)
        use_start=(ci%2==1)
        # keep negative-alpha cases safely interior to the GP finite support
        true_alpha=(-0.055 if p==1 else -0.035) if ci in (5,9,12,16) else (0.10+0.02*(ci%3))
        n=240+20*(ci%3)
        rng=np.random.default_rng(31904+ci*29)
        tt=np.arange(n)
        xx=rng.uniform(-1.25,1.25,n)
        x=np.column_stack([np.ones(n),xx])
        if k==3:
            x=np.column_stack((x,np.cos(tt*.11)+rng.normal(0,.1,n)))
        z=np.column_stack((np.ones(n),np.sin(tt*.077))) if q==2 else np.ones((n,1))
        beta=np.array([.63,.31]+([-.23] if k==3 else []))
        gamma=np.array([-1.02, .68] if q==2 else [-1.02])
        offset=(0.10*np.sin(tt*.061)) if offset_flag else np.zeros(n)
        exposure=(0.82+0.36*(np.cos(tt*.073)**2)) if exposure_flag else np.ones(n)
        mu=np.exp(x@beta+offset+np.log(exposure))
        pi=expit(z@gamma)
        support=np.arange(0,90)
        pmf=zigenpoisson.pmf(support[None,:],mu[:,None],true_alpha,p,pi[:,None])
        if not np.all(np.isfinite(pmf)) or np.min(pmf)<-1e-12:
            raise RuntimeError(f'Bad PMFs case {ci}')
        sums=pmf.sum(axis=1)
        if np.max(abs(sums-1))>2e-8:
            raise RuntimeError(f'Non-normalized sample PMF case {ci}: {sums.min(),sums.max()}')
        y=(np.cumsum(pmf,axis=1)<rng.random((n,1))).sum(axis=1).astype(int)
        model=ZeroInflatedGeneralizedPoisson(y,x,exog_infl=z,offset=offset,exposure=exposure,p=p)
        trial=np.r_[gamma + .08, beta - .07, true_alpha + (.025 if true_alpha>0 else .008)]
        trial_ll=model.loglike(trial)
        trial_score=model.score(trial)
        trial_info=info_numeric(model,trial)
        if not np.isfinite(trial_ll) or not np.all(np.isfinite(trial_score)):
            raise RuntimeError(f'invalid trial {ci}')
        mle,score_norm=fit_reference(model,trial)
        info=info_numeric(model,mle,1e-5)
        cov=np.linalg.inv(info)
        if np.min(np.linalg.eigvalsh(info))<=0:
            raise RuntimeError(f'Nonpositive information {ci}')
        bse=np.sqrt(np.diag(cov))
        predicted_mu=np.asarray(model.predict(mle,which='mean'))
        predicted_var=np.asarray(model.predict(mle,which='var'))
        predicted_main=np.asarray(model.predict(mle,which='mean-main'))
        predicted_pi=1-np.asarray(model.predict(mle,which='prob-main'))
        predicted_p0=np.asarray(model.predict(mle,which='prob-zero'))
        counts=np.arange(7)
        # In statsmodels 0.14.6 predict(which='prob') mishandles array exposures.
        # The very same statsmodels ZIGP distribution gives the mass instead.
        predicted_prob=np.asarray(zigenpoisson.pmf(counts[None,:],predicted_main[:,None],
                                                   mle[-1],p,predicted_pi[:,None]))
        assert predicted_prob.shape==(n,len(counts))
        # independent mixture check
        expected_p0=predicted_pi+(1-predicted_pi)*genpoisson_p.pmf(0,predicted_main,mle[-1],p)
        np.testing.assert_allclose(predicted_p0,expected_p0,rtol=1e-10,atol=1e-10)
        assert np.max(abs(predicted_mu-(1-predicted_pi)*predicted_main))<1e-10
        stats=np.array([model.loglike(mle), -2*model.loglike(mle)+2*len(mle),
                        -2*model.loglike(mle)+np.log(n)*len(mle)])
        cases.append((ci,n,k,q,p,add_intercept,offset_flag,exposure_flag,use_start,y,x,z,
                      offset,exposure,trial,trial_ll,trial_score,trial_info,mle,cov,bse,
                      predicted_mu,predicted_var,predicted_main,predicted_pi,predicted_p0,
                      predicted_prob,stats))
        print(f'case {ci+1:02d}: n={n} k={k} q={q} GP-{p} alpha={mle[-1]:+.5f} max(score/n)={score_norm:.2e}',flush=True)
    with DEST.open('w') as fh:
        fh.write(f'{len(cases)}\n')
        for case in cases:
            (ci,n,k,q,p,add_intercept,offset_flag,exposure_flag,use_start,y,x,z,
             offset,exposure,trial,trial_ll,trial_score,trial_info,mle,cov,bse,
             predicted_mu,predicted_var,predicted_main,predicted_pi,predicted_p0,
             predicted_prob,stats)=case
            fh.write(f'{n} {k} {q} {p} {int(add_intercept)} {int(offset_flag)} {int(exposure_flag)} {int(use_start)}\n')
            for i in range(n):
                fh.write(str(y[i])+' ')
                write(fh,np.r_[x[i],z[i],offset[i],exposure[i]])
            write(fh,trial)
            write(fh,[trial_ll])
            write(fh,trial_score)
            for row in trial_info:write(fh,row)
            write(fh,mle)
            for row in cov:write(fh,row)
            write(fh,bse)
            for arr in (predicted_mu,predicted_var,predicted_main,predicted_pi,predicted_p0):write(fh,arr)
            for row in predicted_prob:write(fh,row)
            write(fh,stats)
    print('Wrote',DEST,DEST.stat().st_size,'bytes')
if __name__=='__main__':create()
