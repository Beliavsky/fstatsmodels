#!/usr/bin/env python3
"""Reproducible GP-1/GP-2 truncated count regression reference generator.

Uses statsmodels 0.14.6 *likelihood* plus independently differentiated
likelihood; the 0.14.6 truncated GP-2 score has a known bug fixed in 0.15.1.
"""
from __future__ import annotations
import warnings
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from statsmodels.discrete.truncated_model import TruncatedLFGeneralizedPoisson

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'test/fixtures/truncated_generalized_poisson_reference.dat'
RNG = np.random.default_rng(20261123211)
TARGET = 24

def logmass(k, mu, alpha, p):
    y = np.asarray(k, dtype=float)
    a = 1.0+alpha*mu**(p-1)
    b = mu+alpha*mu**(p-1)*y
    if np.any(a<=0): raise ValueError('invalid dispersion')
    from scipy.special import gammaln
    with np.errstate(divide='ignore', invalid='ignore'):
        ret = np.log(mu)+(y-1)*np.log(b)-y*np.log(a)-gammaln(y+1)-b/a
    return np.where(b>0,ret,-np.inf)

def cond_likelihood(y,x,theta,p,t,off):
    mu=np.exp(x@theta[:-1]+off)
    if np.any(mu>1.e8) or np.any(mu<1.e-7): return -np.inf
    alpha=theta[-1]
    base=logmass(y,mu,alpha,p)
    if np.any(~np.isfinite(base)):return -np.inf
    low=np.exp(np.stack([logmass(j,mu,alpha,p) for j in range(t+1)]))
    tail=1-low.sum(axis=0)
    if np.any(tail<=1.e-12):return -np.inf
    return float((base-np.log(tail)).sum())

def analytic_score(y,x,theta,p,t,off):
    """Independent vectorized closed-form GP score and truncation correction."""
    mu=np.exp(x@theta[:-1]+off)
    alpha=theta[-1]
    q=p-1; u=alpha*mu**q; a=1+u
    def obs_score(yy):
        b=mu+u*yy
        ue=q*u; be=mu+q*u*yy; ga=mu**q
        se=1+(yy-1)*be/b-yy*ue/a-be/a+b*ue/a**2
        sa=(yy-1)*ga*yy/b-yy*ga/a-ga*yy/a+b*ga/a**2
        return np.array([se,sa])
    s=obs_score(y)
    z=np.exp(np.stack([logmass(j,mu,alpha,p) for j in range(t+1)]))
    tail=1-z.sum(axis=0)
    correction=sum(z[j]*obs_score(j) for j in range(t+1))/tail
    s=s+correction
    return np.r_[x.T@s[0],s[1].sum()]

def info_num(y,x,theta,p,t,off):
    m=len(theta);info=np.empty((m,m))
    for j in range(m):
        h=1.5e-4*max(1.0,abs(theta[j]))
        step=np.eye(m)[j]*h
        a=analytic_score(y,x,theta-2*step,p,t,off)
        b=analytic_score(y,x,theta-step,p,t,off)
        c=analytic_score(y,x,theta+step,p,t,off)
        d=analytic_score(y,x,theta+2*step,p,t,off)
        info[:,j]=(d-8*c+8*b-a)/(12*h)
    return .5*(info+info.T)

def predict(mu,alpha,p,t):
    lower=np.exp(np.stack([logmass(j,mu,alpha,p) for j in range(t+1)]))
    tail=1-lower.sum(axis=0)
    low1=np.arange(t+1)@lower
    low2=(np.arange(t+1)**2)@lower
    vbase=mu*(1+alpha*mu**(p-1))**2
    mean=(mu-low1)/tail
    var=(mu**2+vbase-low2)/tail-mean**2
    counts=np.arange(t+7)
    probs=np.stack([np.zeros_like(mu) if j<=t else np.exp(logmass(j,mu,alpha,p))/tail for j in counts],axis=1)
    return mean,var,probs

def write(f,values):
    f.write(' '.join(f'{float(v):.17e}' for v in np.ravel(values))+'\n')

def generate_case(index):
    p=1+index%2;t=(index//2)%4;k=2+(index//8)%2
    n=115+11*(index%4)
    add=int(index%5==0)
    hasoff=int(index%3!=0);hasexp=int(index%4!=2)
    x=np.column_stack([np.ones(n),RNG.normal(size=(n,k-1))])
    beta=np.r_[np.log(3.4+0.65*t),RNG.normal(scale=.12,size=k-1)]
    offset=RNG.normal(scale=.08,size=n) if hasoff else np.zeros(n)
    expos=RNG.uniform(.82,1.23,size=n) if hasexp else np.ones(n)
    off=offset+np.log(expos)
    mu=np.exp(x@beta+off)
    alpha=(.15 if p==1 else .075)*(1+0.13*(index%3))
    if index%8 in (6,7):alpha=-.04 if p==1 else -.012
    vals=np.arange(t+1,120)
    yy=np.empty(n,dtype=int)
    for i,m in enumerate(mu):
        probs=np.exp(logmass(vals,m,alpha,p))
        if probs.sum()<.03:raise ValueError('insufficient sampling support')
        probs/=probs.sum()
        yy[i]=int(RNG.choice(vals,p=probs))
    model=TruncatedLFGeneralizedPoisson(yy,x,p=p,truncation=t,offset=off)
    def f(th):
        try:
            ll=cond_likelihood(yy,x,th,p,t,off)
            if not np.isfinite(ll):raise ValueError('inadmissible')
            return -ll/n,-analytic_score(yy,x,th,p,t,off)/n
        except (ValueError,FloatingPointError):return 1e6,np.zeros(k+1)
    start=np.r_[beta,alpha]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fitted=minimize(f,start,method='BFGS',jac=True,options={'maxiter':250,'gtol':3.e-9})
    theta=fitted.x
    ll=-f(theta)[0]*n;grad=analytic_score(yy,x,theta,p,t,off)
    inf=info_num(yy,x,theta,p,t,off)
    if (max(abs(grad))/n>3.e-7 or np.linalg.eigvalsh(inf).min()<1.e-5):
        raise ValueError(f'poor fit grad={max(abs(grad))/n:.3g}')
    assert np.allclose(model.loglike(theta),ll,rtol=2e-11,atol=2e-9)
    if p==1:
        assert np.allclose(model.score(theta),grad,rtol=1e-7,atol=2e-5)
    cov=np.linalg.inv(inf);se=np.sqrt(np.diag(cov))
    main=np.exp(x@theta[:-1]+off)
    mean,var,probs=predict(main,theta[-1],p,t)
    if np.any(var<0):raise ValueError('negative conditional variances')
    trial=theta+RNG.normal(scale=.015,size=k+1)
    for _ in range(10):
        if np.isfinite(cond_likelihood(yy,x,trial,p,t,off)):
            if np.isfinite(info_num(yy,x,trial,p,t,off)).all():break
        trial=.5*(trial+theta)
    tr_ll=cond_likelihood(yy,x,trial,p,t,off)
    assert np.allclose(model.loglike(trial),tr_ll,rtol=2e-11,atol=2e-9)
    tr_score=analytic_score(yy,x,trial,p,t,off)
    if index in (0,1,2,3,7,15):
        # Four-point finite differences of statsmodels' *likelihood* are
        # independent of both the Python and the Fortran closed-form scores.
        numerical=np.empty_like(trial)
        for j in range(len(trial)):
            h=2.e-4
            perturb=np.eye(len(trial))[j]*h
            numerical[j]=(model.loglike(trial-2*perturb) - 8*model.loglike(trial-perturb)
                          +8*model.loglike(trial+perturb) - model.loglike(trial+2*perturb))/(12*h)
        assert np.allclose(tr_score,numerical,rtol=2.e-7,atol=3.e-7)
    tr_info=info_num(yy,x,trial,p,t,off)
    return dict(index=index,p=p,t=t,n=n,k=k,add=add,hasoff=hasoff,hasexp=hasexp,
                x=x,y=yy,offset=offset,expos=expos,trial=trial,trial_ll=tr_ll,
                trial_score=tr_score,trial_info=tr_info,fit=theta,bse=se,cov=cov,
                mean=mean,main=main,var=var,probs=probs,stats=[ll,-2*ll+2*(k+1),-2*ll+np.log(n)*(k+1)],
                dfm=k, dfr=n-(k+1))

def main():
    cases=[];tries=0
    while len(cases)<TARGET:
        idx=len(cases)
        try:
            case=generate_case(idx)
        except (ValueError,AssertionError) as e:
            tries+=1
            print('Retry',idx,repr(e),flush=True)
            if tries>30:raise RuntimeError('Too many failed attempts') from e
            continue
        print('Pass',idx+1,'p',case['p'],'t',case['t'],'alpha',case['fit'][-1],flush=True)
        cases.append(case)
    with OUT.open('w') as fp:
        fp.write(f'{len(cases)}\n')
        for c in cases:
            fp.write(f"{c['n']} {c['k']} {c['p']} {c['t']} {c['add']} {c['hasoff']} {c['hasexp']}\n")
            for i in range(c['n']):
                fp.write(str(int(c['y'][i]))+' ')
                write(fp,[*c['x'][i],c['offset'][i],c['expos'][i]])
            for key in ('trial','trial_ll','trial_score'):
                write(fp,c[key])
            for row in c['trial_info']:write(fp,row)
            for key in ('fit','bse'):
                write(fp,c[key])
            for row in c['cov']:write(fp,row)
            for key in ('mean','main','var'):
                write(fp,c[key])
            for row in c['probs']:write(fp,row)
            write(fp,c['stats'])
            fp.write(f"{c['dfm']} {c['dfr']}\n")
    print('Wrote',OUT,'bytes',OUT.stat().st_size)
if __name__=='__main__':main()
