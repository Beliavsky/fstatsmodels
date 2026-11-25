#!/usr/bin/env python3
"""Deterministic statsmodels 0.14.6 TruncatedLFNegativeBinomialP reference data.

For p=1, statsmodels 0.14.6's truncated score is incorrect (fixed in 0.15.1),
so maximize the *statsmodels log likelihood* with an independently derived
score and evaluate observed information by differentiating that score.
"""
from __future__ import annotations
import warnings
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import digamma
from scipy.stats import nbinom
from statsmodels.discrete.truncated_model import TruncatedLFNegativeBinomialP

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'truncated_negbin_reference.dat'
RNG=np.random.default_rng(20261123207)
TARGET=36


def write(fp,items):
    fp.write(' '.join(f'{float(v):.17e}' for v in np.asarray(items).ravel())+'\n')


def calculations(y,x,theta,p,t,off,need_score=True):
    """Use the statsmodels log likelihood, independent analytic score."""
    beta=theta[:-1];alpha=float(np.exp(theta[-1]))
    mu=np.exp(x@beta+off)
    r=mu**(2-p)/alpha
    z=mu/(mu+r)
    tail=nbinom.sf(t,r,1-z)
    if np.any(tail<1.e-210) or not np.all(np.isfinite(tail)):
        raise ValueError('tail probability too small')
    ll=np.sum(nbinom.logpmf(y,r,1-z)-np.log(tail))
    if not need_score:return ll

    def base_scores(yy):
        dldr=(digamma(yy+r)-digamma(r)+np.log(r/(r+mu))
               +1-(yy+r)/(r+mu))
        se=yy-mu*(yy+r)/(r+mu)+(2-p)*r*dldr
        sg=-r*dldr
        return se,sg

    se,sg=base_scores(y)
    corrected_eta=np.zeros_like(mu)
    corrected_gamma=np.zeros_like(mu)
    for j in range(t+1):
        sj,aj=base_scores(j)
        pj=nbinom.pmf(j,r,1-z)
        corrected_eta+=pj*sj/tail
        corrected_gamma+=pj*aj/tail
    se+=corrected_eta;sg+=corrected_gamma
    return ll,np.r_[x.T@se,np.sum(sg)]


def hessian(y,x,theta,p,t,off):
    """Fourth-order central difference of independent analytic score."""
    k=len(theta); info=np.empty((k,k))
    for j in range(k):
        h=1.e-4*max(1,abs(theta[j]))
        v=np.zeros(k);v[j]=h
        a=calculations(y,x,theta-2*v,p,t,off)[1]
        b=calculations(y,x,theta-v,p,t,off)[1]
        c=calculations(y,x,theta+v,p,t,off)[1]
        d=calculations(y,x,theta+2*v,p,t,off)[1]
        info[:,j]=(d-8*c+8*b-a)/(12*h)
    return (info+info.T)/2


def predict(mu,alpha,p,t):
    r=mu**(2-p)/alpha
    z=mu/(mu+r)
    survival=lambda a,rr: np.ones_like(mu) if a<0 else nbinom.sf(a,rr,1-z)
    den=survival(t,r)
    mean=mu*survival(t-1,r+1)/den
    factorial=mu**2*(1+1/r)*survival(t-2,r+2)/den
    variance=factorial+mean-mean**2
    counts=np.arange(t+7)
    prob=np.stack([np.zeros_like(mu) if j<=t else nbinom.pmf(j,r,1-z)/den
                   for j in counts],axis=1)
    return mean,variance,prob

with OUT.open('w') as f:
    f.write(f'{TARGET}\n')
    num=0
    tries=0
    while num<TARGET:
        tries+=1
        if tries>5*TARGET:raise RuntimeError('Too many rejected datasets')
        p=1+num%2;t=(num//2)%4;k=2+(num//8)%2
        n=160+19*(num%4)
        add_it=int(num%5==0)
        has_off=int(num%3 != 0)
        has_exp=int(num%4 != 2)
        x=np.column_stack([np.ones(n),RNG.normal(size=(n,k-1))])
        true_beta=np.r_[0.90+0.35*t,RNG.normal(scale=.11,size=k-1)]
        off=RNG.normal(scale=.13,size=n) if has_off else np.zeros(n)
        exp=RNG.uniform(.72,1.42,size=n) if has_exp else np.ones(n)
        full_off=off+np.log(exp)
        mu=np.exp(x@true_beta+full_off)
        alpha=0.28+0.07*(num%4)
        r=mu**(2-p)/alpha
        success=nbinom.sf(t,r,r/(r+mu))
        draw=nbinom.cdf(t,r,r/(r+mu))+success*RNG.uniform(0.01,0.99,size=n)
        y=nbinom.ppf(draw,r,r/(r+mu)).astype(int)
        if np.any(y<=t):raise RuntimeError('Truncated sample failure')
        model=TruncatedLFNegativeBinomialP(y,x,p=p,truncation=t,offset=full_off)
        def objective(th):
            ll,score=calculations(y,x,th,p,t,full_off)
            return -ll/n,-score/n
        start=np.r_[true_beta,np.log(.35)]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            fitted=minimize(objective,start,jac=True,method='BFGS',
                            options={'gtol':1.e-10,'maxiter':400})
        theta=fitted.x
        ll,score=calculations(y,x,theta,p,t,full_off)
        info=hessian(y,x,theta,p,t,full_off)
        if max(abs(score))/n>1.e-7 or np.linalg.eigvalsh(info).min()<1.e-5:
            print(f'Skip {tries}: p={p},t={t},grad={max(abs(score))/n:.3e}',flush=True)
            continue
        raw=np.r_[theta[:-1],np.exp(theta[-1])]
        inverse=np.linalg.inv(info)
        jac=np.diag([*np.ones(k),raw[-1]])
        cov=jac@inverse@jac
        bse=np.sqrt(np.diag(cov))
        main=np.exp(x@theta[:-1]+full_off)
        mean,var,prob=predict(main,raw[-1],p,t)
        # Independent reference: python statsmodels itself calculates this likelihood.
        assert np.allclose(model.loglike(raw),ll,rtol=5.e-12,atol=5.e-10)
        if p==2:
            # 0.14.6 truncated score is valid for p=2.
            assert np.allclose(model.score(raw),np.r_[score[:-1],score[-1]/raw[-1]],
                               rtol=3.e-8,atol=4.e-7)
        trial_theta=theta+RNG.normal(scale=.055,size=k+1)
        trial=np.r_[trial_theta[:-1],np.exp(trial_theta[-1])]
        trial_ll,trial_g=calculations(y,x,trial_theta,p,t,full_off)
        trial_g[-1]/=trial[-1]
        trial_info_internal=hessian(y,x,trial_theta,p,t,full_off)
        trial_info=trial_info_internal.copy()
        trial_info[:,-1]/=trial[-1]
        trial_info[-1,:]/=trial[-1]
        trial_info[-1,-1]+=calculations(y,x,trial_theta,p,t,full_off)[1][-1]/trial[-1]**2
        f.write(f'{n} {k} {p} {t} {add_it} {has_off} {has_exp}\n')
        for i in range(n):
            f.write(str(int(y[i]))+' ');write(f,[*x[i],off[i],exp[i]])
        write(f,trial);write(f,[trial_ll]);write(f,trial_g)
        for row in trial_info:write(f,row)
        write(f,raw);write(f,bse)
        for row in cov:write(f,row)
        write(f,mean);write(f,main);write(f,var)
        for row in prob:write(f,row)
        write(f,[ll,-2*ll+2*(k+1),-2*ll+np.log(n)*(k+1)])
        f.write(f'{k-1} {n-k-1}\n')
        print(f'Wrote case {num+1}/{TARGET} p={p} t={t} alpha={raw[-1]:.4f}',flush=True)
        num+=1
print(f'Wrote {TARGET} independent NB-P reference datasets to {OUT}')
