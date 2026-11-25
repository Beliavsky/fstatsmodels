#!/usr/bin/env python3
"""Deterministic statsmodels 0.14.6 references for Durbin-Levinson/Yule-Walker AR.

All AR coefficient paths are taken from statsmodels' ARIMA Durbin-Levinson
estimator and independently crosschecked against Yule-Walker AR(p).
"""
from pathlib import Path
import numpy as np
from statsmodels.tsa.arima.estimators.durbin_levinson import durbin_levinson
from statsmodels.tsa.arima.estimators.yule_walker import yule_walker
from statsmodels.regression.linear_model import yule_walker as regression_yule_walker
from statsmodels.tsa.stattools import acovf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test/fixtures/ar_moment_reference.dat'
rng=np.random.default_rng(20261123)
cases=[]
for k in range(160):
    n=22+(k*19)%121
    p=(k*7 + k//13) % 11
    dm=bool(k%2)
    adj=bool((k//2)%2)
    t=np.arange(n)
    e=rng.standard_normal(n)
    family=k%7
    if family==0:
        x=np.empty(n);x[0]=e[0]+2.5
        for i in range(1,n):x[i]=0.75+0.72*x[i-1]+0.65*e[i]
    elif family==1:
        x=np.empty(n);x[0:2]=e[0:2]
        for i in range(2,n):x[i]=0.4+0.5*x[i-1]-0.32*x[i-2]+e[i]
    elif family==2:
        x=3.2+0.7*np.sin(0.16*t)+0.8*e
    elif family==3:
        x=2.0+e*0.8;x[n//2]+=3.0
    elif family==4:
        x=2.3+np.cos(0.8*t)+e*0.7
    elif family==5:
        x=-0.6+np.cumsum(e)/np.sqrt(n)
    else:
        x=0.4+e
    params,_=durbin_levinson(x,ar_order=p,demean=dm,adjusted=adj)
    path=[np.asarray(z.ar_params,dtype=float) for z in params]
    sigma=np.asarray([z.sigma2 for z in params],dtype=float)
    if not np.isfinite(sigma).all() or (p>0 and (sigma<=0).any()):
        raise ValueError(f'Invalid reference covariance for case {k}')
    final,_=yule_walker(x,ar_order=p,demean=dm,adjusted=adj)
    np.testing.assert_allclose(path[-1],final.ar_params,rtol=3e-10,atol=3e-11)
    np.testing.assert_allclose(sigma[-1],final.sigma2,rtol=3e-10,atol=3e-11)
    reg_ar,reg_sd=regression_yule_walker(x,order=p,demean=dm,method='adjusted' if adj else 'mle')
    np.testing.assert_allclose(path[-1],reg_ar,rtol=3e-10,atol=3e-11)
    np.testing.assert_allclose(sigma[-1],reg_sd**2,rtol=3e-10,atol=3e-11)
    cov=acovf(x,demean=dm,adjusted=adj,fft=False,nlag=p)
    pacf=np.r_[1.0,[path[j][-1] for j in range(1,p+1)]]
    mean=float(x.mean()) if dm else 0.0
    intercept=mean*(1-path[-1].sum())
    fitted=np.array([intercept+sum(path[-1][j]*x[i-j-1] for j in range(p)) for i in range(p,n)])
    residuals=x[p:]-fitted
    steps=3+k%4
    augmented=x.tolist();forecast=[]
    for h in range(steps):
        value=intercept+sum(path[-1][j]*augmented[-j-1] for j in range(p))
        forecast.append(value);augmented.append(value)
    cases.append((n,p,int(dm),int(adj),steps,x,cov,sigma,pacf,mean,intercept,path,fitted,residuals,forecast))

def write_vec(f, values):
    values=np.asarray(values,dtype=float)
    if values.size: f.write(' '.join(f'{val:.17e}' for val in values)+'\n')
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for n,p,dm,adj,steps,x,cov,sigma,pacf,mean,intercept,path,fitted,residuals,forecast in cases:
        f.write(f'{n} {p} {dm} {adj} {steps}\n')
        write_vec(f,x)
        write_vec(f,cov)
        write_vec(f,sigma)
        write_vec(f,pacf)
        write_vec(f,[mean,intercept])
        for order in range(1,p+1):write_vec(f,path[order])
        write_vec(f,fitted)
        write_vec(f,residuals)
        write_vec(f,forecast)
print(f'Wrote {len(cases)} Durbin-Levinson / Yule-Walker reference cases to {OUT}')
