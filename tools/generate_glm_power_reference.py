#!/usr/bin/env python3
"""Generate deterministic statsmodels 0.14.6 Gamma/IG/Tweedie-log GLM fixtures.

Run from project root: python tools/generate_glm_power_reference.py
"""
from __future__ import annotations
import pathlib
import numpy as np
import statsmodels.api as sm

ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'glm_power_reference.dat'
rng=np.random.default_rng(20261123)
cases=[]
for fam in (1,2,3):
    for j in range(18):
        n=int(rng.integers(75,151))
        k=(j%3)+1
        add_intercept=(j%2==0)
        p={1:2.0,2:3.0,3:[1.2,1.45,1.7,1.9][j%4]}[fam]
        x0=rng.normal(size=(n,k)) * (0.6+0.25*(j%3))
        if not add_intercept:
            x=np.column_stack((np.ones(n),x0))
        else:
            x=x0
        xx=np.column_stack((np.ones(n),x0))
        beta=np.array([0.2,0.25,-0.18,0.10][:k+1],dtype=float)
        offset=rng.normal(0,.06,n) if j%3 else np.zeros(n)
        exposure=rng.uniform(.75,1.30,n) if j%4 else np.ones(n)
        mu=np.exp(xx@beta+offset+np.log(exposure))
        phi=.16+.10*(j%5)
        if fam==1:
            y=rng.gamma(shape=1/phi, scale=mu*phi)
            family=sm.families.Gamma(link=sm.families.links.Log())
        elif fam==2:
            y=rng.wald(mean=mu,scale=np.full(n,1/phi))
            family=sm.families.InverseGaussian(link=sm.families.links.Log())
        else:
            rate=mu**(2-p)/(phi*(2-p))
            count=rng.poisson(rate)
            shape=(2-p)/(p-1)
            size=phi*(p-1)*mu**(p-1)
            y=rng.gamma(shape=count*shape,scale=size)
            y[count==0]=0
            family=sm.families.Tweedie(var_power=p,link=sm.families.links.Log(),eql=False)
        # For insertion case pass the reduced X but fit Python using the full design.
        result=sm.GLM(y,xx,family=family,offset=offset,exposure=exposure).fit(maxiter=250,tol=1.e-12)
        if not result.converged:
            print('unconverged',fam,j)
            continue
        cases.append((fam,n,k,add_intercept,p,y,offset,exposure,x,result))

def fmt(a):
    a=np.asarray(a).ravel()
    return ' '.join(format(float(t),'.17g') for t in a) + '\n'
with OUT.open('w',encoding='utf8') as f:
    f.write(f'{len(cases)}\n')
    for fam,n,k,added,p,y,off,exp,x,r in cases:
        f.write(f'{fam} {n} {x.shape[1]} {int(added)} {len(r.params)} {p:.17g}\n')
        f.write(fmt(y));f.write(fmt(off));f.write(fmt(exp))
        for row in x:f.write(fmt(row))
        f.write(fmt(r.params));f.write(fmt(r.bse))
        for row in r.cov_params():f.write(fmt(row))
        f.write(fmt(r.fittedvalues));f.write(fmt(r.scale*r.fittedvalues**p))
        llf=float(r.llf) if fam<3 else 0.0
        aic=float(r.aic) if fam<3 else 0.0
        bic=float(r.bic_llf) if fam<3 else 0.0
        f.write(fmt([r.scale,r.deviance,r.pearson_chi2,llf,aic,bic]))
print('wrote',len(cases),'cases to',OUT,'size',OUT.stat().st_size)
