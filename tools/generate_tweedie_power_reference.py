#!/usr/bin/env python3
"""Reproduce fixed-mean and alternating GLM Tweedie-power fixtures with statsmodels."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp
import statsmodels.api as sm

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(272)

def equation(y,mu,df,p):
    logs=np.log(mu)
    active=y!=mu
    lw=2*np.log(np.abs(y[active]-mu[active]))-p*logs[active]
    lsum=logsumexp(lw)
    w=np.exp(lw-lsum)
    avg=w@logs[active]
    score=df/len(y)*avg-logs.mean()
    deriv=-df/len(y)*(w@(logs[active]-avg)**2)
    return score,deriv,lsum-np.log(df)

fixed=[]
for i in range(64):
    n=70+5*i
    k=1+i%5
    z=rng.normal(size=n)
    z-=z.mean()
    mu=np.exp(z*(0.4+0.2*(i%6)))
    p0=1.25+0.5*(i%7)
    low,high=(1.01,5.) if i%4 else (0.,6.)
    # Positive responses with power-dependent residual moments, some exact zero residuals.
    y=mu+np.abs(rng.normal(size=n))*mu**(p0/2)
    if i%3==0:
        y[::13]=mu[::13]
    # Provide a full-rank design with k coefficients to define the df.
    design=np.column_stack([np.ones(n),rng.normal(size=(n,k-1))])
    model=sm.GLM(y,design,family=sm.families.Tweedie(var_power=1.5))
    if equation(y,mu,n-k,low)[0]<=0 or equation(y,mu,n-k,high)[0]>=0:
        # deterministic residual pattern guarantees an interior root if sampling
        # variability put a case outside the bracket
        y=mu+mu**(p0/2)
        model=sm.GLM(y,design,family=sm.families.Tweedie(var_power=1.5))
    p=brentq(lambda t: equation(y,mu,n-k,t)[0],low,high,xtol=1e-13)
    py=model.estimate_tweedie_power(mu,low=low,high=high)
    np.testing.assert_allclose(p,py,rtol=0,atol=3e-11)
    score,deriv,logscale=equation(y,mu,n-k,p)
    fixed.append((n,n-k,low,high,y,mu,p,np.exp(logscale),deriv,logscale,
                  equation(y,mu,n-k,low)[0],equation(y,mu,n-k,high)[0]))

fits=[]
tries=0
while len(fits)<18 and tries<400:
    tries+=1
    i=len(fits)
    n=240+20*(i%6)
    k=2+i%2
    x=rng.uniform(-1.7,1.7,size=(n,k))
    design=sm.add_constant(x)
    beta=np.array([0.05,0.75,-0.4,0.22])[:k+1]
    offset=rng.uniform(-0.2,0.2,n) if i%3 else np.zeros(n)
    exposure=np.exp(rng.uniform(-0.5,0.5,n)) if i%3==2 else np.ones(n)
    mu=np.exp(design@beta+offset+np.log(exposure))
    truep=1.25+0.12*(i%5)
    phi=0.35+0.08*(i%4)
    count=rng.poisson(mu**(2-truep)/(phi*(2-truep)))
    y=np.zeros(n)
    pos=count>0
    y[pos]=rng.gamma(count[pos]*(2-truep)/(truep-1),phi*(truep-1)*mu[pos]**(truep-1))
    a,b=1.01,1.99
    start=[1.2,1.5,1.8][i%3]
    relax=0.6 if i%2 else 1.0
    p=start
    for it in range(1,101):
        model=sm.GLM(y,design,family=sm.families.Tweedie(var_power=p),offset=offset.copy(),exposure=exposure.copy())
        fit=model.fit(scale='X2',maxiter=200,tol=1e-12)
        if not fit.converged: break
        try:
            phat=model.estimate_tweedie_power(fit.fittedvalues,low=a,high=b)
        except ValueError:
            break
        if abs(phat-p)<=1e-7*max(1,abs(p)):
            # Confirm that the profile fixed point agrees with independent root solve
            np.testing.assert_allclose(equation(y,fit.fittedvalues,n-k-1,phat)[0],0,atol=2e-12)
            fits.append((n,k,start,relax,y,x,offset,exposure,p,phat,fit.scale,fit.params,fit.cov_params(),fit.fittedvalues))
            break
        p+=relax*(phat-p)
assert len(fits)==18, len(fits)

def row(f,values):
    f.write(' '.join(f'{float(v):.17e}' for v in np.ravel(values))+'\n')

out=ROOT/'test'/'fixtures'/'tweedie_power_reference.dat'
with out.open('w') as f:
    f.write(f'{len(fixed)} {len(fits)}\n')
    for n,df,a,b,y,mu,p,scale,deriv,logscale,fa,fb in fixed:
        f.write(f'{n} {df} {a:.17e} {b:.17e}\n')
        row(f,y); row(f,mu); row(f,[p,scale,deriv,logscale,fa,fb])
    for n,k,start,relax,y,x,offset,exposure,p,phat,scale,params,cov,mu in fits:
        f.write(f'{n} {k} {start:.17e} {relax:.17e}\n')
        row(f,y)
        for xi in x: row(f,xi)
        row(f,offset); row(f,exposure); row(f,[p,phat,scale]); row(f,params)
        for ci in cov: row(f,ci)
        row(f,mu)
print(f'PASS: {len(fixed)} fixed-mean statsmodels/brentq references, {len(fits)} alternating GLM references; {tries} candidates')
