#!/usr/bin/env python3
"""Independent SciPy references for grouped continuous distribution estimation."""
from pathlib import Path
import contextlib
import io
import numpy as np
from scipy import optimize, stats, special
from statsmodels.sandbox.distributions.estimators import fitbinned, fitbinnedgmm

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(282)

def dist(family,b):
    if family==1: return stats.norm(loc=b[0],scale=np.exp(b[1]))
    if family==2: return stats.logistic(loc=b[0],scale=np.exp(b[1]))
    if family==3: return stats.expon(scale=np.exp(b[0]))
    if family==4: return stats.weibull_min(np.exp(b[0]),scale=np.exp(b[1]))
    raise ValueError(family)

def prob(family,b,edges):
    d=dist(family,b)
    cdf=d.cdf(edges); sf=d.sf(edges)
    p=np.where(cdf[1:]<=sf[:-1],np.diff(cdf),-np.diff(sf))
    return p/p.sum()

def diff(fn,b):
    eye=np.eye(len(b)); h=0.0001
    return np.column_stack([(8*(fn(b+h*e)-fn(b-h*e))-(fn(b+2*h*e)-fn(b-2*h*e)))/(12*h) for e in eye])

def fit(family,edges,freq,b0,method,w):
    n=freq.sum(); obs=freq/n
    def fn(b):
        p=prob(family,b,edges)
        if method==0:
            if np.any(p[freq>0]<=0): return 1e100
            return -np.dot(obs[freq>0],np.log(p[freq>0]))
        return np.dot(w,(p-obs)**2)
    def jac(b):
        p=prob(family,b,edges); d=diff(lambda x:prob(family,x,edges),b)
        return -obs[freq>0] @ (d[freq>0]/p[freq>0,None]) if method==0 else 2*(w*(p-obs)) @ d
    a=optimize.minimize(fn,b0,jac=jac,method='BFGS',options={'gtol':1e-11,'maxiter':1000})
    if np.max(np.abs(jac(a.x)))>2e-8: raise RuntimeError((family,method,a.message,jac(a.x)))
    return a.x,fn(a.x)

def line(a): return ' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))
class Adapter:
    def __init__(self,family):self.family=family
    def cdf(self,x,*b):return dist(self.family,np.array(b)).cdf(x)

cases=[]; upstream=0
for family in range(1,5):
    for rep in range(12):
        k=1 if family==3 else 2
        btrue=np.array([rng.uniform(-0.3,0.3)]) if family==3 else np.array([rng.uniform(-0.35,0.4),rng.uniform(-0.2,0.3)])
        d=dist(family,btrue)
        q=np.sort(np.r_[0.035, rng.uniform(.10,.9,size=5+rep%4),.965])
        finite=d.ppf(q)
        cond=rep%3==1
        edges=finite if cond else np.r_[-np.inf,finite,np.inf]
        if family>=3 and not cond: edges[0]=0.0
        p=prob(family,btrue,edges)
        n=[100,350,1700,5000][rep%4]
        freq=rng.multinomial(n,p)
        b0=btrue+rng.normal(0,.20,size=k)
        obs=freq/n
        prelim,_=fit(family,edges,freq,b0,1,np.ones(len(freq)))
        for method in range(4):
            w=np.ones(len(freq)) if method in (0,1) else (1/np.maximum(prob(family,prelim,edges),1e-10) if method==2 else obs)
            b,f=fit(family,edges,freq,prelim if method==2 else b0,method,w)
            p=prob(family,b,edges); D=diff(lambda x:prob(family,x,edges),b)
            S=np.diag(p)-np.outer(p,p)
            if method==0:
                cov=np.linalg.inv(D.T @ (D/p[:,None]))/n
            else:
                A=D.T @ (D*w[:,None]); V=np.linalg.solve(A,D.T*w[None,:]); cov=V@S@V.T/n
            llf=special.gammaln(n+1)-special.gammaln(freq+1).sum()+special.xlogy(freq,p).sum()
            pearson=np.sum((freq-n*p)**2/(n*p)); deviance=2*special.xlogy(freq,obs/p).sum()
            df=len(p)-1-k
            gof=[stats.chi2.sf(pearson,df),stats.chi2.sf(deviance,df),stats.chi2.sf(n*f,df) if method==2 else 0]
            cases.append((family,cond,method,edges,freq,b0,b,f,p,w,cov,llf,pearson,deviance,gof,prelim))
            if rep<3 and not cond and np.all(freq>0) and method in (0,1,3):
                with contextlib.redirect_stdout(io.StringIO()):
                    sm=fitbinned(Adapter(family),freq,edges,b0) if method==0 else fitbinnedgmm(Adapter(family),freq,edges,b0,weightsoptimal=(method==3))
                np.testing.assert_allclose(sm,b,atol=2e-4,rtol=1e-4)
                upstream+=1
path=ROOT/'test/fixtures/binned_distribution_reference.dat'
with path.open('w') as out:
    out.write(str(len(cases))+'\n')
    for family,cond,method,edges,freq,b0,b,f,p,w,cov,llf,pearson,deviance,gof,prelim in cases:
        out.write(f'{family} {int(cond)} {method} {len(freq)} {len(b)}\n')
        out.write(line(edges)+'\n'+' '.join(str(i) for i in freq)+'\n')
        for x in [b0,b,[f],p,w,cov,[llf,pearson,deviance],gof,prelim]:out.write(line(x)+'\n')
print(f'{len(cases)} reference fits, {upstream} direct statsmodels comparisons')
