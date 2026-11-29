#!/usr/bin/env python3
"""Independent split-variable optimization and statsmodels 0.14.6 cross-checks."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root
import statsmodels.api as sm

OUT=Path(__file__).resolve().parents[1]/'test/fixtures/glm_power_regularized_reference.dat'
rng=np.random.default_rng(2592026)

def reference(y,x,base,p,phi,a,l1,b0):
    k=x.shape[1]; n=len(y)
    l=a*l1; ridge=a*(1-l1)
    pos=y>0
    logy=np.zeros(n); logy[pos]=np.log(y[pos])
    def fun(b):
        eta=x@b+base
        # Only used as a guard during optimization, not at any reference solution.
        if np.max(np.abs(eta))>40:
            return 1e100, np.zeros(k)
        mu=np.exp(eta)
        if p==2:
            d=y/mu-1+eta-logy
        elif p==3:
            d=(y/mu-1)**2/(2*y)
        else:
            d=mu**(2-p)/(2-p)
            d[pos] += y[pos]*mu[pos]**(1-p)/(p-1) - y[pos]**(2-p)/((2-p)*(p-1))
        g=x.T@((mu-y)*mu**(1-p))/(n*phi)+ridge*b
        return np.mean(d)/phi+.5*np.dot(ridge,b*b),g
    def split(z):
        b=z[:k]-z[k:]
        f,g=fun(b)
        return f+np.dot(l,z[:k]+z[k:]), np.r_[g+l,-g+l]
    starts=[b0,np.zeros(k)]
    sol=[]
    for start in starts:
        r=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,
                   bounds=[(0,None)]*(2*k),method='L-BFGS-B',
                   options=dict(gtol=1e-11,ftol=1e-15,maxiter=3000,maxls=50))
        b=r.x[:k]-r.x[k:]; b[np.abs(b)<1e-7]=0
        free=(b!=0)|(l==0)
        if np.any(free):
            sign=np.sign(b[free]);
            def eq(v):
                c=np.zeros(k);c[free]=v
                return fun(c)[1][free]+l[free]*sign
            rr=root(eq,b[free],tol=1e-11)
            if np.max(np.abs(eq(rr.x)))<1e-8:
                c=np.zeros(k);c[free]=rr.x
                if np.all((l[free]==0)|(np.sign(rr.x)==sign)):
                    b=c
        f,g=fun(b)
        err=np.max(np.where(b!=0,np.abs(g+l*np.sign(b)),np.maximum(np.abs(g)-l,0)))
        if err<1e-7:sol.append((f+l@np.abs(b),b,err))
    if not sol:raise RuntimeError('No reference optimum')
    return min(sol,key=lambda r:r[0]),fun

cases=[];direct=0
for fam in range(1,4):
    for j in range(16):
        n=75+3*j; k=5
        if j>=14:n=18;k=26
        inserted=j%2==0
        p={1:2.,2:3.,3:[1.15,1.4,1.65,1.9][j%4]}[fam]
        phi=[1.,.4,1.,1.8][j%4]
        l1=[1.,.65,.25,0.][j%4]
        if j>=14:l1=0.
        x=np.c_[np.ones(n),rng.normal(size=(n,k-1))*.7]
        if j==13:x[:,-1]=x[:,-2] # exact duplicate, ridge or elastic net is identifiable
        beta=np.zeros(k);beta[:4]=[.15,.35,-.2,.12]
        offset=rng.normal(0,.08,n) if j%3 else np.zeros(n)
        exposure=rng.uniform(.8,1.2,n) if j%4 else np.ones(n)
        base=offset+np.log(exposure);mu=np.exp(x@beta+base)
        if fam==1:
            y=rng.gamma(shape=4.,scale=mu/4.)
            family=sm.families.Gamma(link=sm.families.links.Log())
        elif fam==2:
            y=rng.wald(mu,np.full(n,5.))
            family=sm.families.InverseGaussian(link=sm.families.links.Log())
        else:
            disp=.65
            count=rng.poisson(mu**(2-p)/(disp*(2-p)))
            y=rng.gamma(count*(2-p)/(p-1),disp*(p-1)*mu**(p-1))
            family=sm.families.Tweedie(var_power=p,link=sm.families.links.Log())
        a=np.full(k,.045+.015*(j%3));a[0]=0. if j%2 else .02
        if j%3==1:a[2:]*=np.linspace(.5,1.5,k-2)
        if j>=14:a[1:]=.18
        start=np.zeros(k);start[:2]=[.1,.1] if j%3==1 else 0
        (obj,b,err),fun=reference(y,x,base,p,phi,a,l1,start)
        # Verify gradient against the upstream analytical GLM score at fixed dispersion.
        model=sm.GLM(y,x,family=family,offset=offset,exposure=exposure)
        np.testing.assert_allclose(fun(b)[1],-model.score(b,scale=phi)/n+a*(1-l1)*b,atol=2e-11)
        # Compare the original regularized fit when its objective uses fixed unit scale.
        if phi==1. and l1>0 and j<14:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                try:
                    # Upstream fit_elasticnet mutates the offset when exposure is also present.
                    # Isolate that comparison from the reference data and model.
                    upstream=sm.GLM(y,x,family=family,offset=offset.copy(),exposure=exposure.copy())
                    sr=upstream.fit_regularized(alpha=a,L1_wt=l1,maxiter=500,cnvrg_tol=1e-11,zero_tol=1e-10)
                    if np.max(np.abs(sr.params-b))<2e-6:direct+=1
                    else:print('upstream different',fam,j,np.max(np.abs(sr.params-b)))
                except (ValueError,ArithmeticError):pass
        refit=(j%3!=2 and j<13)
        selected=np.flatnonzero((b!=0)|(a*l1==0))
        bf=b.copy();cov=np.zeros((k,k))
        if refit:
            def score(v):
                c=np.zeros(k);c[selected]=v
                return model.score(c,scale=phi)[selected]
            if len(selected):
                rr=root(score,b[selected],tol=1e-11)
                assert np.max(np.abs(score(rr.x)))<1e-7
                bf[:]=0.;bf[selected]=rr.x
                fm=np.exp(x@bf+base)
                z=x[:,selected]
                cov[np.ix_(selected,selected)]=np.linalg.inv(z.T@((fm**(2-p)/phi)[:,None]*z))
            else:bf[:]=0.
        fm=np.exp(x@bf+base)
        dev=family.deviance(y,fm,scale=1.)
        pear=np.sum((y-fm)**2/fm**p)
        ll=model.loglike(bf,scale=phi) if fam<3 else 0.
        penalty=np.dot(a,l1*np.abs(b)+.5*(1-l1)*b*b)
        np.testing.assert_allclose(obj,family.deviance(y,np.exp(x@b+base),scale=1.)/(2*n*phi)+penalty,atol=2e-12)
        cases.append((fam,n,k,inserted,p,phi,l1,refit,y,x[:,1:] if inserted else x,offset,exposure,a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected))

def fmt(a):return ' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel())+'\n'
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for fam,n,k,ins,p,phi,l1,refit,y,x,off,expo,a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected in cases:
        f.write(f'{fam} {n} {k} {int(ins)} {p:.17g} {phi:.17g} {l1:.17g} {int(refit)} {len(selected)}\n')
        for row in (y,off,expo,a,start):f.write(fmt(row))
        for row in x:f.write(fmt(row))
        for row in (b,bf,fm,[dev,pear,ll,obj,penalty]):f.write(fmt(row))
        for row in cov:f.write(fmt(row))
        if len(selected):f.write(' '.join(str(v+1) for v in selected)+'\n')
print(f'{len(cases)} independent reference fits; {direct} direct statsmodels regularized comparisons')
