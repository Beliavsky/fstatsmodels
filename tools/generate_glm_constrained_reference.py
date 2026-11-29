#!/usr/bin/env python3
"""Generate equality-constrained GLM references with independent SVD and SciPy root.
Cross-check identifiable nontrivial restrictions with statsmodels GLM.fit_constrained.
"""
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.optimize import root
from scipy.special import expit, gammaln, xlogy
from scipy.stats import chi2
import statsmodels.api as sm

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(256)
fixtures=[]
cross=0

def fit_ref(y,x,offset,family,r,q):
    # Normalize row units before using an independent SVD to determine rank.
    rn=np.max(np.abs(r),axis=1) if len(r) else np.empty(0)
    rn[rn==0]=1
    a=r/rn[:,None]; b=q/rn
    p=la.lstsq(a,b,cond=1e-12)[0] if len(r) else np.zeros(x.shape[1])
    z=la.null_space(a,rcond=1e-12) if len(r) else np.eye(x.shape[1])
    h=x@z; o=offset+x@p
    def calc(t):
        eta=o+h@t
        if family==1:
            mu=expit(eta); w=mu*(1-mu)
            ll=np.sum(y*eta-np.logaddexp(0,eta))
        else:
            mu=np.exp(eta); w=mu
            ll=np.sum(y*eta-mu-gammaln(y+1))
        return mu,w,ll,h.T@(y-mu),h.T@(w[:,None]*h)
    if h.shape[1]:
        opt=root(lambda t:calc(t)[3],np.zeros(h.shape[1]),jac=lambda t:-calc(t)[4],tol=1e-11)
        t=opt.x
        assert np.max(np.abs(calc(t)[3]))<1e-7, opt.message
    else:
        t=np.empty(0)
    mu,w,ll,score,info=calc(t)
    cov=z@la.inv(info)@z.T if h.shape[1] else np.zeros((x.shape[1],x.shape[1]))
    dev=-2*ll if family==1 else 2*np.sum(mu-y+xlogy(y,y/mu))
    return p+z@t,cov,mu,ll,dev,np.sum((y-mu)**2/w),z.shape[1]

for j in range(64):
    family=1+j%2; k=3+j%4; n=75+2*j; insert=j%3==0
    x=rng.normal(size=(n,k)); x[:,0]=1
    if j%7==0: x[:,1]=rng.integers(0,2,n)
    off=rng.normal(0,0.25,n) if j%4<2 else np.zeros(n)
    btrue=rng.normal(0,.26,k)
    mu=expit(off+x@btrue) if family==1 else np.exp(off+x@btrue)
    y=rng.binomial(1,mu) if family==1 else rng.poisson(mu)
    mode=(j//2)%8
    if mode==0:
        r=np.zeros((0,k)); q=np.zeros(0)
    elif mode==1:
        r=np.eye(k)[[1]];q=np.array([.1])
    elif mode==2:
        r=np.zeros((1,k));r[0,1:3]=[1,-1];q=np.array([.15])
    elif mode==3:
        r=rng.normal(size=(2,k));q=r@rng.normal(0,.12,k)
    elif mode==4:
        r=np.eye(k);q=rng.normal(0,.15,k)
    elif mode==5:
        a=rng.normal(size=(2,k));b=a@rng.normal(0,.1,k)
        r=np.vstack([a,a[0]-2*a[1],np.zeros(k)]);q=np.r_[b,b[0]-2*b[1],0.]
    elif mode==6:
        a=rng.normal(size=(1,k));b=a@rng.normal(0,.1,k)
        r=np.vstack([a,1e-80*a,-1e80*a]);q=np.r_[b,1e-80*b,-1e80*b]
    else:
        r=rng.normal(size=(k-1,k));q=r@rng.normal(0,.12,k)
    params,cov,means,ll,dev,pearson,free=fit_ref(y,x,off,family,r,q)
    *_,ull,_,_,_=fit_ref(y,x,off,family,np.zeros((0,k)),np.zeros(0))
    rank=k-free
    lr=max(0,2*(ull-ll)); pv=chi2.sf(lr,rank) if rank else 1.
    if 0<rank<k and len(r)==rank:
        fam=sm.families.Binomial() if family==1 else sm.families.Poisson()
        model=sm.GLM(y,x,family=fam,offset=off)
        smfit=model.fit_constrained((r,q),tol=1e-12,maxiter=200)
        np.testing.assert_allclose(params,smfit.params,rtol=3e-7,atol=3e-8)
        np.testing.assert_allclose(cov,smfit.cov_params(),rtol=3e-6,atol=2e-8)
        np.testing.assert_allclose(ll,smfit.llf,rtol=1e-10,atol=1e-9)
        cross+=1
    vals=[y,x,off,r,q,params,cov,means,[ll,dev,pearson,-2*ll+2*free,-2*ll+np.log(n)*free,lr,pv,ull]]
    fixtures.append(([n,k,len(r),family,int(insert),rank],vals))

out=ROOT/'test/fixtures/glm_constrained_reference.dat'
with out.open('w') as f:
    f.write(f'{len(fixtures)}\n')
    for hdr,vals in fixtures:
        f.write(' '.join(map(str,hdr))+'\n')
        for v in vals:
            arr=np.asarray(v).ravel(order='F')
            if len(arr): f.write(' '.join(f'{t:.17e}' for t in arr)+'\n')
print(f'PASS: {len(fixtures)} independent constrained fits; {cross} direct statsmodels comparisons')
