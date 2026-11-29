#!/usr/bin/env python3
"""Independent two-level nested-logit references (SciPy, complex-step derivatives)."""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.optimize._numdiff import approx_derivative
from statsmodels.discrete.conditional_models import ConditionalLogit
import warnings

ROOT=Path(__file__).resolve().parents[1]
RNG=np.random.default_rng(315)

def logsum(a,axis):
    # Real shift also preserves complex-step derivative analyticity.
    shift=np.max(a.real,axis=axis,keepdims=True)
    shift=np.where(np.isfinite(shift),shift,0)
    return np.squeeze(shift,axis)+np.log(np.sum(np.exp(a-shift),axis=axis))

def logprob(v,nest,tau,av):
    """Direct nested GEV formula, not the Fortran row-centered recurrence."""
    dtype=np.result_type(v,tau)
    v=np.asarray(v,dtype=dtype)
    iv=np.full((len(v),len(tau)),-np.inf,dtype=dtype)
    out=np.full(v.shape,-np.inf,dtype=dtype)
    for h,t in enumerate(tau):
        cols=nest==h
        active=av[:,cols].any(axis=1)
        vv=v[np.ix_(active,cols)]/t
        mask=av[np.ix_(active,cols)]
        a=np.where(mask,vv,-np.inf)
        denom=logsum(a,1)
        iv[active,h]=t*denom
        out[np.ix_(active,cols)]=a-denom[:,None]
    den=logsum(iv,1)
    for j,h in enumerate(nest):
        active=av[:,j]
        out[active,j]+=iv[active,h]-den[active]
    return out

def csjac(fun,theta):
    a=np.asarray(theta,dtype=float)
    out=[]
    for k in range(a.size):
        z=a.astype(complex); z[k]+=1e-25j
        out.append(np.imag(fun(z))/1e-25)
    return np.stack(out,axis=-1)

def make(n,j,p,nest,mask=True):
    x=RNG.normal(size=(n,j,p))
    # Include a nest-specific covariate, but not a common intercept.
    x[:,:,0]+=0.4*(nest==0)
    av=RNG.random((n,j))>0.23 if mask else np.ones((n,j),bool)
    av[:,0]|=~av.any(axis=1)
    return x,av

def lobs(x,y,nest,theta,av):
    p=x.shape[2]
    return logprob(x@theta[:p],nest,theta[p:],av)[np.arange(len(y)),y]

def write(f,*arrs):
    for a in arrs:
        arr=np.asarray(a).ravel(order='F')
        if arr.dtype.kind in 'biu': f.write(' '.join(str(int(z)) for z in arr)+'\n')
        else: f.write(' '.join(format(float(z),'.17e') for z in arr)+'\n')

layouts=[np.array(z) for z in [[0,0,1],[0,0,1,1],[0,1,0,2,1],[0,0,0,1,1,2],[0,0,0],[0,1,2,3]]]
path=ROOT/'test/fixtures/nested_logit_reference.dat'
path.parent.mkdir(exist_ok=True)
with path.open('w') as f:
    nc=48
    mnl_checks=0
    write(f,nc)
    for case in range(nc):
        nest=layouts[case%len(layouts)]
        j=len(nest); g=nest.max()+1; p=1+case%4; n=7+case%13
        x,av=make(n,j,p,nest,case%3!=0)
        beta=RNG.normal(size=p)
        tau=RNG.uniform(.12,.96,size=g)
        if case%4==0: tau[:]=1
        if case%8==3: beta*=80; tau[:]=.08
        y=np.array([RNG.choice(np.flatnonzero(a)) for a in av])
        theta=np.r_[beta,tau]
        lp=logprob(x@beta,nest,tau,av); prob=np.exp(lp)
        scores=csjac(lambda z:lobs(x,y,nest,z,av),theta)
        # At tau=1 or for singleton nests, compare with working upstream
        # conditional logit (one success in each choice set).
        if (np.all(tau==1) or g==j) and np.max(np.abs(beta))<20:
            informative=av.sum(axis=1)>1
            a=av&informative[:,None]
            groups=np.broadcast_to(np.arange(n)[:,None],av.shape)[a]
            choices=(np.arange(j)[None,:]==y[:,None])[a].astype(int)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                sm=ConditionalLogit(choices,x[a],groups=groups)
            np.testing.assert_allclose(sm.loglike(beta),lp[np.arange(n),y].sum(),rtol=1e-12,atol=1e-11)
            np.testing.assert_allclose(sm.score(beta),scores[:,:p].sum(axis=0),rtol=1e-11,atol=1e-10)
            mnl_checks+=1
        # For each alternative perturb its utility for every row together.
        jac=csjac(lambda shift:np.exp(logprob(x@beta+shift,nest,tau,av)),np.zeros(j))
        write(f,[n,j,p,g],nest+1,x,av,y+1,beta,tau,np.where(av,lp,0),prob,jac,scores)
    # MLE cases: fixed/estimated scales, singleton nests, availability, lower/upper boundaries.
    fits=[]
    for case in range(18):
        nest=layouts[case%len(layouts)]
        j=len(nest); g=nest.max()+1; p=2+case%2; n=360+case*13
        x,av=make(n,j,p,nest,case%3!=0)
        trueb=np.array([.9,-.65,.35])[:p]
        truet=RNG.uniform(.45,.8,size=g)
        estim=(np.bincount(nest)>1)&(g>1)
        if case%3==0: estim[:]=False
        truet[~estim]=1
        if case in (7,13): truet[estim]=.1  # constrained lower-bound fits
        if case in (1,8,16): truet[estim]=1  # some upper-bound estimates
        lower=.25 if case in (7,13) else .05
        pr=np.exp(logprob(x@trueb,nest,truet,av))
        y=np.array([RNG.choice(j,p=pp/pp.sum()) for pp in pr])
        t0=truet.copy(); t0[estim]=.8
        base=np.r_[np.zeros(p),t0]
        mask=np.r_[np.ones(p,bool),estim]
        def unpack(z):
            theta=base.astype(np.result_type(z,float)); theta[mask]=z
            return theta
        def fg(z):
            theta=unpack(z)
            vals=lobs(x,y,nest,theta,av)
            grad=csjac(lambda z:lobs(x,y,nest,z,av),theta).sum(axis=0)
            return -vals.sum()/n,-grad[mask]/n
        bounds=[(None,None)]*p+[(lower,1)]*estim.sum()
        res=minimize(fg,base[mask],jac=True,method='L-BFGS-B',bounds=bounds,
                     options={'gtol':2e-10,'ftol':1e-15,'maxiter':2500,'maxls':100})
        if not res.success: raise RuntimeError(res)
        theta=unpack(res.x)
        atbound=np.r_[np.zeros(p,bool),estim&((theta[p:]<=lower+1e-8)|(theta[p:]>=1-1e-8))]
        infer=mask&~atbound
        def sc(z):
            return csjac(lambda a:lobs(x,y,nest,a,av),z).sum(axis=0)
        hess=-approx_derivative(sc,theta,method='3-point')
        cov=np.zeros((p+g,p+g)); cov[np.ix_(infer,infer)]=np.linalg.inv(hess[np.ix_(infer,infer)])
        lp=logprob(x@theta[:p],nest,theta[p:],av)
        fits.append((n,j,p,g,nest,x,av,y,t0,estim,lower,theta,lp,atbound,infer,cov))
    write(f,len(fits))
    for n,j,p,g,nest,x,av,y,t0,estim,lower,theta,lp,atbound,infer,cov in fits:
        write(f,[n,j,p,g],nest+1,x,av,y+1,t0,estim,[lower],theta,
              [lp[np.arange(n),y].sum()],np.exp(lp),atbound,infer,cov)
print('Generated',nc,'probability/score/derivative cases and',len(fits),'MLE cases; boundary fits:',
      sum(z[-3].any() for z in fits))
print('Direct conditional-logit probability-limit likelihood and score cross-checks:',mnl_checks)
