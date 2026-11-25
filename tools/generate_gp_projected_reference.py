#!/usr/bin/env python3
"""Independent dense NumPy references for DTC and FITC inducing-point GPs.

The Fortran module uses m x m Woodbury/Cholesky identities. This generator
instead constructs the full n x n approximate covariance and conditions it
with dense NumPy linear algebra. Both include derivative observations.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FIXTURE=ROOT/'test/fixtures/gp_projected_reference.dat'
RNG=np.random.default_rng(615943)

def kernel(x,z,amplitude,length,types_x,types_z):
    nx=x.shape[1]
    nz=z.shape[1]
    k=np.empty((nx,nz))
    for i in range(nx):
        for j in range(nz):
            d=x[:,i]-z[:,j]
            v=amplitude**2*np.exp(-0.5*np.sum((d/length)**2))
            a,b=types_x[i],types_z[j]
            if a and b:
                v*=((1.0/length[a-1]**2 if a==b else 0.)
                    -d[a-1]*d[b-1]/(length[a-1]**2*length[b-1]**2))
            elif a:
                v*=-d[a-1]/length[a-1]**2
            elif b:
                v*=d[b-1]/length[b-1]**2
            k[i,j]=v
    return k

def line(f,v):
    f.write(' '.join(f'{float(p):.17e}' for p in np.asarray(v).ravel())+'\n')

cases=126
max_condition=0.0
with FIXTURE.open('w',encoding='utf-8') as f:
    f.write(f'{cases}\n')
    for ic in range(cases):
        if ic==0:
            ndim,n,m,nq=1,1,1,1
            x=np.zeros((1,1)); inducing=x.copy(); query=x.copy()
            y=np.array([3.]); noise=np.array([1.]);future=np.array([.5])
            amplitude=2.;length=np.array([.7]);tx=tu=tq=np.array([0]);which='dtc'
        elif ic==1:
            # FITC with a deliberately small inducing set: diagonal correction
            # and off-diagonal covariance must differ from DTC.
            ndim,n,m,nq=1,4,1,3
            x=np.array([[-1.5,-.5,.4,1.6]])
            inducing=x[:,1:2].copy();query=np.array([[-1.,0.,1.]])
            y=np.array([-.6,.2,.1,1.]);noise=np.array([.08,.07,.12,.11]);future=np.array([.02,.03,.04])
            amplitude=1.3;length=np.array([.85]);tx=np.zeros(n,dtype=int);tu=np.zeros(m,dtype=int)
            tq=np.zeros(nq,dtype=int);which='fitc'
        else:
            ndim=1+ic%3
            n=4+ic%17
            # Full inducing set only for small, well-spaced cases.
            if ic%21==0:
                ndim,n,m=2,4,4
            else:
                m=1+(ic%min(n,7))
            nq=1+ic%6
            x=RNG.uniform(-2.,2.,(ndim,n))
            inducing=RNG.uniform(-2.,2.,(ndim,m))
            query=RNG.uniform(-2.3,2.3,(ndim,nq))
            if ic%21==0:
                x=np.array([[-1.7,0.,1.6,0.],[-1.,1.7,-1.1,0.]])
                inducing=x.copy()
            elif ic%3==0:
                inducing=x[:,RNG.choice(n,size=m,replace=False)].copy()
            y=RNG.normal(0.,1.,n)
            noise=RNG.uniform(.025,.3,n)
            future=RNG.uniform(0.,.12,nq)
            amplitude=float(np.exp(RNG.uniform(-.5,.7)))
            length=np.exp(RNG.uniform(-.65,.5,ndim))
            tx=RNG.integers(0,ndim+1,n)
            tu=RNG.integers(0,ndim+1,m)
            tq=RNG.integers(0,ndim+1,nq)
            if ic%3==0:tx[:]=0;tu[:]=0;tq[:]=0
            if ic%21==0:tu=tx.copy()
            which='fitc' if ic%2 else 'dtc'
        # Keep reference cases adequately conditioned so the independent
        # dense n x n and reduced m x m formulas agree to stringent tolerances.
        if ic>1 and ic%21!=0:
            for _ in range(18):
                trial=kernel(inducing,inducing,amplitude,length,tu,tu)
                if np.linalg.cond(trial)<1.e5:
                    break
                length=length*.75
        kmm=kernel(inducing,inducing,amplitude,length,tu,tu)
        kmn=kernel(inducing,x,amplitude,length,tu,tx)
        cond=np.linalg.cond(kmm)
        max_condition=max(max_condition,float(cond))
        qnn=kmn.T@np.linalg.solve(kmm,kmn)
        prior_diag=np.diag(kernel(x,x,amplitude,length,tx,tx))
        diagcorr=np.maximum(0,prior_diag-np.diag(qnn)) if which=='fitc' else np.zeros(n)
        sigma=qnn+np.diag(noise+diagcorr)
        sign,logdet=np.linalg.slogdet(sigma)
        assert sign>0
        loglike=-0.5*(y@np.linalg.solve(sigma,y)+logdet+n*np.log(2*np.pi))
        kmq=kernel(inducing,query,amplitude,length,tu,tq)
        ks=kernel(query,query,amplitude,length,tq,tq)
        prior_cross=kmq.T@np.linalg.solve(kmm,kmn)
        posterior_mean=prior_cross@np.linalg.solve(sigma,y)
        posterior_cov=ks-prior_cross@np.linalg.solve(sigma,prior_cross.T)
        posterior_cov=(posterior_cov+posterior_cov.T)*.5
        observed_cov=posterior_cov+np.diag(future)
        f.write(f'{ndim} {n} {m} {nq}\n{which}\n{amplitude:.17e}\n')
        line(f,length)
        for j in range(n):
            f.write(f'{y[j]:.17e} {noise[j]:.17e} {tx[j]} ')
            line(f,x[:,j])
        for j in range(m):
            f.write(f'{tu[j]} ');line(f,inducing[:,j])
        for j in range(nq):
            f.write(f'{tq[j]} {future[j]:.17e} ');line(f,query[:,j])
        line(f,[loglike]);line(f,diagcorr);line(f,posterior_mean)
        for j in range(nq):line(f,posterior_cov[j,:])
        for j in range(nq):line(f,observed_cov[j,:])
print(f'Generated {cases} {FIXTURE.name} fixtures; maximum Kmm condition={max_condition:.3g}')
