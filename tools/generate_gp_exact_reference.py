#!/usr/bin/env python3
"""Deterministic NumPy reference for exact Gaussian-process conditioning.

This is an independent mathematical reference for adapted gpf covariance
formulas and the fortgp-style dense GP interface; no external GP package used.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FIXTURE=ROOT/'test/fixtures/gp_exact_reference.dat'
RNG=np.random.default_rng(105913)

def kernel(x,z,amp,length,tx,tz):
    nx=x.shape[1]
    nz=z.shape[1]
    out=np.empty((nx,nz))
    for i in range(nx):
        for j in range(nz):
            delta=x[:,i]-z[:,j]
            k=amp**2*np.exp(-0.5*np.sum((delta/length)**2))
            a,b=tx[i],tz[j]
            if a and b:
                g=-delta[a-1]*delta[b-1]/(length[a-1]**2*length[b-1]**2)
                if a==b:g+=1/length[a-1]**2
                k*=g
            elif a:
                k*=-delta[a-1]/length[a-1]**2
            elif b:
                k*=delta[b-1]/length[b-1]**2
            out[i,j]=k
    return out

def one_line(f,v):
    f.write(' '.join(f'{p:.17e}' for p in np.asarray(v).ravel())+'\n')

with FIXTURE.open('w') as f:
    cases=65
    f.write(f'{cases}\n')
    for ic in range(cases):
        if ic==0:
            ndim,n,nq=1,1,1
            x=np.zeros((1,1)); z=np.zeros((1,1)); y=np.array([3.])
            amp=2.;length=np.array([.7]); types=np.array([0]); qtypes=np.array([0]);noise=np.array([[1.]])
            future_noise=np.array([[.5]])
        else:
            ndim=1+ic%3;n=3+ic%7;nq=2+ic%4
            x=RNG.uniform(-1.7,1.7,(ndim,n));z=RNG.uniform(-2.,2.,(ndim,nq))
            y=RNG.normal(0,1,n)
            amp=np.exp(RNG.uniform(-.4,.5));length=np.exp(RNG.uniform(-.6,.6,ndim))
            types=RNG.integers(0,ndim+1,n)
            qtypes=RNG.integers(0,ndim+1,nq)
            # Some entirely value-only cases.
            if ic%4==0:types[:]=0;qtypes[:]=0
            r=RNG.normal(0,.06,(n,2))
            noise=r@r.T+np.diag(RNG.uniform(.03,.15,n))
            q=RNG.normal(0,.03,(nq,2))
            future_noise=q@q.T+np.diag(RNG.uniform(.005,.06,nq))
        sigma=kernel(x,x,amp,length,types,types)+noise
        alpha=np.linalg.solve(sigma,y)
        loglike=-.5*(y@alpha+np.linalg.slogdet(sigma)[1]+n*np.log(2*np.pi))
        cross=kernel(x,z,amp,length,types,qtypes)
        mean=cross.T@alpha
        latent=kernel(z,z,amp,length,qtypes,qtypes)-cross.T@np.linalg.solve(sigma,cross)
        latent=(latent+latent.T)/2
        observation=latent+future_noise
        f.write(f'{ndim} {n} {nq}\n')
        f.write(f'{amp:.17e}\n')
        one_line(f,length)
        for i in range(n):
            f.write(f"{y[i]:.17e} {types[i]:d} " + " ".join(f"{u:.17e}" for u in x[:,i]) + "\n")
        for i in range(nq):
            f.write(f"{qtypes[i]:d} " + " ".join(f"{u:.17e}" for u in z[:,i]) + "\n")
        for i in range(n):one_line(f,noise[i,:])
        for i in range(nq):one_line(f,future_noise[i,:])
        one_line(f,[loglike]);one_line(f,mean)
        for i in range(nq):one_line(f,latent[i,:])
        for i in range(nq):one_line(f,observation[i,:])
print('Wrote',FIXTURE, 'cases=',cases)
