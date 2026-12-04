#!/usr/bin/env python3
"""Independent dense linear algebra reference for CovDetS core.
Shares the independently implemented deterministic starts with the DetMCD reference.
Uses chi-square quadrature for tuning and Brent root solving for each S-scale.
"""
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from scipy.optimize import brentq
from scipy.integrate import quad
from generate_detmcd_reference import start_indices, moments, distances
from statsmodels.robust.scale import mad


def rho(v):
    v=np.minimum(v,1.)
    return v*(3-v*(3-v))


def tuning(p,b):
    def expectation(c2):
        return chi2.sf(c2,p)+quad(lambda t: rho(t/c2)*chi2.pdf(t,p),0,c2,epsabs=1e-12)[0]
    return np.sqrt(brentq(lambda c2: expectation(c2)-b, .001, 6*p/b,xtol=1e-12))


def solve_scale(d,c,b):
    pos=d[d>0]
    if len(pos)<=len(d)*b: raise np.linalg.LinAlgError('No scale root')
    lo=np.log(pos.min())-1
    hi=np.log(d.max())+np.log(4/b)
    t=brentq(lambda t: rho(d/np.exp(t)).mean()-b,lo,hi,xtol=5e-14)
    return np.exp(t/2)/c


def steps(z,m,shape,c,b,limit,tol):
    d=distances(z,m,shape)
    s=solve_scale(d,c,b)
    conv=False
    for i in range(limit):
        m0,shape0,s0=m,shape,s
        w=(1-np.minimum(d/(c*s)**2,1))**2
        if (w>0).sum()<=z.shape[1]: raise np.linalg.LinAlgError('too few observations')
        m=np.average(z,axis=0,weights=w)
        a=z-m
        shape=(a.T*w)@a/w.sum()
        _,ld=np.linalg.slogdet(shape)
        shape=shape/np.exp(ld/z.shape[1])
        d=distances(z,m,shape)
        s=solve_scale(d,c,b)
        if (abs(s-s0)<=tol*s0 and np.max(abs(m-m0))<=tol*max(1,np.max(abs(m0)))
            and np.max(abs(shape-shape0))<=tol*max(1,np.max(abs(shape0)))):
            conv=True; break
    return m,shape,s,conv


def reference(x,b,hs,mi,ms,tol):
    p=x.shape[1]
    loc=np.median(x,axis=0); sc=mad(x)
    z=(x-loc)/sc; gs=np.exp(np.log(sc).mean())
    c=tuning(p,b)
    starts=start_indices(z,hs)
    fits=[]
    for ini in starts:
        try:
            if ini is None: raise np.linalg.LinAlgError()
            m,cov=moments(z[ini]); _,ld=np.linalg.slogdet(cov)
            fits.append(steps(z,m,cov/np.exp(ld/p),c,b,min(mi,ms),tol))
        except np.linalg.LinAlgError: fits.append(None)
    ss=np.array([f[2] if f is not None else np.inf for f in fits]); k=np.flatnonzero(ss<=ss.min()/(1-1e-12))[0]
    m,shape,s,conv=fits[k]
    if ms<mi and not conv: m,shape,s,conv=steps(z,m,shape,c,b,mi,tol)
    d=distances(z,m,shape)/s**2
    return c,s*gs,m*sc+loc,shape*np.outer(sc/gs,sc/gs),shape*s*s*np.outer(sc,sc),np.sqrt(d),np.where(np.isfinite(ss),ss*gs,1e300),(1-np.minimum(d/c**2,1))**2


def main():
    rng=np.random.default_rng(9721)
    path=Path(__file__).resolve().parents[1]/'test/data/dets_reference.txt'
    cases=[]
    for k in range(54):
        p=[1,2,3,4,6,8][k%6]; n=55+k%23
        x=rng.standard_normal((n,p))@(np.eye(p)+.2*rng.normal(size=(p,p)))+rng.normal(size=p)
        if k%3!=0: x[:n//7]+=rng.normal(7,4,size=(n//7,p))
        if k%5==0: x*=np.geomspace(.01,100,p)
        if k%11==0: x*=1e100
        if k%13==0: x*=1e-100
        b=[.5,.35,.2][(k//6)%3]; hs=max(n//2+1,p+1) if k%4 else int(.7*n)
        mi=100 if k%7 else 2; ms=5 if k%7 else 2
        cases.append((x,b,hs,mi,ms,1e-7))
    def line(f,a): f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for x,b,hs,mi,ms,tol in cases:
            n,p=x.shape
            r=reference(x,b,hs,mi,ms,tol)
            f.write(f'{n} {p} {hs} {mi} {ms} {b:.17e} {tol:.17e}\n'); line(f,x)
            for a in r: line(f,a)
    print('Generated',len(cases),'reference datasets')
if __name__=='__main__': main()
