#!/usr/bin/env python3
"""Independent SciPy quadrature / explicit deleted-observation benchmarks."""
from pathlib import Path
import numpy as np
from scipy import special, integrate, optimize
from statsmodels.sandbox.nonparametric.densityorthopoly import (
    DensityOrthoPoly, FPoly, F2Poly, ChebyTPoly, HPoly, polyvander)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'test/fixtures/density_orthopoly_reference.dat'
RNG = np.random.default_rng(73524)
PI = np.pi
BASES = ['fourier', 'fourier2', 'legendre', 'chebyshev', 'hermite']
DOMAINS = [(0.,1.), (0.,PI), (-1.,1.), (-1.,1.), (-6.,6.)]
PADDING = [0.,0.,0.,.01,.5]
UPSTREAM = [FPoly,F2Poly,None,ChebyTPoly,HPoly]
DATA = [
    (RNG.beta(2,5,37), (-.2,1.4)),
    (np.r_[RNG.normal(-1,.24,21),RNG.normal(1,.18,12)], None),
    (np.r_[np.repeat(-.7,15),np.repeat(.8,12)], (-1.3,1.7)),
    (np.repeat(.3,12), (-1.,2.)),
    (RNG.uniform(-3,4,41), None),
    (100+2.7*RNG.exponential(.7,29), (98.,113.)),
]

def vander(t,m,kind):
    t=np.atleast_1d(t).astype(float)[:,None]; k=np.arange(m)[None,:]
    if kind==0 or kind==1:
        out=np.cos(k*t*(PI if kind==0 else 1.))*np.sqrt(2.)
        out[:,0]=1.
        return out/(1. if kind==0 else np.sqrt(PI))
    if kind==2:
        return np.sqrt((2*k+1)/2)*special.eval_legendre(k,t)
    if kind==3:
        out=special.eval_chebyt(k,t)*np.sqrt(2.)
        out[:,0]=1.
        return out/(np.sqrt(PI)*((1-t)*(1+t))**.25)
    return special.eval_hermite(k,t)*np.exp(-.5*(k*np.log(2)+special.gammaln(k+1)+.5*np.log(PI)+t*t))

def bounds(x,lim,kind):
    if lim is not None: return np.array(lim)
    lo,hi=x.min(),x.max(); pad=PADDING[kind]*(hi-lo)
    return np.array([lo-pad,hi+pad])

def transform(x,lim,kind):
    a,b=DOMAINS[kind]
    return a+(b-a)*(x-lim[0])/(lim[1]-lim[0])

def masses(c,kind):
    # In Chebyshev coordinates integrate the transformed function in theta;
    # independent adaptive QUADPACK, with root breakpoints for the positive part.
    a,b=DOMAINS[kind]
    if kind==3:
        a,b=0.,PI
        def f(t):
            k=np.arange(len(c)); v=np.sqrt(2/PI)*np.cos(k*t); v[0]=1/np.sqrt(PI)
            return np.dot(c,v)*np.sqrt(max(0.,np.sin(t)))
        grid=np.linspace(a,b,2001); vv=np.cos(grid[:,None]*np.arange(len(c)))*np.sqrt(2/PI)
        vv[:,0]=1/np.sqrt(PI); y=(vv@c)*np.sqrt(np.maximum(0.,np.sin(grid)))
    else:
        def f(t): return float(vander(t,len(c),kind)[0]@c)
        grid=np.linspace(a,b,2001); y=vander(grid,len(c),kind)@c
    changes=np.flatnonzero(y[:-1]*y[1:]<0)
    roots=[optimize.brentq(f,grid[i],grid[i+1],xtol=1e-14) for i in changes]
    raw=integrate.quad(f,a,b,epsabs=2e-11,epsrel=2e-11,limit=500)[0]
    pos=integrate.quad(lambda t:max(0.,f(t)),a,b,points=roots,
                       epsabs=2e-11,epsrel=2e-11,limit=500)[0]
    return raw,pos

def references(x,lim,kind,m):
    a,b=DOMAINS[kind]; jac=(b-a)/(lim[1]-lim[0]); v=vander(transform(x,lim,kind),m,kind)
    c=v.mean(axis=0)
    # Explicit leave-one-out refits by deleting each row of the basis matrix.
    deleted=np.stack([np.delete(v,i,axis=0).mean(axis=0) for i in range(len(v))])
    loo=np.cumsum(v*deleted,axis=1).mean(axis=0)
    if kind==4:
        # High-order Gauss-Legendre rule for the finite-domain squared norms.
        t,w=special.roots_legendre(256)
        vv=vander(6*t,m,kind)
        norms=6*(w@np.cumsum(vv*c,axis=1)**2)
    else:
        norms=np.cumsum(c*c)
    return c,jac*(norms-2*loo)

def evaluate(q,c,lim,kind,clip,normalize,raw,pos):
    a,b=DOMAINS[kind]; jac=(b-a)/(lim[1]-lim[0]); y=np.zeros_like(q)
    mask=(q>=lim[0])&(q<=lim[1])
    t=transform(q[mask],lim,kind)
    if kind==3:
        mask=mask & (q>lim[0]) & (q<lim[1]); t=transform(q[mask],lim,kind)
    z=vander(t,len(c),kind)@c
    if clip: z=np.maximum(0.,z)
    y[mask]=z*jac/( (pos if clip else raw) if normalize else 1.)
    return y

def line(out,x):
    print(' '.join(f'{float(z):.17e}' for z in np.atleast_1d(x)),file=out)

fixed=[]; selected=[]; direct=0; deletions=0
for kind in range(5):
    for idx,(x,lim0) in enumerate(DATA):
        lim=bounds(x,lim0,kind)
        q=np.r_[lim[0]-.1*(lim[1]-lim[0]),lim[0],np.linspace(lim[0],lim[1],43)[1:-1],lim[1],lim[1]+.1*(lim[1]-lim[0])]
        cfull,scores=references(x,lim,kind,40)
        deletions+=len(x)
        for m in (1,3,8,15,30,40):
            c=cfull[:m]; raw,pos=masses(c,kind)
            assert raw>0 and pos>0,(kind,idx,m,raw,pos)
            if UPSTREAM[kind] is not None and lim0 is None and m<=15:
                # Upstream default limits, but FPoly lacks offsetfactor;
                # initialize it explicitly. Compare signed normalized interior PDF.
                dop=DensityOrthoPoly(); dop.offsetfac=PADDING[kind]
                dop.fit(x,UPSTREAM[kind],order=m)
                np.testing.assert_allclose(dop.coeffs,c,rtol=1e-8,atol=1e-10)
                qint=q[2:-2]
                np.testing.assert_allclose(dop.evaluate(qint),evaluate(qint,c,lim,kind,False,True,raw,pos),rtol=2e-7,atol=2e-8)
                direct+=1
            for clip,norm in [(0,0),(0,1),(1,0),(1,1)]:
                # Also benchmark evaluating a truncated prefix with its own correction.
                mt=max(1,m//2); ct=c[:mt]; rt,pt=masses(ct,kind) if (clip,norm)==(0,0) else prefix_mass
                prefix_mass=(rt,pt)
                mass=pos if clip else raw
                factor=1/mass if norm else 1.
                fixed.append((kind,idx,m,clip,norm,len(x),len(q),int(lim0 is not None),mt,
                              x,lim,q,c,[raw,mass,factor,mass*factor,scores[m-1]],
                              evaluate(q,c,lim,kind,clip,norm,raw,pos),
                              evaluate(q,ct,lim,kind,clip,norm,rt,pt)))
        for lo,hi in [(1,15),(3,30),(8,40)]:
            best=lo+np.argmin(scores[lo-1:hi]); c=cfull[:best]; raw,pos=masses(c,kind)
            for clip in (0,1):
                selected.append((kind,idx,lo,hi,clip,len(x),len(q),int(lim0 is not None),best,
                                 x,lim,q,scores[lo-1:hi],c,evaluate(q,c,lim,kind,clip,True,raw,pos)))
with OUT.open('w') as out:
    print(len(fixed),len(selected),file=out)
    for item in fixed:
        print(*item[:9],file=out)
        for arr in item[9:]: line(out,arr)
    for item in selected:
        print(*item[:9],file=out)
        for arr in item[9:]: line(out,arr)
print(f'{len(fixed)} fixed fits, {len(selected)} order selections, {deletions} explicit deleted-row coefficient refits, {direct} direct statsmodels comparisons')
