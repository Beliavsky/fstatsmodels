#!/usr/bin/env python3
"""Independent SVD least-squares refits and dense centered-distance references."""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(341)
EPS = np.finfo(float).eps
MOD = 2147483647


def var_design(y, lags, drop, trend):
    n = len(y)-drop
    t = np.arange(drop+1, len(y)+1, dtype=float)
    cols = [t**j for j in range(trend)]
    cols += [y[drop-j:len(y)-j, k] for j in range(1, lags+1) for k in range(y.shape[1])]
    return np.column_stack(cols) if cols else np.empty((n,0))


def reference(y, design, first, l, b, seed, method, custom=False):
    nfit, k = design.shape
    yfit = y[-nfit:]
    n = len(y)-first+1
    if custom:
        # Callback models a nonlinear function of the fixed predictor.
        design = np.column_stack([np.ones(nfit),np.sin(design[:,0])])
        k = 2
    intercept = any(np.all(col == col[0]) and col[0] != 0 for col in design.T)
    # Fit in moderate units; scale columns separately to avoid conditioning
    # due to units. The SVD rather than the Fortran QR determines the subspace.
    d = design.astype(np.longdouble)
    if intercept:
        d = d-d[0]
        d = np.column_stack([np.ones(nfit),d])
    mag = np.max(abs(d),axis=0,initial=0)
    mag[mag==0]=1
    d = np.asarray(d/mag,dtype=float)
    norm = np.linalg.norm(d,axis=0); norm[norm==0]=1
    d /= norm
    u,s,_ = np.linalg.svd(d,full_matrices=False)
    rank = int(np.sum(s > 64*EPS*max(nfit,k)))
    u = u[:,:rank]
    r = yfit.astype(np.longdouble)
    if intercept: r = r-r[0]
    er = int(np.frexp(np.max(abs(r)))[1])
    r = np.asarray(np.ldexp(r,-er),dtype=float)
    r = r-u@(u.T@r)
    state = seed

    def weight():
        nonlocal state
        state = state*16807 % MOD
        a = state/MOD
        if method==1: return -1. if a<.5 else 1.
        if method==2:
            s5=math.sqrt(5)
            return (1-s5)/2 if a<(s5+1)/(2*s5) else (1+s5)/2
        state = state*16807 % MOD
        return math.sqrt(-2*math.log(a))*math.cos(2*math.pi*state/MOD)

    # Explicitly form the pseudo response and re-fit by SVD projection.
    # Use fitted-value + weighted raw residuals, not recentered residuals.
    response = yfit.astype(np.longdouble)
    if intercept: response -= response[0].copy()
    response = np.asarray(np.ldexp(response,-er),dtype=float)
    fitted = response-r
    v = [r[-n:]]
    for _ in range(b):
        w = np.array([weight() for _ in range(nfit)])[:,None]
        ys = fitted+r*w
        v.append((ys-u@(u.T@ys))[-n:])
    v = np.array(v,dtype=np.longdouble)
    v -= v[:,:1,:].copy()
    ev = int(np.frexp(np.max(abs(v)))[1]); v=np.ldexp(v,-ev)
    v -= v.mean(axis=1,keepdims=True)
    z = y[first-l-1:-1].astype(np.longdouble)
    z -= z[0].copy(); ex = int(np.frexp(np.max(abs(z)))[1]); z=np.ldexp(z,-ex)
    xs=[z[l-j:l-j+n] for j in range(1,l+1)]
    stats=[]; matrices=[]
    for x in xs+[np.concatenate(xs,axis=1)]:
        dist=np.sqrt(np.sum((x[:,None,:]-x[None,:,:])**2,axis=2))
        kernel=-dist+dist.mean(axis=0)[None,:]+dist.mean(axis=1)[:,None]-dist.mean()
        vals=[]
        for vi in v:
            a=np.asarray(vi.T@kernel@vi/n**2,dtype=float)
            eig=np.maximum(np.linalg.eigvalsh((a+a.T)/2),0)
            vals.append(n*np.array([np.linalg.norm(eig),eig[-1]]))
        stats.append(vals); matrices.append(np.asarray(v[0].T@kernel@v[0]/n**2,dtype=float))
    stats=np.array(stats); matrices=np.array(matrices)
    omega=(n-np.arange(l))/(n*np.arange(1,l+1)**2)
    aggregate=np.concatenate((np.einsum('l,lbi->bi',omega,stats[:-1]),stats[-1]),axis=1)
    counts=(aggregate[1:]>=aggregate[0]-512*EPS*np.maximum(abs(aggregate[1:]),abs(aggregate[0]))).sum(axis=0)
    lc=(stats[:-1,1:]>=stats[:-1,:1]-512*EPS*np.maximum(abs(stats[:-1,1:]),abs(stats[:-1,:1]))).sum(axis=1)
    return rank,er,r,ex+2*(er+ev),matrices,stats,omega,aggregate,counts,lc


def main():
    cases=[]
    for i in range(64):
        p=1+i%3; nt=[12,24,37,59,81][i%5]; lags=i%3; trend=(i//3)%4
        drop=lags+(i%4==0); l=min(1+i%4,(nt-drop)//2); first=max(drop+1,l+1)+(i%5==0)
        y=RNG.normal(size=(nt,p))
        if i%4==0: y[1:]+=0.4*y[:-1]
        if i%8==0 and p>1: y[:,1]=y[:,0]*2
        if i%11==0: y=np.round(y)
        if i%7==0: y*=1e150
        if i%13==0: y*=1e-150
        if i%9==0 and trend: y+=np.max(abs(y))*3
        design=var_design(y,lags,drop,trend)
        if design.shape[1]>=nt-drop: continue
        cases.append((y,design,l,first,[0,7,13,19][i%4],1001+17*i,1+i%3,lags,trend,drop,0))
    for i in range(24):
        p=1+i%3; nt=19+i; drop=i%4; l=1+i%3; first=max(drop+1,l+1)+(i%3==0)
        y=RNG.normal(size=(nt,p))
        z=RNG.normal(size=(nt-drop,2)); z[:,1]*=1e100 if i%2==0 else 1e-100
        if i%4==0: z=np.column_stack([np.ones(len(z)),z,z[:,0]*3])
        elif i%4==1: z=np.empty((len(z),0))
        elif i%4==2: z=np.column_stack([z,z[:,0]*2])
        cases.append((y,z,l,first,15,421+i,1+i%3,-1,0,drop,0))
    for i in range(12):
        nt=18+2*i; drop=i%3; p=1+i%2; l=1+i%3; first=max(drop+1,l+1)
        y=RNG.normal(size=(nt,p)); z=RNG.normal(size=(nt-drop,1)); y[drop:]+=np.sin(z)*1.3
        cases.append((y,z,l,first,17,1209+i,1+i%3,-1,0,drop,1))
    path=ROOT/'test/fixtures/mddm_refit_reference.dat'
    with path.open('w') as f:
        def line(x): f.write(' '.join(f'{v:.17g}' for v in x)+'\n')
        line([len(cases)])
        for y,z,l,first,b,sd,method,lags,trend,drop,custom in cases:
            rank,er,r,ex,a,s,w,agg,ct,lc=reference(y,z,first,l,b,sd,method,custom)
            line([len(y),y.shape[1],len(z),z.shape[1],l,first,b,sd,method,lags,trend,drop,custom,rank,er,ex])
            line(y.ravel(order='F'))
            if z.size: line(z.ravel(order='F'))
            line(r.ravel(order='F')); line(w); line(a.transpose(1,2,0).ravel(order='F'))
            line(s[:,0,:].ravel()); line(agg[0]); line(ct); line(lc.ravel())
            if b: line(s[:-1,1:,:].transpose(2,0,1).ravel(order='F')); line(agg[1:].ravel())
    print(len(cases),'independent reference datasets ->',path)

if __name__=='__main__': main()
