#!/usr/bin/env python3
"""Dense NumPy reference for Park-Shao-Yao partial MDD and seeded tests."""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(33400)
EPS = np.finfo(float).eps
MOD = 2147483647


def normalized(a):
    a = a.astype(np.longdouble)
    a = a-a[0]
    magnitude = np.max(np.abs(a))
    e = int(np.frexp(magnitude)[1]) if magnitude else 0
    return np.ldexp(a, -e), e


def distances(a, squared=False):
    dif = a[:, None, :] - a[None, :, :]
    if squared:
        return np.sum(dif*dif, axis=-1)/2
    return np.hypot.reduce(dif, axis=-1)


def ucenter(a):
    n = len(a)
    rows = a.sum(axis=1)
    b = a - (rows[:, None]+rows[None, :])/(n-2) + rows.sum()/((n-1)*(n-2))
    np.fill_diagonal(b, 0)
    return b


def physical(v,e):
    try:
        return math.ldexp(float(v),e)
    except OverflowError:
        return float('nan')


def reference(x,y,z,nb,seed):
    n = len(x)
    xx, ex = normalized(x)
    yy, ey = normalized(y)
    zz, ez = normalized(z)
    ew = max(ex,ez)
    if not np.any(xx): ew=ez
    if not np.any(zz): ew=ex
    dx = np.ldexp(distances(xx),ex-ew) if np.any(xx) else np.zeros((n,n))
    c0 = distances(zz)
    dz = np.ldexp(c0,ez-ew) if np.any(zz) else np.zeros((n,n))
    b0 = distances(yy,squared=True)
    b,c = ucenter(b0),ucenter(c0)
    d0 = np.hypot(dx,dz)
    d = ucenter(d0)
    den = n*(n-3)
    def inner(a,b): return np.sum(a*b)/den
    def norm(a): return np.sqrt(inner(a,a))
    cn = norm(c)
    cd = cn <= 128*EPS*c0.max()
    beta = 0 if cd else inner(b,c)/inner(c,c)
    r = b-beta*c
    rn, dn = norm(r), norm(d)
    rd = rn <= 128*EPS*max(b0.max(),abs(beta)*c0.max())
    dd = dn <= 128*EPS*d0.max()
    # The dense orthogonalized joint kernel is mathematically equivalent
    # to D, since the residual is orthogonal to C. Rationalize the gap to
    # retain precision when the control distance dominates.
    def gap(a,b,h):
        return a*np.divide(a,h+b,out=np.zeros_like(h),where=h+b>0)
    joint = d if cd else ucenter(gap(dx,dz,d0))
    pm = 0 if rd or dd else inner(r,joint)
    direct = inner(r,d)
    if not (rd or dd):
        assert abs(pm-direct) <= 5e-13*rn*dn, (pm,direct)
    obs_kernel = np.max(np.abs(joint))
    rho = 0 if rd or dd else pm/rn/dn
    # Reference the binary64 scaled representation before restoring units.
    # Extremely disparate distances may produce subrepresentable gaps.
    pm = float(pm)
    rho = 0 if rd or dd else pm/rn/dn
    e = ew+2*ey
    pmb = physical(pm,e)
    bet = physical(beta,2*ey-ez)
    overflow = math.isnan(pmb) or math.isnan(bet)
    draws = []
    pval, se, extreme = float('nan'), float('nan'), 0
    if not (rd or dd) and nb:
        state = seed
        for _ in range(nb):
            order = np.arange(n)
            for i in range(n-1,0,-1):
                state = (16807*state) % MOD
                j = int((state/MOD)*(i+1))
                order[i],order[j] = order[j],order[i]
            a0 = np.hypot(dx[np.ix_(order,order)],dz)
            a = ucenter(a0)
            an = norm(a)
            target = a if cd else ucenter(gap(dx[np.ix_(order,order)],dz,a0))
            v = float(0 if an <= 128*EPS*a0.max() else inner(r,target))
            draws.append(float(v))
            tol = 256*EPS*max(abs(v),abs(pm),rn*max(np.max(np.abs(target)),obs_kernel))
            extreme += int(v >= pm-tol)
        pval = (1+extreme)/(1+nb)
        se = math.sqrt(pval*(1-pval)/(1+nb))
    return (e,int(cd),int(rd),int(dd),int(overflow),extreme), [pmb,rho,pm,bet,beta,cn,rn,dn,pval,se], draws


def datasets():
    for i in range(120):
        n = int(RNG.integers(4,48))
        p,q,m = (int(v) for v in RNG.integers(1,5,size=3))
        x,y,z = (RNG.normal(size=(n,d)) for d in (p,q,m))
        if i%5 == 0: y[:,0] += x[:,0]**2+z[:,0]
        if i%5 == 1: x[:,0] += z[:,0]
        if i%5 == 2: x=np.round(x); z=np.round(z)
        if i%5 == 3: y[:,0] *= 1+abs(z[:,0])
        if i%7 == 0: z[:]=3
        if i%11 == 0: x[:]=0
        if i%13 == 0: y[:]=1
        yield x,y,z,0 if i%6==0 else 7+i%19, 337+i*107
    # Separate predictor and control scales, common physical scales, offsets.
    for i,(ex,ey,ez) in enumerate([(800,800,800),(-800,-800,-800),(800,-400,-800),
                                 (-800,400,800),(500,-200,500),(-500,500,-500),
                                 (800,0,0),(0,-500,800),(-800,0,0),(0,0,-800)]*3):
        n=13+i%12
        x=RNG.normal(size=(n,2)); y=RNG.normal(size=(n,2)); z=RNG.normal(size=(n,3))
        nb = 11
        yield np.ldexp(x,ex),np.ldexp(y,ey),np.ldexp(z,ez),nb, 905+i*179
    for e in [0,600,-600]:
        t=np.arange(12,dtype=float)[:,None]
        x=np.ldexp(1+np.ldexp(t,-40),e)
        z=np.ldexp(-1+np.ldexp(t%5,-35),e)
        y=np.ldexp(2+np.ldexp((t%3)**2,-38),e)
        yield x,y,z,17,223
    # U-centering degeneracy even though observations may be nonconstant.
    for n in [4,5,8,19]:
        t=np.arange(n,dtype=float)[:,None]
        binary=(t%2).astype(float)
        singleton=(t==0).astype(float)
        yield t,binary,binary,9,13
        yield t,binary,singleton,9,17
        yield singleton,t,singleton,9,18
        yield t,singleton,binary,9,19
        yield np.zeros_like(t),t,np.zeros_like(t),9,20
    # All ranks of generic arguments in the Fortran API.
    for p in [1,2]:
        for q in [1,2]:
            for m in [1,2]:
                yield RNG.normal(size=(15,p)),RNG.normal(size=(15,q)),RNG.normal(size=(15,m)),29,12345


def main():
    cases=list(datasets())
    path=ROOT/'test'/'fixtures'/'partial_mdd_reference.dat'
    path.parent.mkdir(parents=True,exist_ok=True)
    total=negative=0
    def line(f,a): f.write(' '.join(f'{float(v):.17e}' for v in a)+'\n')
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for x,y,z,nb,seed in cases:
            meta,values,draws=reference(x,y,z,nb,seed)
            f.write(' '.join(map(str,[len(x),x.shape[1],y.shape[1],z.shape[1],nb,seed,*meta]))+'\n')
            for a in (x,y,z): line(f,a.ravel(order='F'))
            line(f,values)
            if draws: line(f,draws)
            total+=len(draws); negative+=values[1]<-1e-12
    print(f'{len(cases)} dense cases, {total} permutation draws, {negative} negative estimates')

if __name__=='__main__': main()
