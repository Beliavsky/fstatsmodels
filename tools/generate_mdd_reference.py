#!/usr/bin/env python3
"""Independent dense centered-matrix references, with long-double scaling."""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(33000)
MOD = 2147483647
EPS = np.finfo(float).eps


def centered(x, u=False):
    n = len(x)
    r = x.sum(axis=1)
    if u:
        a = x - (r[:, None] + r[None, :])/(n-2) + r.sum()/((n-1)*(n-2))
        np.fill_diagonal(a, 0)
        return a
    # Independent projection-matrix calculation.
    h = np.eye(n, dtype=x.dtype) - np.ones((n,n), dtype=x.dtype)/n
    return h @ x @ h


def reference(x, y, b, seed, method):
    n = len(y)
    xx = x.astype(np.longdouble)-x[0].astype(np.longdouble)
    yy = y.astype(np.longdouble)-np.longdouble(y[0])
    sx = np.max(np.abs(xx)) or np.longdouble(1)
    sy = np.max(np.abs(yy)) or np.longdouble(1)
    xx /= sx
    yy /= sy
    a = np.sqrt(np.sum((xx[:,None,:]-xx[None,:,:])**2,axis=2))
    d = (yy[:,None]-yy[None,:])**2/2
    ad, bd = centered(a), centered(d)
    m = max(0, np.mean(ad*bd))
    vx, vy = np.sqrt(np.mean(ad*ad)), np.sqrt(np.mean(bd*bd))
    c = m/vx/vy if vx and vy else 0
    # Physical units may be too large for binary64. NaN matches the API.
    def phys(v):
        return float(v) if abs(v) <= np.finfo(float).max else float('nan')
    ms = sx*sy*sy
    base = [phys(m*ms),phys(np.sqrt(m*ms)),float(c),float(np.sqrt(c)),phys(vx*sx),phys(vy*sy*sy)]
    u, uc, nondeg = float('nan'), float('nan'), False
    obs, prob, se = float('nan'),float('nan'),float('nan')
    draws = []
    if n >= 4:
        au, bu = centered(a,True), centered(d,True)
        den = n*(n-3)
        v1, v2 = np.sqrt(np.sum(au*au)/den), np.sqrt(np.sum(bu*bu)/den)
        u = phys(np.sum(au*bu)/den*ms)
        nondeg = bool(v1 > 64*EPS*vx and v2 > 64*EPS*vy)
        uc = float(np.sum(au*bu)/den/v1/v2) if nondeg else 0
        if nondeg:
            obs = n*uc
            state = seed
            def uniform():
                nonlocal state
                state = (16807*state) % MOD
                return state/MOD
            for _ in range(b):
                if method == 4:
                    perm = np.arange(n)
                    for i in range(n-1,0,-1):
                        j = int(uniform()*(i+1))
                        perm[i],perm[j] = perm[j],perm[i]
                    draw = np.sum(au*bu[np.ix_(perm,perm)])
                else:
                    if method == 1:
                        w = np.array([-1 if uniform()<0.5 else 1 for _ in range(n)])
                    elif method == 2:
                        s5 = math.sqrt(5)
                        w = np.array([(1-s5)/2 if uniform()<(s5+1)/(2*s5) else (1+s5)/2 for _ in range(n)])
                    else:
                        w = np.array([math.sqrt(-2*math.log(uniform()))*math.cos(2*math.pi*uniform()) for _ in range(n)])
                    draw = w @ (au*bu) @ w
                draws.append(float(draw/den/v1/v2*n))
            if b:
                ds = np.array(draws)
                tol = 256*EPS*np.maximum(1,np.maximum(abs(ds),abs(obs)))
                prob = (1+np.count_nonzero(ds>=obs-tol))/(b+1)
                se = np.sqrt(prob*(1-prob)/(b+1))
    over = any(math.isnan(v) for v in base) or (n >= 4 and math.isnan(u))
    return [int(n>=4),int(nondeg),int(over)], base+[u,uc,obs,prob,se],draws


def main():
    cases=[]
    for i in range(128):
        n = [4,5,8,13,25,61,97,151][i%8]
        p = [1,2,3,7][(i//4)%4]
        x = RNG.normal(size=(n,p))
        if i%6==0: x = np.round(x)
        y = RNG.normal(size=n)
        if i%3==0: y += x[:,0]**2
        if i%3==1: y *= 0.2+abs(x[:,0])
        if i%7==0: y=np.round(y)
        if i%11==0: x[:, -1]=1.0 if p>1 else x[:, -1]
        method = 1+(i//8)%4
        cases.append((x,y,[0,9,31,63][i%4],1+i*1237,method))
    for i,(xs,ys) in enumerate([(1e150,1e-60),(1e-150,1e60),(1e300,1e-140),
             (1e-300,1e140),(1e150,1e150),(1e-150,1e-150),(1e-300,1e-10),
             (1e308,1e-154),(1e-310,1e145),(1e-320,1e150),(1e-100,1e155),
             (1e-200,1e-100),(1e200,1e-100)]):
        x = RNG.uniform(-1,1,size=(17,3))*xs
        y = RNG.uniform(-1,1,size=17)*ys
        cases.append((x,y,17,7531,i%4+1))
    x = np.column_stack([1e300+1e285*RNG.normal(size=26),RNG.normal(size=26)*1e285,np.full(26,1e308)])
    y=1e150+RNG.normal(size=26)*1e135
    cases.append((x,y,31,9831,3))
    x=np.column_stack([np.full(24,1e308),RNG.normal(size=24)*1e-100])
    cases.append((x,RNG.normal(size=24),31,13521,4))
    for n in [2,3,4,11]:
        x=np.arange(n,dtype=float)[:,None]
        y=np.arange(n,dtype=float)**2
        cases += [(x,y,0,12,1),(x,np.ones(n),0,21,2),(np.ones_like(x),y,0,121,3)]
    cases += [(np.array([0,0,0,1.])[:,None],np.arange(4.),9,45,1),
              (np.arange(4.)[:,None],np.array([0,0,0,1.]),9,45,4)]
    path=ROOT/'test/fixtures/mdd_reference.dat'
    with path.open('w') as f:
        def line(vals): f.write(' '.join(f'{v:.17g}' for v in vals)+'\n')
        f.write(f'{len(cases)}\n')
        for x,y,b,seed,method in cases:
            n,p=x.shape
            flags,vals,draws=reference(x,y,b,seed,method)
            line([n,p,b,seed,method,*flags])
            line(x.ravel(order='F'));line(y);line(vals)
            if draws: line(draws)
    print(f'{len(cases)} independent reference datasets -> {path}')

if __name__=='__main__': main()
