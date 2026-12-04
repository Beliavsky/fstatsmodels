#!/usr/bin/env python3
"""Independent LinMDD reference: SVD residualization, dense centered distances.

No Fortran code is called. The local random stream is reproduced solely to
compare each resampling draw rather than just empirical p-values.
"""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(339)
EPS = np.finfo(float).eps
MOD = 2147483647


def scaled(data):
    a = data.astype(np.longdouble) - data[0].astype(np.longdouble)
    exponent = int(np.frexp(np.max(np.abs(a)))[1])
    return np.ldexp(a, -exponent), exponent


def distances(a):
    return np.sqrt(np.sum((a[:, None, :] - a[None, :, :])**2, axis=2))


def neg_center(d):
    return -d + d.mean(axis=0)[None, :] + d.mean(axis=1)[:, None] - d.mean()


def reference(x, y, z, nb, seed, method, rtol):
    n = len(x)
    u, ex = scaled(np.column_stack([x, z]))
    r, ey = scaled(y)
    # Use an independent SVD, not the Fortran pivoted MGS. Normalize the
    # columns separately, including when their physical units differ greatly.
    cols = z.astype(np.longdouble) - z[0].astype(np.longdouble)
    cols -= cols.mean(axis=0)
    norms = np.sqrt(np.sum(cols**2, axis=0))
    cols[:, norms != 0] /= norms[norms != 0]
    design = np.column_stack([np.ones(n)/np.sqrt(n), np.asarray(cols, dtype=float)])
    q, singular, _ = np.linalg.svd(design, full_matrices=False)
    rank = (singular > rtol).sum()
    q = q[:, :rank].astype(np.longdouble)

    def residual(v):
        return v - q @ (q.T @ v)

    # Center first, improving numerical behavior with almost collinear controls.
    r -= r.mean(axis=0)
    r = residual(r)
    dx = distances(u[:, :x.shape[1]])
    dz = distances(u[:, x.shape[1]:])
    d = np.sqrt(dx**2 + dz**2)
    kernel = neg_center(d)

    def calc(v, ker=kernel):
        return float(max(0, np.sum(v*(ker @ v))/n))

    stat = calc(r)
    obs_bound = float(np.sum(np.abs(d*(r @ r.T)))/n)
    state = seed

    def uniform():
        nonlocal state
        state = state * 16807 % MOD
        return state / MOD

    def weight():
        u = uniform()
        if method == 1:
            return -1 if u < 0.5 else 1
        if method == 2:
            s = math.sqrt(5)
            return (1-s)/2 if u < (1+s)/(2*s) else (1+s)/2
        return math.sqrt(-2*math.log(u))*math.cos(2*math.pi*uniform())

    draws = []
    bounds = []
    for _ in range(nb):
        if method == 4:
            perm = np.arange(n)
            for i in range(n-1, 0, -1):
                h = int(uniform()*(i+1))
                perm[i], perm[h] = perm[h], perm[i]
            dp = np.sqrt(dx[np.ix_(perm, perm)]**2 + dz**2)
            draws.append(calc(r, neg_center(dp)))
            bounds.append(float(np.sum(np.abs(dp*(r @ r.T)))/n))
        else:
            v = r*np.array([weight() for _ in range(n)])[:, None]
            v = residual(v)
            draws.append(calc(v))
            bounds.append(float(np.sum(np.abs(d*(v @ v.T)))/n))
    draws = np.array(draws)
    tol = EPS*np.maximum(512*np.maximum(np.abs(draws), abs(stat)),
                           128*np.maximum(obs_bound, np.array(bounds)))
    count = (draws >= stat-tol).sum()
    return ex+2*ey, ey, rank, float(np.max(np.sum(q*q, axis=1))), r, stat, count, draws


def main():
    cases = []
    for i in range(112):
        n = [9, 13, 21, 37, 65, 101, 5][i%7]
        p = [1, 2, 4][i//7%3]
        m = [1, 2, 3, 5][i//13%4]
        k = min(n-3, [1, 2, 3, 5][i//5%4])
        z = RNG.normal(size=(n,k))
        x = RNG.normal(size=(n,p)) + z[:,0,None]*0.4
        if i%7 == 0:
            x = np.round(x)
            if np.all(x == x[0]):
                x[-1,0] += 1
        if k > 1 and i%6 == 0:
            z[:,-1] = z[:,0]*2 + 3
        elif i%11 == 0:
            z[:,-1] = 7
        y = z@RNG.normal(size=(k,m)) + RNG.normal(size=(n,m))
        if i%3 == 0:
            y[:,0] += x[:,0]**2
        if i%3 == 1:
            y += RNG.normal(size=(n,m))*np.abs(x[:,0,None])
        if m > 1 and i%4 == 0:
            y[:,1] = 2*y[:,0]
        if m > 2 and i%7 == 0:
            y[:,2] = 7
        cases.append((x,y,z,[0,9,19,39][i%4],1003+i*173,1+(i//4+i)%4,max(n,k)*EPS))
    # Extreme common units; preserve relative X and Z geometry.
    for i,(us,ys) in enumerate([(1e150,1e-60),(1e-150,1e60),(1e300,1e-140),
                              (1e-300,1e140),(1e150,1e150),(1e-150,1e-150),
                              (1e308,1e-154),(1e-310,1e145),(1e-320,1e150),
                              (1e200,1e-100),(1e-100,1e200)]):
        for method in [1+i%3,4]:
            x = RNG.uniform(-.95,.95,size=(23,2))*us
            z = RNG.uniform(-.95,.95,size=(23,3))*us
            y = RNG.uniform(-.95,.95,size=(23,3))*ys
            cases.append((x,y,z,23,1291+i*101,method,23*EPS))
    # Mixed units must not drop a small but informative control column.
    for method in [1,2,3,4]:
        n=31
        z0=RNG.normal(size=(n,3))
        z=z0*np.array([1e180,1e-180,1e20])
        x=RNG.normal(size=(n,2))*1e180
        y=z0@np.array([[1.,2.],[-5.,-4.],[.5,2.]])+RNG.normal(size=(n,2))*.3
        cases.append((x,y,z,23,3301+method,method,n*EPS))
    # Large constant offsets on X, Y and controls, with real variation.
    for method in [1,2,3,4]:
        n=29
        x = np.column_stack([1e300+1e285*RNG.normal(size=n),1e285*RNG.normal(size=n)])
        z = np.column_stack([-1e300+1e285*RNG.normal(size=n),1e285*RNG.normal(size=n),np.full(n,1e308)])
        y = 1e150+1e135*RNG.normal(size=(n,3))
        cases.append((x,y,z,31,337+method,method,n*EPS))
    # Deliberately near collinear controls; explicit rank cutoff, far from threshold.
    n=71
    x=RNG.normal(size=(n,2)); z=RNG.normal(size=(n,2)); z[:,1]=z[:,0]+1e-9*z[:,1]
    y=RNG.normal(size=(n,2))+z[:,0,None]
    cases.append((x,y,z,27,12345,1,1e-6))
    path = ROOT/'test/fixtures/linmdd_reference.dat'
    with path.open('w') as f:
        def line(values):
            f.write(' '.join(f'{v:.17g}' for v in values)+'\n')
        line([len(cases)])
        for x,y,z,nb,seed,method,rtol in cases:
            e,ey,rank,leverage,r,s,count,draws = reference(x,y,z,nb,seed,method,rtol)
            line([len(x),x.shape[1],y.shape[1],z.shape[1],nb,seed,method,e,ey,rank,rtol])
            line(x.ravel(order='F')); line(y.ravel(order='F')); line(z.ravel(order='F'))
            line(r.ravel(order='F')); line([s,leverage,count])
            if nb:
                line(draws)
    print(f'{len(cases)} independent dense reference datasets -> {path}')


if __name__ == '__main__':
    main()
