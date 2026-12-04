#!/usr/bin/env python3
"""Independent dense-matrix reference for fixed-design MDDM norm tests."""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(338)
EPS = np.finfo(float).eps
MOD = 2147483647


def scale_input(data):
    z = data.astype(np.longdouble) - data[0].astype(np.longdouble)
    exponent = int(np.frexp(np.max(np.abs(z)))[1])
    return np.ldexp(z, -exponent), exponent


def reference(x, y, nb, seed, method):
    z, ex = scale_input(x)
    r, ey = scale_input(y)
    n = len(x)
    r -= r.mean(axis=0)
    d = np.sqrt(np.sum((z[:, None, :] - z[None, :, :])**2, axis=2))
    k = -d + d.mean(axis=0)[None, :] + d.mean(axis=1)[:, None] - d.mean()

    def calc(v):
        a = v.T @ k @ v / n**2
        a = np.asarray((a + a.T)/2, dtype=float)
        eig = np.maximum(np.linalg.eigvalsh(a), 0)
        return a, n*np.array([eig.sum(), np.linalg.norm(eig), eig[-1]])

    a, stat = calc(r)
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

    draws = np.array([calc(r*np.array([weight() for _ in range(n)])[:, None])[1]
                      for _ in range(nb)]).reshape(nb, 3)
    tol = 512*EPS*np.maximum(np.abs(draws), np.abs(stat))
    counts = (draws >= stat-tol).sum(axis=0)
    return ex+2*ey, a, stat, counts, draws


def main():
    cases = []
    for i in range(105):
        n = [4, 5, 9, 17, 31, 63, 101][i%7]
        p = [1, 2, 4][i//7%3]
        m = [1, 2, 3, 6, 8][i//21%5]
        x = RNG.normal(size=(n,p))
        if i%5 == 0:
            x = np.round(x)
            if np.all(x == x[0]):
                x[-1,0] += 1
        y = RNG.normal(size=(n,m))
        if i%3 == 0:
            y[:,0] += x[:,0]**2
        if i%3 == 1:
            y *= .2 + np.abs(x[:,0,None])
        if m > 1 and i%4 == 0:
            y[:,1] = 2*y[:,0]
        if m > 2 and i%7 == 0:
            y[:,2] = 7
        cases.append((x,y,[0,9,19,39][i%4],1003+i*173,1+i%3))
    for i,(xs,ys) in enumerate([(1e150,1e-60),(1e-150,1e60),(1e300,1e-140),
                              (1e-300,1e140),(1e150,1e150),(1e-150,1e-150),
                              (1e308,1e-154),(1e-310,1e145),(1e-320,1e150),
                              (1e200,1e-100),(1e-100,1e200)]):
        for p in [1,3]:
            x = RNG.uniform(-1,1,size=(23,p))*xs
            y = RNG.uniform(-1,1,size=(23,3))*ys
            cases.append((x,y,23,1291+i*101,1+i%3))
    x = np.column_stack([1e300+1e285*RNG.normal(size=29),1e285*RNG.normal(size=29),np.full(29,1e308)])
    y = 1e150+1e135*RNG.normal(size=(29,3))
    cases.append((x,y,31,331,3))
    # Strong dependence isolated in one response; others are pure noise.
    x = np.linspace(-1,1,101)[:,None]
    y = np.column_stack([x[:,0]**2,RNG.normal(size=101)*.1])
    cases.append((x,y,99,338,1))
    path = ROOT/'test/fixtures/mddm_test_reference.dat'
    with path.open('w') as f:
        def line(values):
            f.write(' '.join(f'{v:.17g}' for v in values)+'\n')
        line([len(cases)])
        for x,y,nb,seed,method in cases:
            e,a,s,counts,draws = reference(x,y,nb,seed,method)
            line([len(x),x.shape[1],y.shape[1],nb,seed,method,e])
            line(x.ravel(order='F')); line(y.ravel(order='F'))
            line(a.ravel(order='F')); line(s); line(counts)
            if nb:
                line(draws.ravel())
    print(f'{len(cases)} independent dense reference datasets -> {path}')

if __name__ == '__main__':
    main()
