#!/usr/bin/env python3
"""Independent exhaustive partition enumeration with NumPy SVD least squares."""
from itertools import combinations
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(325)
cases = []
for i in range(80):
    n = int(rng.integers(20, 49))
    p = i % 4 + 1
    h = max(p + 1, n // 7)
    m = min(i % 4 + 1, n // h - 1, 3)
    if i % 11 == 0:
        m = 0
    x = rng.normal(size=(n, p))
    if i % 5 != 0 or p == 1:
        x[:, 0] = 1
    if p > 1 and i % 9 == 0:
        # Some candidate segments are singular, but full-rank partitions exist.
        x[:h + 2, -1] = 0
    beta = rng.normal(size=(p, 3)) * 2.0
    y = np.concatenate([x[a:b] @ beta[:, j] for j, (a, b) in
                        enumerate(zip([0, n//3, 2*n//3], [n//3, 2*n//3, n]))])
    y += rng.normal(scale=0.35 if i % 3 else 1.2, size=n)
    if i % 8 == 1:
        y = x @ beta[:, 0] + rng.normal(size=n)
    if i % 10 == 2:
        x *= np.geomspace(1e-90, 1e90, p)
        y *= 1e120
    if i % 10 == 3:
        x *= np.geomspace(1e90, 1e-90, p)
        y *= 1e-120
    mode = i % 3  # BIC, AIC, fixed count
    cases.append((y, x, h, m, mode, min(i % 4, m)))


def solve(y, x, h, m, mode, fixed):
    n, p = x.shape
    xs = np.max(np.abs(x), axis=0)
    xs[xs == 0] = 1
    ys = np.max(np.abs(y)) or 1
    z, v = x / xs, y / ys
    fits = {}
    for a in range(n-h+1):
        for e in range(a+h, n+1):
            b, _, rank, _ = np.linalg.lstsq(z[a:e], v[a:e], rcond=64*np.finfo(float).eps)
            if rank == p:
                r = v[a:e] - z[a:e] @ b
                fits[a,e] = (float(r @ r), b)
    path = []
    for k in range(m+1):
        sols = []
        for breaks in combinations(range(h, n-h+1), k):
            ends = (0, *breaks, n)
            segs = list(zip(ends[:-1], ends[1:]))
            if all(s in fits for s in segs):
                sols.append((sum(fits[s][0] for s in segs), breaks))
        if not sols:
            path.append(None)
            continue
        sols.sort()
        sse, breaks = sols[0]
        assert len(sols) == 1 or sols[1][0] - sse > 1e-12, 'unexpected tied partition'
        ll = n*(np.log(max(sse/n, np.finfo(float).eps**2))+2*np.log(ys))
        np_ = (k+1)*p+k+1
        path.append((sse*ys*ys, np.log(sse)+2*np.log(ys), ll+2*np_, ll+np.log(n)*np_, breaks))
    if mode == 2:
        selected = fixed
    else:
        selected = min((k for k in range(m+1) if path[k] is not None), key=lambda k: path[k][2+int(mode==0)])
    if path[selected] is None:
        selected = -1
        return path, selected, []
    edges = (0, *path[selected][-1], n)
    params = [(fits[a,e][0]*ys*ys, fits[a,e][1]*ys/xs) for a,e in zip(edges[:-1],edges[1:])]
    return path, selected, params


def fmt(vals):
    return ' '.join(f'{x:.17e}' for x in vals)


def main():
    dest = ROOT/'test/fixtures/multiple_breaks_reference.dat'
    with dest.open('w') as f:
        print(len(cases), file=f)
        for y,x,h,m,mode,fixed in cases:
            n,p = x.shape
            path,selected,params = solve(y,x,h,m,mode,fixed)
            print(n,p,h,m,mode,fixed,selected,file=f)
            for yi,xi in zip(y,x):
                print(fmt([yi,*xi]),file=f)
            for k,fit in enumerate(path):
                print(int(fit is not None), file=f)
                if fit is not None:
                    print(fmt(fit[:4]), *fit[-1], file=f)
            for sse,b in params:
                print(fmt([sse,*b]),file=f)
    print(f'Wrote {len(cases)} cases to {dest}')

if __name__ == '__main__':
    main()
