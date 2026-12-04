#!/usr/bin/env python3
"""Independent dense reference for pairwise and joint-lag MDD matrices."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'lagged_mddm_reference.dat'
rng = np.random.default_rng(332)


def matrix(x, y):
    x = x.astype(np.longdouble)
    r = y.astype(np.longdouble)
    r = r - r[0]
    r = r - r.mean(axis=0)
    d = np.sqrt(np.sum((x[:, None, :] - x[None, :, :])**2, axis=2))
    a = -(r.T @ d @ r) / len(r)**2
    return np.asarray((a+a.T)/2, dtype=float)


def reference(y, k, joint):
    n = len(y)
    if joint:
        x = np.concatenate([y[k-j:n-j] for j in range(1, k+1)], axis=1)
        terms = np.array([matrix(x, y[k:])])
    else:
        terms = np.array([matrix(y[:-j], y[j:]) for j in range(1, k+1)])
    a = terms.sum(axis=0)
    eig = np.maximum(0, np.linalg.eigvalsh(a)[::-1])
    rank = np.count_nonzero(eig > 64*np.finfo(float).eps*y.shape[1]*eig[0])
    return terms, a, eig, rank


def line(f, values):
    f.write(' '.join(f'{x:.17e}' for x in np.asarray(values).ravel(order='F'))+'\n')


cases = []
for i in range(64):
    n = int(rng.integers(4, 86))
    p = 1 + i % 6
    k = n-2 if i%13 == 0 else int(rng.integers(1, min(n-2, 7)+1))
    y = rng.normal(size=(n,p))
    if i%8 == 0:
        y = np.round(y)
    elif i%8 == 1:
        y = y[:, :1] * np.arange(1, p+1)
    elif i%8 == 2:
        y[:] = 7
    elif i%8 == 3:
        y = np.round(y*256)/256 + 2.0**35
    elif i%8 == 4:
        y[:, -1] = 0
    elif i%8 == 5:
        y *= np.geomspace(1, 0.01, p)
    elif i%8 == 6:
        for t in range(1, n):
            y[t] += 0.6*y[t-1]
    for joint in (False, True):
        ex = [-250, -100, 0, 100, 250][(i+int(joint))%5]
        nc = (i+int(joint))%(p+1)
        cases.append((y,k,joint,ex,nc))
for y in [np.array([[0.],[1.],[0.]]), np.array([[1.,-2.],[0.,0.],[3.,6.]])]:
    for joint in (False, True):
        cases.append((y,1,joint,0,y.shape[1]))
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for y,k,joint,ex,nc in cases:
        terms,a,eig,rank = reference(y,k,joint)
        f.write(f'{len(y)} {y.shape[1]} {k} {int(joint)} {ex} {nc} {rank}\n')
        line(f,y)
        line(f,terms.transpose(1,2,0))
        line(f,a)
        line(f,eig)
print(f'{len(cases)} reference cases: {OUT}')
