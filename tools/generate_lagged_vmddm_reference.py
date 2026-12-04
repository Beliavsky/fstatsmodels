#!/usr/bin/env python3
"""Independent dense VMDDM references for pairwise and joint lag conditioning."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(3362020)
CASES = []


def vmdd(x, y):
    n, p = y.shape
    distance = np.sqrt(np.sum((x[:, None, :] - x[None, :, :]) ** 2, axis=2))
    outer = y[:, :, None] * y[:, None, :]
    b = outer - outer.mean(axis=0)
    if np.all(outer == outer[0]):
        b.fill(0)
    a = np.zeros((p, p), dtype=np.longdouble)
    for j in range(p):
        v = b[:, :, j]
        a -= v.T @ (distance @ v) / n**2
    a = (a + a.T) / 2
    bound = distance.max() * np.max(np.abs(b))**2 * p
    if np.max(np.abs(a)) <= 128 * np.finfo(np.longdouble).eps * bound:
        a.fill(0)
    return a, bound


def append(y, lag, joint, center, ex=0, method=0, nc=None, rmax=None, ridge=0.001):
    y = np.asarray(y, dtype=float)
    if y.ndim == 1:
        y = y[:, None]
    n, p = y.shape
    r = y.astype(np.longdouble)
    if center:
        r = r - r[0]
        r -= r.mean(axis=0)
    if joint:
        x = np.concatenate([r[lag-l:n-l] for l in range(1, lag+1)], axis=1)
        a, bound = vmdd(x, r[lag:])
        terms = [a]
    else:
        pairs = [vmdd(r[:-l], r[l:]) for l in range(1, lag+1)]
        terms, bounds = zip(*pairs)
        bound = sum(bounds)
    a = np.asarray(sum(terms), dtype=float)
    eig = np.maximum(np.linalg.eigvalsh(a)[::-1], 0)
    tol = 64 * np.finfo(float).eps * p
    rank = int(np.count_nonzero(eig > tol*eig[0]))
    if rmax is None:
        rmax = max(1, p-1)
    if method == 0:
        if nc is None:
            nc = int(RNG.integers(0, p+1))
    elif method == 1:
        nc = rank
    else:
        delta = ridge if method == 3 else 0.
        if rank == 0 or p == 1:
            nc = rank
        else:
            rel = eig / eig[0]
            candidates = [i for i in range(rmax) if rel[i] > tol]
            nc = 1 + min(candidates, key=lambda i: (rel[i+1]+delta)/(rel[i]+delta))
    # Near-threshold numerical ranks may be sensitive to the eigensolver.
    if eig[0] and np.any((eig/eig[0] > 1e-15) & (eig/eig[0] < 1e-10)):
        if method == 1:
            method, nc = 0, 1
        rank = -1
    CASES.append((y, lag, int(joint), int(center), ex, method, nc, rmax, rank, ridge,
                  a, eig, np.stack(terms, axis=2), bound))


for i in range(168):
    n = int(RNG.integers(5, 75))
    p = [1, 1, 2, 3, 5, 6][i % 6]
    lag = int(RNG.integers(1, min(n-2, 5)+1))
    y = RNG.normal(size=(n, p))
    center = bool((i//3) % 2)
    joint = bool((i//2) % 2)
    mode = (i//6) % 8
    if mode == 1:
        y = np.round(y)
    elif mode == 2:
        y = np.repeat(y[:1], n, axis=0)
    elif mode == 3:
        y = y[:, :1] * np.arange(1, p+1)
    elif mode == 4:
        y = RNG.choice([-1., 1.], size=(n, 1))*np.arange(1, p+1)
        center = False
    elif mode == 5:
        y = np.round(y*8)*2.**-12 + 2.**39
        center = True
    elif mode == 6:
        y = 1. + np.round(y*4)*2.**-24
        center = False
    elif mode == 7:
        y[1:] *= (1. + np.abs(y[:-1, :1]))
    append(y, lag, joint, center, [0, 180, -180, 300, -300][i % 5], i % 4,
           rmax=max(1, p//2) if p > 1 else 1, ridge=[1e-5, .001, .05][i % 3])

# Exact two-point scalar data, both centering conventions and all rank modes.
for method in range(4):
    for center in (False, True):
        append(np.tile([1., 2.], 20), 1, False, center, method=method)
# Rank-one response with nonconstant volatility, pairwise and joint.
for joint in (False, True):
    y = np.tile([1., -2., 3., -1., 2., -3.], 8)
    append(y[:, None]*[1., -2., 3.], 3, joint, False, method=2)


def line(f, arr):
    f.write(' '.join(format(float(v), '.17e') for v in np.ravel(arr, order='F')) + '\n')


path = ROOT/'test/fixtures/lagged_vmddm_reference.dat'
with path.open('w', newline='\n') as f:
    f.write(f'{len(CASES)}\n')
    for y, lag, joint, center, ex, method, nc, rmax, rank, ridge, a, eig, terms, bound in CASES:
        n, p = y.shape
        f.write(f'{n} {p} {lag} {joint} {center} {ex} {method} {nc} {rmax} {rank}\n')
        line(f, [ridge, bound])
        line(f, y)
        line(f, a)
        line(f, eig)
        line(f, terms)
print(f'Wrote {len(CASES)} dense-reference cases to {path}')
