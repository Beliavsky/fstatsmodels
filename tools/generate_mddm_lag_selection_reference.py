#!/usr/bin/env python3
"""Independent brute-force pooled minP reference for cumulative MDDM tests."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/mddm_lag_selection_reference.dat'
rng = np.random.default_rng(342)
EPS = np.finfo(float).eps


def reference(s, d, w, lags, norms):
    # Shape: row (observation, draws...), norm, lag.
    raw = np.concatenate([s[None], d], axis=0)
    vals = np.cumsum(raw * w, axis=2)[:, norms, :][:, :, lags-1]
    # Brute force, deliberately different from the Fortran sorted sweep.
    ranks = (vals[None, :, :, :] >= vals[:, None, :, :] * (1 - 512*EPS)).sum(axis=1)
    minima = ranks.min(axis=(1, 2))
    obs = ranks[0]
    jj, ii = np.unravel_index(np.argmin(obs.T), obs.T.shape)
    adj = (minima[:, None, None] <= obs[None, :, :]).mean(axis=0)
    return vals[0], obs / len(raw), adj, minima[1:] / len(raw), (minima <= minima[0]).mean(), lags[jj], norms[ii]+1


def write(f, x):
    a = np.asarray(x).ravel(order='F')
    f.write(' '.join(f'{v:.17e}' for v in a) + '\n')


with OUT.open('w') as f:
    f.write('144\n')
    for i in range(144):
        k = int(rng.integers(1, 12))
        b = int(rng.integers(1, 140))
        if i % 12 == 0:
            k, b = 1, 1
        mode = i % 3
        norms = np.array([0,1] if mode == 0 else [mode-1])
        lags = np.sort(rng.choice(np.arange(1,k+1), int(rng.integers(1,k+1)), replace=False))
        w = (1 - np.arange(k)/max(4,k)) / np.arange(1,k+1)**2
        v = rng.lognormal(0, 1.5, size=(b+1,2,k))
        if i % 8 == 0:
            v = np.zeros_like(v)
        elif i % 8 == 1:
            v = np.round(v)
        elif i % 8 == 2:
            v = np.ones_like(v) + rng.integers(-5,6,size=v.shape)*EPS
        elif i % 8 == 3:
            v[1:] = v[:1]
        elif i % 8 == 4:
            v[:,1] = v[:,0]
        elif i % 8 == 5:
            v[0] *= 3
        v *= 10.0**([-250,0,250][(i//3)%3])
        s,d=v[0],v[1:]
        a,p,adj,null,g,lag,norm = reference(s,d,w,lags,norms)
        f.write(f'{k} {b} {len(lags)} {mode} {lag} {norm}\n')
        f.write(' '.join(map(str,lags))+'\n')
        write(f,w); write(f,s); write(f,d.transpose(1,2,0))
        write(f,a); write(f,p); write(f,adj); write(f,null); write(f,g)
print('Generated 144 pooled-rank cases:', OUT)
