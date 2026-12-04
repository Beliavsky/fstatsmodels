#!/usr/bin/env python3
"""Independent direct-window numerical reference for the joint variance-ratio tests."""
from pathlib import Path
from math import erfc, expm1, log1p, sqrt, log, pi, cos, sin
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/chow_denning_reference.dat'
MOD = 2147483647

def center(x):
    # Long double for subtraction of large common offsets; use independent
    # mean-centered normalization rather than the Fortran prefix algorithm.
    u = np.asarray(x, dtype=np.longdouble)
    # On Windows NumPy longdouble may have the same exponent range as double.
    if np.max(np.abs(u)) > np.finfo(u.dtype).max/2 and u.min()<0<u.max():
        u = u / np.max(np.abs(u))
    u = u - u[0]
    u = u - u.mean()
    scale = np.max(np.abs(u))
    if scale == 0:
        return None
    return np.asarray(u / scale, dtype=float)

def components(u, lags, robust):
    if u is None:
        return None
    n = len(u)
    s2 = np.sum(u*u)
    v = u*u/s2
    rows = []
    for q in lags:
        windows = sliding_window_view(u, q).sum(axis=1)
        ratio = np.mean(windows**2) / (q*(1-q/n)) / (s2/(n-1))
        if robust:
            variance = sum((2*(q-j)/q)**2*np.sum(v[j:]*v[:-j]) for j in range(1,q))
        else:
            variance = 2*(2*q-1)*(q-1)/(3*q*n)
        if variance <= 0:
            return None
        z = (ratio-1)/sqrt(variance)
        rows.append((ratio,variance,z,erfc(abs(z)/sqrt(2))))
    return np.asarray(rows)

def smm(z, k):
    p = erfc(abs(z)/sqrt(2))
    return 1.0 if p == 1 else -expm1(k*log1p(-p))

def multipliers(n, method, state):
    def uniform():
        nonlocal state
        state = (state*48271) % MOD
        return state/MOD
    if method == 1:
        w = [(-1 if uniform() < .5 else 1) for _ in range(n)]
    elif method == 2:
        lo,hi=(1-sqrt(5))/2,(1+sqrt(5))/2
        w = [lo if uniform() < hi/sqrt(5) else hi for _ in range(n)]
    else:
        w = []
        for _ in range(0,n,2):
            r, theta = sqrt(-2*log(uniform())), 2*pi*uniform()
            w.extend([r*cos(theta),r*sin(theta)])
    return np.asarray(w[:n]),state

def generate(x,lags,robust,b,seed,method):
    u = center(x)
    obs = components(u,lags,robust)
    z = np.abs(obs[:,2]); peak = max(z)
    adj = np.array([smm(t,len(z)) for t in z])
    values = np.column_stack((obs,adj))
    state = seed
    peaks = []; boot = []
    for _ in range(b):
        w,state = multipliers(len(x),method,state)
        fit = components(center(u*w),lags,robust)
        if fit is None:
            peaks.append(-1.)
            continue
        stats = np.abs(fit[:,2]); peaks.append(max(stats)); boot.append(stats)
    count = len(boot)
    if b:
        assert count
        boot = np.asarray(boot)
        threshold=z-64*np.finfo(float).eps*np.maximum(1,z)
        maxima=boot.max(axis=1)
        raw=(1+np.sum(boot>=threshold,axis=0))/(count+1)
        adjusted=(1+np.sum(maxima[:,None]>=threshold,axis=0))/(count+1)
        pboot=(1+np.sum(maxima>=peak-64*np.finfo(float).eps*max(1,peak)))/(count+1)
        values=np.column_stack((values,raw,adjusted))
    else:
        pboot=-1.
        values=np.column_stack((values,np.full((len(z),2),-1.)))
    return count, peak, smm(peak,len(z)), pboot, values, peaks

rng = np.random.default_rng(326)
cases = []
for i in range(72):
    n = int(rng.integers(9,95)); k = int(rng.integers(1,min(n-1,8)))
    lags = rng.choice(np.arange(2,n),k,replace=False)
    x = rng.normal(size=n)*np.exp(rng.normal(0,.6,size=n))
    if i%4==1:
        for j in range(1,n): x[j]+=.6*x[j-1]
    elif i%4==2:
        for j in range(1,n): x[j]-=.6*x[j-1]
    elif i%4==3:
        x *= np.linspace(.2,3,n)
    if i%9==1: x *= 1e-250
    if i%9==2: x *= 1e250
    if i%9==3: x = 1e12+np.round(x*8)*.125
    if i%9==4: x = -7+3*x
    b=0 if i%6==0 else 41+(i%4)*10
    cases.append((x,lags,i%5!=0,b,1+int(rng.integers(MOD-1)),1+i%3))
# Discrete case with degenerate Rademacher draws. Both robust and iid modes.
for robust in [False,True]:
    cases.append((np.array([-1.,1.,-1.,1.]),[2,3],robust,127,326,1))
# Extreme opposing signs require safe centering even if x-x(1) overflows.
cases.append((np.array([-1.6e308,1.6e308,-1e308,8e307,2e307,-4e307]),[2,4],True,49,773,2))
with OUT.open('w') as f:
    def floats(v):
        f.write(' '.join(format(float(a),'.17e') for a in v)+'\n')
    f.write(f'{len(cases)}\n')
    for x,lags,robust,b,seed,method in cases:
        count,peak,p,pboot,rows,peaks=generate(x,lags,robust,b,seed,method)
        f.write(f'{len(x)} {len(lags)} {int(robust)} {b} {seed} {method} {count}\n')
        floats(x)
        f.write(' '.join(str(l) for l in lags)+'\n')
        floats([peak,p,pboot])
        for row in rows: floats(row)
        if b: floats(peaks)
print(f'Wrote {len(cases)} independent reference datasets to {OUT}')
