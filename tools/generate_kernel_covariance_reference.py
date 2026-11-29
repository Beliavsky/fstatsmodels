#!/usr/bin/env python3
"""Pair-enumerated reference for grouped kernel covariance; statsmodels cross-check."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import logsumexp
from statsmodels.stats.correlation_tools import kernel_covariance

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(245)


def put(out, *xs):
    out.write(' '.join(f'{float(x):.17e}' if isinstance(x, (float, np.floating))
                       else str(int(x)) for x in xs) + '\n')


def reference(z, loc, group, x, y, bw, product, threshold):
    # Independently enumerate all within-group pairs (quadratic in group size).
    def lw(q):
        z = -.5*((q-loc)/bw)**2
        return z.sum(axis=1) if product else logsumexp(z, axis=1)
    lx, ly = lw(x), lw(y)
    pair_logs, first, second, group_logs = [], [], [], []
    for label in np.unique(group):
        ii = np.flatnonzero(group == label)
        i, j = np.repeat(ii, len(ii)), np.tile(ii, len(ii))
        v = lx[i]+ly[j]
        pair_logs.extend(v)
        first.extend(i)
        second.extend(j)
        group_logs.append(logsumexp(v))
    total = logsumexp(pair_logs)
    log_mass = total - 2*np.log(bw).sum()
    gw = np.exp(group_logs-total)
    ess = 1/np.sum(gw**2)
    if threshold > 0 and log_mass < np.log(threshold):
        return 2, log_mass, ess, np.count_nonzero(gw), np.full((z.shape[1], z.shape[1]), np.nan)
    w = np.exp(pair_logs-total)
    c = np.einsum('i,ij,ik->jk', w, z[first], z[second])
    return 0, log_mass, ess, np.count_nonzero(gw), c


cases = 96
queries = direct = 0
max_direct = 0.
path = ROOT/'test'/'fixtures'/'kernel_covariance_reference.txt'
with path.open('w') as out:
    put(out, cases)
    for k in range(cases):
        d = 1+k%4
        p = 1+(k//4)%5  # response and location dimensions intentionally differ
        n = int(rng.integers(12, 66))
        ng = min(n, 1+k%11)
        if k%13 == 0:
            ng = n
        group = rng.choice(np.arange(ng)*271-1701, n)
        group[:ng] = np.arange(ng)*271-1701
        rng.shuffle(group)
        loc = rng.normal(size=(n,d))*np.geomspace(.3,5,d)+rng.uniform(-3,3,d)
        z = rng.normal(size=(n,p)) + .3*loc[:,[0]]
        # Some repeated coordinates, constant response columns and constant coordinates.
        if k%8 == 0:
            loc[:(4*n)//5,0] = 1.
        if k%7 == 0:
            z[:,0] = 0.
        mode = k%3  # 0 default, 1 multiplier, 2 explicit
        if mode == 2 and k%4 == 2:
            loc[:,0] = 2.
        factor = float(rng.uniform(.4, 2.8))
        sd = loc.std(axis=0)
        iq = np.diff(np.percentile(loc,[25,75],axis=0),axis=0)[0]/1.349
        fallback = (iq <= 0) & (sd > 0)
        if mode == 2:
            fallback[:] = False
            bw = rng.uniform(.2,2,d)*np.maximum(sd,.5)
        else:
            bw = .9*np.minimum(sd,np.where(fallback,sd,iq))/n**.2
            if mode == 1:
                bw *= factor
        assert np.all(bw > 0)
        product = (k//3)%2
        threshold = 0. if k%4==0 else 1e-10
        # Also test different weight thresholds, not just upstream's.
        if k%11 == 0 and k%4 != 0:
            threshold = .5
        nq = 7
        put(out, n,p,d,ng,mode,product,factor,threshold,nq)
        put(out,*bw)
        put(out,*fallback.astype(int))
        for i in range(n):
            put(out,group[i],*loc[i],*z[i])
        pyfun = None
        if (not product or d == 1) and not fallback.any():
            pybw = None if mode==0 else (factor if mode==1 else bw)
            pyfun = kernel_covariance(z,loc,group,bw=pybw)
        for q in range(nq):
            x,y = rng.normal(size=(2,d))*np.maximum(sd,.5)+loc.mean(axis=0)
            if q==0:
                y = x.copy()
            elif q==1:
                x,y = loc[0].copy(),loc[-1].copy()
            elif q==2:
                x = loc[0].copy(); y = x.copy()
            elif q==4:
                x = loc.mean(axis=0)+100*bw
            elif q==5:
                x = loc.mean(axis=0)-45*bw
                y = loc.mean(axis=0)+45*bw
            elif q==6:
                x,y = loc.mean(axis=0)+3*bw,loc.mean(axis=0)-3*bw
            status, logmass, ess, contrib, c = reference(z,loc,group,x,y,bw,product,threshold)
            queries += 1
            put(out,*x); put(out,*y)
            put(out,status,logmass,ess,contrib)
            if status==0:
                for row in c:
                    put(out,*row)
            if pyfun is not None:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    py = pyfun(x,y)
                if status == 0 and logmass >= np.log(1e-10):
                    assert np.all(np.isfinite(py)), (k,q,logmass)
                    err = np.max(np.abs(py-c)/np.maximum(1,np.abs(c)))
                    assert err<5e-12, (k,q,err)
                    max_direct = max(max_direct,err)
                    direct += 1
                elif status == 2 and logmass < np.log(1e-10):
                    assert np.all(np.isnan(py)), (k,q,logmass)
                    direct += 1
print(f'{cases} datasets, {queries} query pairs, {direct} statsmodels cross-checks; maximum direct scaled error={max_direct:.6e}')
