#!/usr/bin/env python3
"""Independent dense, double-centered distance-matrix reference for MDH tests."""
from pathlib import Path
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(340)
EPS = np.finfo(float).eps
MOD = 2147483647


def scale_input(data):
    z = data.astype(np.longdouble) - data[0].astype(np.longdouble)
    exponent = int(np.frexp(np.max(np.abs(z)))[1])
    return np.ldexp(z, -exponent), exponent


def reference(y, e, lags, first, nb, seed, method):
    # first is one-based; residuals align to the end of the observations.
    n = len(y) - first + 1
    z, ex = scale_input(y[first-lags-1:-1])
    r, ey = scale_input(e[first-1-(len(y)-len(e)):])
    r -= r.mean(axis=0)
    state = seed

    def uniform():
        nonlocal state
        state = state * 16807 % MOD
        return state / MOD

    def weight():
        u = uniform()
        if method == 1:
            return -1 if u < .5 else 1
        if method == 2:
            s5 = math.sqrt(5)
            return (1-s5)/2 if u < (1+s5)/(2*s5) else (1+s5)/2
        return math.sqrt(-2*math.log(u))*math.cos(2*math.pi*uniform())

    w = np.array([[weight() for _ in range(n)] for _ in range(nb)]).reshape(nb,n)
    lag_x = [z[lags-j:lags-j+n] for j in range(1,lags+1)]
    terms = lag_x + [np.concatenate(lag_x,axis=1)]
    matrices, stats, draws = [], [], []
    for x in terms:
        d = np.sqrt(np.sum((x[:,None,:]-x[None,:,:])**2, axis=2))
        k = -d + d.mean(axis=0)[None,:] + d.mean(axis=1)[:,None] - d.mean()

        def calc(v):
            a = v.T @ k @ v / n**2
            a = np.asarray((a+a.T)/2, dtype=float)
            eig = np.maximum(np.linalg.eigvalsh(a),0)
            return a, n*np.array([np.linalg.norm(eig),eig[-1]])

        a, s = calc(r)
        matrices.append(a); stats.append(s)
        draws.append(np.array([calc(r*wb[:,None])[1] for wb in w]).reshape(nb,2))
    weights = (n-np.arange(lags))/(n*np.arange(1,lags+1)**2)
    matrices = np.array(matrices); stats = np.array(stats); draws = np.array(draws)
    aggregate = np.r_[weights@stats[:-1],stats[-1]]
    aggregate_draws = np.concatenate((np.einsum('l,lbi->bi',weights,draws[:-1]),draws[-1]),axis=1)
    counts = (aggregate_draws >= aggregate-512*EPS*np.maximum(abs(aggregate_draws),abs(aggregate))).sum(axis=0)
    lc = (draws[:-1] >= stats[:-1,None,:]-512*EPS*np.maximum(abs(draws[:-1]),abs(stats[:-1,None,:]))).sum(axis=1)
    return ex+2*ey, matrices, stats, weights, aggregate, draws, aggregate_draws, counts, lc


def main():
    cases = []
    for i in range(84):
        n = [7,11,20,39,62,96,120][i%7]
        p = [1,2,4][i//7%3]
        m = [1,2,3,5][i//21%4]
        l = min([1,2,3,5][i%4],(n-2)//2)
        drop = i%3
        first = max(l+1,drop+1)+(i%5==0 and n>12)
        y = RNG.normal(size=(n,p)); e = RNG.normal(size=(n-drop,m))
        if i%5 == 0:
            y = np.round(y)
        if i%3 == 0:
            e[1:,0] += y[drop:-1,0]**2
        if m>1 and i%4==0:
            e[:,1] = -2*e[:,0]
        if m>2 and i%7==0:
            e[:,2] = 5
        cases.append((y,e,l,first,[0,11,21,31][i%4],173*i+1003,1+i%3))
    for i,(xs,ys) in enumerate([(1e150,1e-60),(1e-150,1e60),(1e300,1e-140),
                               (1e-300,1e140),(1e150,1e150),(1e-150,1e-150),
                               (1e308,1e-154),(1e-310,1e145),(1e-320,1e150)]):
        for p in [1,3]:
            y = RNG.uniform(-1,1,size=(23,p))*xs
            e = RNG.uniform(-1,1,size=(21,3))*ys
            cases.append((y,e,3,4,17,1291+i*101,1+i%3))
    y = np.column_stack([1e300+1e285*RNG.normal(size=29),1e285*RNG.normal(size=29),np.full(29,1e308)])
    e = 1e150+1e135*RNG.normal(size=(28,3))
    cases.append((y,e,2,3,31,331,3))
    # All-zero geometry and all-zero centered residuals are valid zero diagnostics.
    cases.append((np.ones((15,2)),RNG.normal(size=(13,2)),2,3,9,340,1))
    cases.append((RNG.normal(size=(15,2)),np.ones((13,2)),2,3,9,341,2))
    path = ROOT/'test/fixtures/lagged_mddm_test_reference.dat'
    with path.open('w') as f:
        def line(values):
            f.write(' '.join(f'{v:.17g}' for v in values)+'\n')
        line([len(cases)])
        for y,e,l,first,nb,seed,method in cases:
            ex,a,s,w,agg,draws,ad,counts,lc = reference(y,e,l,first,nb,seed,method)
            line([len(y),len(e),y.shape[1],e.shape[1],l,first,nb,seed,method,ex])
            line(y.ravel(order='F')); line(e.ravel(order='F'))
            line(w); line(a.transpose(1,2,0).ravel(order='F')); line(s.ravel()); line(agg)
            line(counts); line(lc.ravel())
            if nb:
                line(draws[:-1].transpose(2,0,1).ravel(order='F')); line(ad.ravel())
    print(f'{len(cases)} independent dense reference datasets -> {path}')


if __name__ == '__main__':
    main()
