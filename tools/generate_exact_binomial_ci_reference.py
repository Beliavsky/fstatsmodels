"""Reference for probability-ordered exact binomial confidence intervals.

Enumerate every tie breakpoint with SciPy beta CDFs, independently of the
Fortran search (which skips the region bounded by the observed PMF).
The output describes the closed interval hull, not only the first root found
by statsmodels. SciPy's 1e-7 relative probability-ordering tolerance is used.
"""
from pathlib import Path
import numpy as np
from scipy import special as sp
from scipy.optimize import brentq
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]
TOL = np.log1p(1e-7)


def lower(c, n, alpha):
    if c == 0:
        return 0., 1., 0
    j = np.arange(c, dtype=np.int64)

    def logcomb(k):
        return -np.log(n + 1.) - sp.betaln(k + 1, n - k + 1)

    z = (logcomb(j) - logcomb(c) - TOL) / (c - j)
    p, q = sp.expit(z), sp.expit(-z)
    sf = np.where(p <= .5, sp.betainc(c, n-c+1, p),
                  sp.betaincc(n-c+1, c, q))
    left = np.zeros(c)
    left[1:] = np.where(p[1:] <= .5,
                        sp.betaincc(j[1:], n-j[1:]+1, p[1:]),
                        sp.betainc(n-j[1:]+1, j[1:], q[1:]))
    right = np.where(p <= .5, sp.betaincc(j+1, n-j, p),
                     sp.betainc(n-j, j+1, q))
    right[-1] = 1 - sf[-1]
    hit = np.flatnonzero(sf+right >= alpha)
    assert hit.size
    k = hit[0]
    root = z[k]
    jump = 1
    if sf[k]+left[k] >= alpha:
        def f(t):
            p, q = sp.expit(t), sp.expit(-t)
            s = (sp.betainc(c, n-c+1, p) if p <= .5 else
                 sp.betaincc(n-c+1, c, q))
            l = 0. if k == 0 else (sp.betaincc(k, n-k+1, p) if p <= .5 else
                                  sp.betainc(n-k+1, k, q))
            return s+l-alpha
        root = brentq(f, z[k-1] if k else -max(750, abs(np.log(alpha))+50),
                      root, xtol=1e-13)
        jump = 0
    return sp.expit(root), sp.expit(-root), jump


def main():
    rng = np.random.default_rng(364)
    cases = [(c,n,a) for n in range(1,31) for c in range(n+1)
             for a in (.05,.2,.8,.99)]
    cases += [(int(rng.integers(0,n+1)),n,a)
              for n in (37,50,100,200,500,1000,10000,100000)
              for a in (.01,.05,.1,.5,.95,1e-12,1e-50) for _ in range(3)]
    cases += [(c,n,a) for n in (1,2,10,100,100000) for c in (0,1,n-1,n)
              for a in (.05,1e-20,1e-200,1-1e-12)]
    cases = list(dict.fromkeys(cases))
    target = ROOT/'test'/'fixtures'/'exact_binomial_ci_reference.txt'
    jumps = 0
    with target.open('w') as f:
        for c,n,a in cases:
            l,_,jl = lower(c,n,a)
            _,u,ju = lower(n-c,n,a)
            jumps += jl+ju
            f.write(f'I {c} {n} {a:.17e} {l:.17e} {u:.17e} {jl} {ju}\n')
        rng = np.random.default_rng(364)
        tests = []
        for n in (1,2,3,10,30,100,1000,100000,1000000,100000000):
            for p in (0.,1.,1e-22,1e-8,.001,.01,.2,.5,.67,.99,1-1e-8):
                for c in sorted({0,n,min(n,int(n*p)),min(n,int(n*p)+1),int(rng.integers(n+1))}):
                    tests.append((c,n,p))
        for c,n,p in tests:
            ref = binomtest(c,n,p).pvalue
            f.write(f'P {c} {n} {p:.17e} {ref:.17e} 0.0 0 0\n')
    print(f'{len(cases)} interval cases, {jumps} jump endpoints, {len(tests)} p-value cases')


if __name__ == '__main__':
    main()
