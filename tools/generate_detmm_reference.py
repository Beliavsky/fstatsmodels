#!/usr/bin/env python3
"""Dense NumPy and chi-square quadrature references for CovDetMM.
First-stage estimates come from the independent DetS fixture, generated with
SciPy quadrature, Brent root solving and dense matrix calculations.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2
from scipy.special import gammaln
from statsmodels.robust.scale import mad


def efficiency(p, c):
    # Positive integrands, rather than the Fortran moment polynomial.
    df = p + 2
    upper = min(c*c, chi2.ppf(1 - 1e-15, df))
    a = df/2
    lognorm = a*np.log(2) + gammaln(a)
    def density(t): return np.exp((a-1)*np.log(t)-t/2-lognorm)
    moments = [quad(lambda t: (1 - t/c**2)**k * density(t), 0, upper,
                    epsabs=1e-14, epsrel=1e-11)[0] for k in (2, 4)]
    return moments[0]**2 / moments[1]


def tuning(p, eff):
    return brentq(lambda c: efficiency(p, c) - eff, np.sqrt(p), 400., xtol=1e-11)


def distances(x, m, shape, scale):
    a = (x - m)/scale
    return np.sum(a * np.linalg.solve(shape, a.T).T, axis=1)


def rho(v):
    return 1 - (1 - np.minimum(v, 1.))**3


def reference(x, m, shape, scale, c, limit, tol):
    loc = np.median(x, axis=0)
    sc = mad(x)
    gs = np.exp(np.log(sc).mean())
    z = (x - loc)/sc
    m = (m - loc)/sc
    shape = shape/np.outer(sc/gs, sc/gs)
    s = scale/gs
    d = distances(z, m, shape, s)
    initial_loss = rho(d/c**2).mean()
    conv = False
    for i in range(1, limit + 1):
        m0, shape0 = m, shape
        w = (1 - np.minimum(d/c**2, 1.))**2
        m = np.average(z, axis=0, weights=w)
        a = z - m
        shape = (a.T*w) @ a / w.sum()
        shape /= np.exp(np.linalg.slogdet(shape)[1]/z.shape[1])
        d = distances(z, m, shape, s)
        if (np.max(abs(m-m0)) <= tol*max(1., np.max(abs(m0))) and
            np.max(abs(shape-shape0)) <= tol*max(1., np.max(abs(shape0)))):
            conv = True
            break
    return (m*sc+loc, shape*np.outer(sc/gs, sc/gs), shape*s*s*np.outer(sc, sc),
            np.sqrt(d), (1-np.minimum(d/c**2, 1.))**2, initial_loss, rho(d/c**2).mean(), i, int(conv))


def main():
    root = Path(__file__).resolve().parents[1]/'test/data'
    def line(f, a):
        f.write(' '.join(f'{v:.17e}' for v in np.ravel(a, order='F')) + '\n')
    tunings = [(p, eff) for p in (1, 2, 3, 5, 8, 15, 16, 32, 64, 128)
               for eff in (.75, .8, .85, .9, .95, .975, .99, .923, .999999)]
    with (root/'detmm_reference.txt').open('w') as f, (root/'dets_reference.txt').open() as source:
        f.write(f'{len(tunings)}\n')
        for p, eff in tunings:
            f.write(f'{p} {eff:.17e} {tuning(p,eff):.17e}\n')
        nc = int(source.readline()); f.write(f'{nc}\n')
        for k in range(nc):
            n, p, hs, mi, ms, b, tol = map(float, source.readline().split())
            n, p, hs, mi, ms = map(int, (n,p,hs,mi,ms))
            def rd(): return np.fromstring(source.readline(), sep=' ')
            x = rd().reshape(n,p,order='F')
            c_s = rd()[0]; scale = rd()[0]; m = rd(); shape = rd().reshape(p,p,order='F')
            for _ in range(4): rd() # cov, distances, candidate scales, weights
            eff = [.75, .8, .9, .95, .975, .99, .923, .999999][k%8]
            use_custom = k%5 == 0
            c = max(c_s*1.3, np.sqrt(p)*2.4) if use_custom else tuning(p,eff)
            limit = 1 if k%9==0 else (3 if k%7==0 else 100)
            r = reference(x,m,shape,scale,c,limit,tol)
            f.write(f'{n} {p} {hs} {mi} {ms} {limit} {int(use_custom)} {b:.17e} {tol:.17e} {eff:.17e}\n')
            for a in (x,c,efficiency(p,c),scale,*r): line(f,a)
    print(f'Generated {len(tunings)} tuning cases and {nc} MM datasets')


if __name__ == '__main__': main()
