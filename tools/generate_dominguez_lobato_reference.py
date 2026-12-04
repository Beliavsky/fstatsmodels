#!/usr/bin/env python3
"""Independent dense lower-orthant references; no sorting or Fenwick tree.

Only the local multiplier generator is shared with the earlier Python
reference to make exact bootstrap draws reproducible across languages.
"""
from pathlib import Path
import numpy as np
from generate_serial_dependence_reference import weights

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(32900)


def reference(x, p, b, seed, method):
    # Long double avoids overflow and retains the actual input increments.
    r = x[p:].astype(np.longdouble)
    # Shift before mean estimation to avoid loss at large common offsets.
    if np.max(np.abs(r)) > np.finfo(r.dtype).max/2:
        r /= np.max(np.abs(r))
    r -= r[0]
    r /= np.max(np.abs(r))
    r -= r.mean()
    r /= np.sqrt(np.mean(r*r))
    r = r.astype(float)
    m = len(r)
    z = np.column_stack([x[p-j:len(x)-j] for j in range(1, p+1)])
    # Row i contains the exact lower orthant at observed threshold z[i].
    # Use the raw inputs, not transformed or rounded predictors.
    mask = np.all(z[None, :, :] <= z[:, None, :], axis=-1)
    v = weights(m, b, seed, method)*r
    v[1:] -= v[1:].mean(axis=1, keepdims=True)
    sums = v @ mask.T.astype(float)
    cvm = np.mean(sums*sums, axis=1)/m
    ks = np.max(np.abs(sums), axis=1)/np.sqrt(m)
    def pvalue(a):
        tol = 256*np.finfo(float).eps*np.maximum(1, np.maximum(a[0], a[1:]))
        return (1+np.count_nonzero(a[1:] >= a[0]-tol))/(b+1)
    cp, kp = pvalue(cvm), pvalue(ks)
    return [cvm[0], ks[0], cp, kp, np.sqrt(cp*(1-cp)/(b+1)), np.sqrt(kp*(1-kp)/(b+1))], cvm[1:], ks[1:]


def series(n, kind):
    z = RNG.normal(size=n)
    if kind == 1:
        for i in range(1, n):
            z[i] += .7*z[i-1]
    elif kind == 2:
        for i in range(1, n):
            z[i] *= np.sqrt(.4 + .7*z[i-1]**2)
    elif kind == 3:
        for i in range(2, n):
            z[i] += .9*np.sign(z[i-1])*np.sign(z[i-2])
    elif kind == 4:
        z = RNG.integers(-2, 3, size=n).astype(float)
    elif kind == 5:
        z = 1e12 + np.round(8*z)/8
    elif kind == 6:
        z *= 1e-250
    elif kind == 7:
        z *= 1e250
    elif kind == 8:
        z = np.clip(z, -1, 1)*1.7e308
    elif kind == 9:
        z = np.arange(n, dtype=float)
    elif kind == 10:
        z = np.arange(n, 0, -1, dtype=float)
    elif kind == 11:
        z = np.tile([0., 1., 1., -1.], (n+3)//4)[:n]
    return z


def main():
    cases = []
    for i in range(144):
        n = [7, 13, 24, 51, 80, 135, 220, 360][i % 8]
        p = min(n-3, [1, 2, 3, 4, 6, 1, 2, 10][(i//3) % 8])
        b = [0, 17, 31, 63][(i//5) % 4]
        seed = 12345+7919*i
        method = 1+i%3
        x = series(n, (i//2)%12)
        if np.ptp(x[p:]/max(1e-300, np.max(np.abs(x[p:])))) == 0:
            x = RNG.normal(size=n)
        cases.append((x, p, b, seed, method))
    # All lag predictors tied, or only the second coordinate distinguishes
    # thresholds. Include shortest legal aligned samples and exact ties.
    for p in [1, 2, 3, 6]:
        for x in [np.r_[np.ones(p+6), 2.], np.r_[np.zeros(p+1), 1., -1.],
                  np.r_[np.arange(p), [-1., 0., 1.]]]:
            cases.append((x, p, 39, 77+p, 1+p%3))
    # First coordinates span nearly the entire floating-point range, while
    # close small coordinates must retain their order even after scaling.
    x = np.array([1.7e308, 0., 1e-300, -1.7e308, -1e-300, 0., 1.7e308, 1e-300])
    for p in [1, 2, 3]:
        cases.append((x, p, 31, 197, 2))
    def line(f, v):
        f.write(' '.join(str(t) if isinstance(t, (int,np.integer)) else format(float(t), '.17e')
                         for t in np.atleast_1d(v))+'\n')
    path = ROOT/'test/fixtures/dominguez_lobato_reference.dat'
    with path.open('w') as f:
        line(f, len(cases))
        for x,p,b,seed,method in cases:
            vals, cvm, ks = reference(x,p,b,seed,method)
            line(f, [len(x),p,b,seed,method]); line(f,x); line(f,vals)
            if b:
                line(f,cvm); line(f,ks)
    print(f'Wrote {len(cases)} independent dense reference cases to {path}')


if __name__ == '__main__':
    main()
