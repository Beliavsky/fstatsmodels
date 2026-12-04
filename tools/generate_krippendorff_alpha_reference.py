#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Dense coincidence-matrix references for statsmodels' Krippendorff alpha.

Use extended precision where available to avoid squaring overflow/underflow.
The calculation follows the published coincidence-matrix formula independently
of the installed Python statsmodels version.
"""
from pathlib import Path
import numpy as np

LEVELS = ('nominal', 'ordinal', 'interval', 'ratio')


def dense_alpha(data, level):
    data = np.asarray(data, dtype=np.float64)
    if np.isinf(data).any() or (level == 'ratio' and np.any(data < 0)):
        return np.nan
    data = data[(~np.isnan(data)).sum(axis=1) >= 2]
    rows, cols = np.where(~np.isnan(data))
    values, codes = np.unique(data[rows, cols], return_inverse=True)
    if len(values) < 2:
        return np.nan
    counts = np.zeros((len(data), len(values)), dtype=np.longdouble)
    np.add.at(counts, (rows, codes), 1)
    weighted = counts / (counts.sum(axis=1) - 1)[:, None]
    coincidence = counts.T @ weighted - np.diag(weighted.sum(axis=0))
    margin = counts.sum(axis=0)
    total = margin.sum()
    values = values.astype(np.longdouble)
    if level == 'nominal':
        delta = values[:, None] != values[None, :]
    elif level == 'ordinal':
        # Direct summation, independent of the port's midpoint transformation.
        delta = np.zeros((len(values), len(values)), dtype=np.longdouble)
        for i in range(len(values)):
            for j in range(i+1, len(values)):
                delta[i, j] = delta[j, i] = (margin[i:j+1].sum() - (margin[i]+margin[j])/2)**2
    elif level == 'interval':
        delta = (values[:, None] - values[None, :])**2
    else:
        den = values[:, None] + values[None, :]
        delta = np.divide(values[:, None]-values[None, :], den,
                          out=np.zeros_like(den), where=den != 0)**2
    expected = np.sum(margin[:, None] * margin[None, :] * delta)
    if expected == 0:
        return np.nan
    return float(1 - (total-1)*np.sum(coincidence * delta)/expected)


def datasets():
    rng = np.random.default_rng(123456789)
    nan = np.nan
    yield np.array([[1,1,nan,1],[2,2,3,2],[3,3,3,3],[3,3,3,3],
                    [2,2,2,2],[1,2,3,4],[4,4,4,4],[1,1,2,1],
                    [2,2,2,2],[nan,5,5,5],[nan,nan,1,1],[nan,3,nan,nan]])
    a = np.array([[1,1,2],[2,2,2],[3,3,1],[1,2,1],[3,3,3],[2,2,3]])
    yield a
    yield a.T
    for a in [[[1,1],[2,2]], [[1,2],[2,1]], [[1,1],[1,1]], [[nan,1],[2,nan]],
              [[0,0],[nan,0],[0,nan]], [[0,1]], [[0,0],[0,1]], [[0,1],[nan,999]],
              [[1,2],[nan,-9]], [[1,2],[nan,np.inf]], [[1,np.inf]], [[nan,nan]],
              [[-0.,0.],[0.,1.]], [[1,2,3,4]], [[1,1,1],[0,1,1],[2,nan,2]],
              [[1e308, 1.5e308], [0., 1e308]], [[-1.7e308,1.7e308],[1e308,-1e308]],
              [[1e-300,2e-300],[0.,3e-300]], [[1e-320, 2e-320],[0.,3e-320]],
              [[0.,1e-300],[0.,1e300]], [[1e308, np.nextafter(1e308,np.inf)],
               [np.nextafter(1e308,0.),1e308]], [[1e-308,np.nextafter(1e-308,np.inf)],
               [np.nextafter(1e-308,0.),1e-308]], [[-1,2],[-2,1]]]:
        yield np.array(a, dtype=float)
    for i in range(180):
        n, r = int(rng.integers(1, 45)), int(rng.integers(2, 12))
        k = int(rng.integers(2, 14))
        if i % 5 == 0:
            a = rng.integers(0, k, size=(n,r)).astype(float)
            a = (a * 17 + 3)**2
        elif i % 5 == 1:
            a = rng.random((n,r)) * 4
        elif i % 5 == 2:
            a = rng.normal(size=(n,r))
        elif i % 5 == 3:
            a = rng.integers(0, k, size=(n,r)).astype(float)
            a = a * 1e-250 if i % 2 else a * 1e250
        else:
            a = rng.integers(0,k,size=(n,r)).astype(float)
            a += 2.0**51
        if i % 3 == 0:
            a[:, 0] = a[:, 1]
        a[rng.random(a.shape) < (i % 5)*0.18] = nan
        yield a


def main():
    cases = list(datasets())
    dest = Path(__file__).resolve().parents[1] / 'test/fixtures/krippendorff_alpha_reference.dat'
    with dest.open('w') as f:
        print(len(cases), file=f)
        for a in cases:
            print(*a.shape, file=f)
            # Fortran list-directed input fills arrays column-first.
            print(*(f'{x:.17e}' for x in a.ravel(order='F')), file=f)
            print(*(f'{dense_alpha(a, level):.17e}' for level in LEVELS), file=f)
    print(f'Wrote {len(cases)} datasets, {len(cases)*len(LEVELS)} reference coefficients')

if __name__ == '__main__':
    main()
