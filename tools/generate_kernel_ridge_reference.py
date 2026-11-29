#!/usr/bin/env python3
"""Independent NumPy/SciPy and statsmodels references for kernel ridge regression."""
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from statsmodels.sandbox.regression.kernridgeregress_class import GaussProcess

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(279)
KERNELS = ['rbf', 'linear', 'polynomial', 'laplacian', 'matern32', 'matern52', 'custom']


def gram(x, z, kernel, scale, degree=3, coef0=0.7):
    if kernel == 'linear':
        return x @ z.T / scale
    if kernel == 'polynomial':
        return (coef0 + x @ z.T / scale)**degree
    if kernel == 'laplacian':
        return np.exp(-cdist(x, z, 'cityblock') / scale)
    d = cdist(x, z, 'euclidean')
    if kernel == 'rbf':
        return np.exp(-d*d/(2*scale))
    if kernel == 'matern32':
        r = np.sqrt(3)*d/scale
        return (1+r)*np.exp(-r)
    if kernel == 'matern52':
        r = np.sqrt(5)*d/scale
        return (1+r+r*r/3)*np.exp(-r)
    if kernel == 'custom':
        return (1+0.5*d*d/scale)**-2
    raise ValueError(kernel)


def weights(k, y, ridge, intercept):
    n = len(y)
    a = k + ridge*np.eye(n)
    if intercept:
        block = np.block([[a, np.ones((n, 1))], [np.ones((1, n)), np.zeros((1, 1))]])
        b = np.linalg.solve(block, np.r_[y, 0.])
        return b[:-1], b[-1]
    return np.linalg.solve(a, y), 0.


def reference(k, y, ridge, intercept, brute=False):
    n = len(y)
    alpha, offset = weights(k, y, ridge, intercept)
    ainv = np.linalg.solve(k+ridge*np.eye(n), np.eye(n))
    if intercept:
        w = ainv @ np.ones(n)
        pinv = ainv - np.outer(w, w)/sum(w)
    else:
        pinv = ainv
    fitted = k@alpha + offset
    resid = y - fitted
    loo_resid = alpha / np.diag(pinv)
    leverage = 1-ridge*np.diag(pinv)
    if brute:
        explicit = np.empty(n)
        for i in range(n):
            keep = np.arange(n) != i
            b, c = weights(k[np.ix_(keep, keep)], y[keep], ridge, intercept)
            explicit[i] = k[i, keep]@b + c
        np.testing.assert_allclose(y-loo_resid, explicit, rtol=2e-8, atol=2e-9)
        loo_resid = y-explicit
    scores = [np.mean(resid**2), np.mean(loo_resid**2), np.mean((alpha/np.mean(np.diag(pinv)))**2)]
    return alpha, offset, fitted, resid, leverage, loo_resid, scores


def line(f, vals):
    f.write(' '.join(f'{float(v):.17e}' for v in np.ravel(vals))+'\n')


def write_data(f, y, x, z):
    for yi, xi in zip(y,x):
        line(f, np.r_[yi, xi])
    for zi in z:
        line(f, zi)


def main():
    sets = []
    for dataset in range(6):
        n = 11 + 3*dataset
        p = 1 + dataset % 3
        x = RNG.normal(size=(n,p))
        x[:,0] *= (0.5+dataset/3)
        if dataset == 4:
            x[1] = x[0]  # duplicate rows, positive ridge still well-defined
        y = 1.1+np.sin(x[:,0])+0.3*np.sum(x*x, axis=1)+RNG.normal(scale=.15,size=n)
        z = RNG.normal(size=(5,p))
        sets.append((y,x,z))
    cases = []
    for dataset, (y,x,z) in enumerate(sets):
        for kernel in KERNELS:
            for ridge in [0.003,0.17,2.3]:
                for intercept in [False, True]:
                    scale = 0.8+0.23*dataset
                    cases.append((dataset, kernel, scale, ridge, intercept))
        if dataset in [0, 1, 2]:
            for kernel in ['laplacian','matern32']:
                for intercept in [False, True]:
                    cases.append((dataset, kernel, 0.6, 0., intercept))
    grids = [(dataset,kernel,intercept,criterion) for dataset in range(len(sets))
             for kernel in KERNELS for intercept in [False,True] for criterion in ['loo','gcv']]
    out = ROOT/'test/fixtures/kernel_ridge_reference.dat'
    upstream = brute_count = 0
    with out.open('w') as f:
        f.write(f'{len(cases)} {len(grids)}\n')
        for dataset,kernel,scale,ridge,intercept in cases:
            y,x,z = sets[dataset]
            k = gram(x,x,kernel,scale)
            alpha,offset,fitted,resid,lever,loo,scores = reference(k,y,ridge,intercept,True)
            brute_count += len(y)
            pred = gram(z,x,kernel,scale)@alpha+offset
            if kernel == 'rbf' and not intercept:
                gp = GaussProcess(x,y,scale=scale,ridgecoeff=ridge)
                np.testing.assert_allclose(gp.parest,alpha,rtol=2e-9,atol=2e-9)
                np.testing.assert_allclose(gp.yest,fitted,rtol=2e-9,atol=2e-9)
                np.testing.assert_allclose(gp.predict(z),pred,rtol=2e-9,atol=2e-9)
                upstream += 1
            f.write(f'{len(y)} {x.shape[1]} {len(z)} {kernel} {int(intercept)} 3\n')
            line(f,[scale,ridge,.7])
            write_data(f,y,x,z)
            line(f,alpha); line(f,fitted); line(f,resid); line(f,lever); line(f,loo); line(f,pred)
            line(f,[offset,sum(lever),*scores])
        for dataset,kernel,intercept,criterion in grids:
            y,x,z = sets[dataset]
            scales = np.array([.19,.72,2.1,5.3])
            penalties = np.array([.0007,.013,.11,.84,4.9])
            scores = np.empty((len(scales),len(penalties)))
            for i,scale in enumerate(scales):
                k=gram(x,x,kernel,scale)
                for j,ridge in enumerate(penalties):
                    scores[i,j] = reference(k,y,ridge,intercept)[-1][1 if criterion=='loo' else 2]
            f.write(f'{len(y)} {x.shape[1]} {len(z)} {kernel} {int(intercept)} 3 {criterion} '
                    f'{len(scales)} {len(penalties)}\n')
            line(f,[.7]); write_data(f,y,x,z); line(f,scales); line(f,penalties)
            for row in scores:
                line(f,row)
    print(f'{len(cases)} fixed fits, {len(grids)} grid searches, {brute_count} explicit deletion refits, '
          f'{upstream} upstream GaussProcess comparisons; wrote {out}')


if __name__ == '__main__':
    main()
