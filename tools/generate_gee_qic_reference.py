#!/usr/bin/env python3
"""QIC references using previous independent GEE fits and statsmodels 0.14.6.

The existing bias-reduced fixture supplies fits, offsets, and all three
covariance matrices for the six working correlations. Exact QL is calculated
from saturated-model deviance using statsmodels family functions. The optional
trapezoidal convention is verified against GEE.qic itself, at the same means.
"""
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.integrate import trapezoid
from statsmodels.genmod.generalized_estimating_equations import GEE
from statsmodels.genmod import families
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / 'test' / 'fixtures'
FAMILY = [families.Gaussian, families.Binomial, families.Poisson]


def line(f):
    return np.array([float(v) for v in next(f).split()])


def write(f, x):
    f.write(' '.join(format(float(v), '.17g') for v in np.ravel(x, order='F')) + '\n')


def main():
    with (FIX/'gee_bias_reduced_reference.dat').open() as src, (FIX/'gee_qic_reference.dat').open('w') as dst:
        ncase = int(next(src))
        dst.write(f'{ncase}\n')
        direct = 0
        for c in range(ncase):
            kind, fam, n, p, k, q, floor, flag, relax = line(src)
            fam, n, p, k = map(int, (fam, n, p, k))
            data = np.stack([line(src) for _ in range(n)])
            group = data[:, 0].astype(int)
            y, off = data[:, k:k+2].T
            x = data[:, k+2:]
            beta = line(src)
            covs = [line(src).reshape(p, p, order='F') for _ in range(3)]
            for _ in range(3):
                line(src)
            eta = x @ beta + off
            mu = (lambda a:a, expit, np.exp)[fam](eta)
            family = FAMILY[fam]()
            # Common scale need not equal estimated scale; verify explicit scale override.
            scale = (0.41 + 0.03*(c % 9)) if fam == 0 else (1.0 + 0.05*(c % 5))
            nstep = (127, 257, 1000)[c % 3]
            d = family.link.inverse_deriv(eta)
            D = x * d[:, None]
            omega_sm = D.T @ D / scale
            omega_ind = D.T @ (D / family.variance(mu)[:, None]) / scale
            exact = -0.5*family.deviance(y, mu, scale=scale)
            model = GEE(y, x, group, offset=off, family=family)
            model.update_cached_means(beta)
            # Independently integrate on t in [5e-6,1].
            t = np.linspace(5e-6, 1., nstep)
            delta = mu-y
            integrand = -np.sum((delta**2)[None, :] * t[:, None] /
                                family.variance(y[None, :] + t[:, None]*delta[None, :]), axis=1)/scale
            quad = trapezoid(integrand, t)
            write(dst, [scale, nstep])
            for cov in covs:
                tr_sm = np.trace(omega_sm @ cov)
                tr_ind = np.trace(omega_ind @ cov)
                actual = model.qic(beta, scale, cov, n_step=nstep)
                expected = np.array([quad, -2*quad+2*tr_sm, -2*quad+2*p])
                np.testing.assert_allclose(actual, expected, rtol=3e-12, atol=3e-12)
                direct += 1
                for ql, trace in ((exact,tr_sm),(exact,tr_ind),(quad,tr_sm)):
                    write(dst,[ql,-2*ql+2*trace,-2*ql+2*p,trace])
        print(f'PASS: {ncase} datasets, {direct} direct statsmodels QIC comparisons')


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
