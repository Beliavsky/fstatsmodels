#!/usr/bin/env python3
"""Generate standalone deterministic TruncatedLFPoisson 0.14.6 reference cases.

Reference values are produced using Python statsmodels and scipy; Fortran
runtime and tests need neither Python package.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
from scipy.stats import poisson
from statsmodels.discrete.truncated_model import TruncatedLFPoisson

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'truncated_poisson_reference.dat'
RNG = np.random.default_rng(2026112306)
N_CASES = 48


def write_values(fp, array):
    fp.write(' '.join(f'{float(v):.17e}' for v in np.asarray(array).ravel()) + '\n')


with OUT.open('w') as f:
    f.write(f'{N_CASES}\n')
    for case_id in range(N_CASES):
        t = case_id % 4
        k = 2 + (case_id // 4) % 3
        n = 110 + 17 * (case_id % 5)
        add_it = int(case_id % 5 == 0)
        has_offset = int(case_id % 3 != 0)
        has_exposure = int(case_id % 4 != 2)
        x = np.column_stack((np.ones(n), RNG.normal(size=(n, k-1))))
        beta = np.array([1.06 + 0.22 * t, *RNG.normal(scale=0.13, size=k-1)])
        offset = RNG.normal(scale=0.11, size=n) if has_offset else np.zeros(n)
        exposure = RNG.uniform(0.7, 1.5, n) if has_exposure else np.ones(n)
        mu = np.exp(x@beta + offset + np.log(exposure))
        u = RNG.uniform(0.001, 0.999, size=n)
        p = poisson.cdf(t, mu) + poisson.sf(t, mu) * u
        y = poisson.ppf(p, mu).astype(int)
        if not np.all(y>t):
            raise ValueError('Invalid simulated truncation dataset')
        # statsmodels 0.14.6's model_main double-logs exposure in this class.
        # Compare the mathematically identical additive log-offset specification.
        model = TruncatedLFPoisson(y, x, truncation=t,
                                   offset=offset + np.log(exposure))
        fit = model.fit(method='newton', maxiter=200, tol=1e-11, disp=False)
        if not fit.mle_retvals['converged'] or not np.isfinite(fit.bse).all():
            raise RuntimeError(f'Reference fit did not converge: {case_id}')
        trial = fit.params + RNG.normal(scale=0.13, size=k)
        lltrial = model.loglike(trial)
        score = model.score(trial)
        # statsmodels 0.14.6 calculates its Hessian by finite differences.
        # Use the exact independent conditional-Poisson variance identity for
        # the expected/observed information (these coincide for this model).
        mu_trial = np.exp(x @ trial + offset + np.log(exposure))
        tail = poisson.sf(t, mu_trial)
        tail1 = np.ones(n) if t == 0 else poisson.sf(t-1, mu_trial)
        tail2 = np.ones(n) if t <= 1 else poisson.sf(t-2, mu_trial)
        cm = mu_trial * tail1 / tail
        cv = mu_trial**2 * tail2 / tail + cm - cm**2
        information = x.T @ (cv[:, None] * x)
        # Cross-check the analytic information by independently differentiating
        # the Python statsmodels *score*, rather than its low-accuracy Hessian.
        score_hessian = np.empty((k, k))
        for j in range(k):
            h = 2e-5 * max(1.0, abs(trial[j]))
            shift = np.zeros(k)
            shift[j] = h
            score_hessian[:, j] = -(model.score(trial + shift) -
                                     model.score(trial - shift)) / (2*h)
        if not np.allclose(information, score_hessian, rtol=1e-6, atol=3e-6):
            raise RuntimeError(f'Independent score derivative failed: {case_id}')
        prob = model.predict(fit.params, which='prob', y_values=np.arange(t+6))
        fitted = model.predict(fit.params, which='mean')
        main_mean = model.predict(fit.params, which='mean-main')
        variance = model.predict(fit.params, which='var')
        if not np.isfinite(information).all():
            raise RuntimeError('Invalid information')
        f.write(f'{n} {k} {t} {add_it} {has_offset} {has_exposure}\n')
        for i in range(n):
            f.write(str(int(y[i])) + ' ')
            write_values(f, [*x[i], offset[i], exposure[i]])
        write_values(f, trial)
        write_values(f, [lltrial])
        write_values(f, score)
        for row in information:write_values(f, row)
        write_values(f, fit.params)
        write_values(f, fit.bse)
        for row in np.asarray(fit.cov_params()):write_values(f, row)
        write_values(f, fitted)
        write_values(f, main_mean)
        write_values(f, variance)
        for row in prob:write_values(f, row)
        write_values(f, [fit.llf, fit.aic, fit.bic])
        f.write(f'{int(fit.df_model)} {int(fit.df_resid)}\n')
print(f'Wrote {N_CASES} TruncatedLFPoisson reference datasets to {OUT}')
