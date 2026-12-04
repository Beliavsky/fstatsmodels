#!/usr/bin/env python3
"""Reference canonical GLM fits from statsmodels 0.14.6, fixed scale one."""
from pathlib import Path
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3742026)
rows = []
# Bernoulli, grouped binomial, binomial proportions, Poisson counts, Poisson rates.
for family in range(5):
    for j in range(16):
        n = 55 + j * 3
        k = 2 + j % 2
        add = j % 2 == 0
        d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n, k-1))])
        x = d[:, 1:] if add else d
        off = rng.uniform(-.4, .4, n)
        if j % 8 == 0: off[:] = 0.
        expo = np.exp(rng.uniform(-.8, .8, n)) if family == 3 else np.ones(n)
        fw = rng.integers(1, 5, n).astype(float)
        vw = np.exp(rng.uniform(-1.2, 1.2, n))
        mode = j % 4
        if mode == 0: vw[:] = 1.
        if mode == 1: fw[:] = 1.
        if mode == 2: fw[::5] = 0.
        if mode == 3:
            fw *= .47
            fw[::11] = 0.
        trials = np.ones(n)
        eta = d @ np.array([.25, -.5, .33])[:k] + off + np.log(expo)
        if family < 3:
            fam = sm.families.Binomial()
            mu = fam.link.inverse(eta)
            if family == 0:
                y = rng.binomial(1, mu).astype(float)
            else:
                counts = rng.integers(2, 21, n)
                successes = rng.binomial(counts, mu)
                if family == 1:
                    trials = counts.astype(float)
                    y = np.column_stack([successes, counts-successes])
                else:
                    y = successes / counts
                    vw *= counts
        else:
            fam = sm.families.Poisson()
            mu = np.exp(eta)
            if family == 3:
                y = rng.poisson(mu).astype(float)
            else:
                vw *= rng.uniform(1., 5., n)
                y = rng.poisson(mu*vw) / vw
        fit = sm.GLM(y, d, family=fam, offset=off, exposure=expo if family==3 else None,
                     freq_weights=fw, var_weights=vw).fit(tol=1e-13, maxiter=300,
                       tol_criterion='params', atol=1e-13, rtol=1e-13)
        assert fit.converged, (family, j)
        mu = fit.fittedvalues
        fv = mu*(1-mu)/(vw*trials) if family < 3 else mu/vw
        stats = [fit.llf, fit.deviance, fit.pearson_chi2, fit.aic, fit.bic_llf,
                 fit.df_resid, fw.sum(), fit.scale]
        ym = y if family == 1 else np.column_stack([y, np.zeros(n)])
        rows.append(((family, n, x.shape[1], k, int(add), mode), ym, x, off, expo, fw, vw,
                     trials, fit.params, fit.cov_params(), mu, fit.resid_response, fv, stats))

def line(f, a):
    f.write(' '.join(format(float(v), '.17g') for v in np.ravel(a))+'\n')

with (ROOT/'test/fixtures/glm_weighted_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for header, y, x, off, expo, fw, vw, trials, beta, cov, mu, resid, variance, stats in rows:
        line(f, header)
        for col in y.T: line(f, col)
        for a in [off, expo, fw, vw, trials]: line(f, a)
        for row in x: line(f, row)
        line(f, beta)
        for row in cov: line(f, row)
        for a in [mu, resid, variance, stats]: line(f, a)
print(f'Wrote {len(rows)} upstream reference cases')
