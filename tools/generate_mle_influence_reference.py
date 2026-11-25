#!/usr/bin/env python3
"""Deterministic MLEInfluence 0.14.6 reference fixtures (original data, BSD-3-Clause dependency)."""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import MLEInfluence

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'test' / 'fixtures' / 'mle_influence_reference.dat'


def line(handle, values):
    values = np.asarray(values).reshape(-1)
    handle.write(' '.join(f'{float(x):.17e}' for x in values) + '\n')


def matrix(handle, values):
    for row in np.asarray(values):
        line(handle, row)


def generate():
    datasets = []
    for family in ['logit', 'probit', 'poisson', 'binomial_glm']:
        for n, k in [(48, 2), (67, 3), (81, 4)]:
            for rep in range(4):
                rng = np.random.default_rng(4312 + 57 * rep + 7 * n + 53 * k + 113 * ['logit', 'probit', 'poisson', 'binomial_glm'].index(family))
                x = np.column_stack([np.ones(n), rng.normal(0.0, 0.9, (n, k - 1))])
                beta = np.array([0.15] + [(-1)**j * (0.18 + .08 * j) for j in range(1,k)])
                linear = x @ beta
                if family == 'poisson':
                    y = rng.poisson(np.exp(linear))
                    model = sm.Poisson(y, x)
                else:
                    if family == 'probit':
                        from scipy.special import ndtr
                        prob = ndtr(linear)
                    else:
                        from scipy.special import expit
                        prob = expit(linear)
                    y = rng.binomial(1, prob)
                    if family == 'logit':
                        model = sm.Logit(y, x)
                    elif family == 'probit':
                        model = sm.Probit(y, x)
                    else:
                        model = sm.GLM(y, x, family=sm.families.Binomial())
                if family == 'binomial_glm':
                    fit = model.fit(maxiter=250, tol=2e-12)
                else:
                    fit = model.fit(disp=0, maxiter=250, tol=2e-12)
                cov_override = (rep % 2 == 1)
                cov = np.asarray(fit.cov_params()) * (1.4 if cov_override else 1.0)
                infl = MLEInfluence(fit, cov_params=cov if cov_override else None)
                score = np.asarray(model.score_obs(fit.params))
                info = -np.asarray(model.hessian(fit.params))
                dmu = np.asarray(model._deriv_mean_dparams(fit.params))
                dsdy = np.asarray(model._deriv_score_obs_dendog(fit.params))
                predse = np.asarray(infl._get_prediction.se)
                if np.any(~np.isfinite(predse)) or np.any(predse <= 0):
                    raise AssertionError('invalid prediction SE')
                datasets.append((n, k, cov_override, fit, infl, info, score, dmu, dsdy, cov, predse))
    with PATH.open('w') as out:
        out.write(f'{len(datasets)}\n')
        for n, k, override, fit, infl, info, score, dmu, dsdy, cov, predse in datasets:
            out.write(f'{n} {k} {int(override)}\n')
            line(out, fit.params)
            matrix(out, info)
            matrix(out, cov)
            line(out, fit.bse)
            matrix(out, score)
            matrix(out, dmu)
            matrix(out, dsdy)
            line(out, infl.resid)
            line(out, predse)
            line(out, infl.hat_matrix_diag)
            matrix(out, infl.d_params)
            matrix(out, infl.dfbetas)
            matrix(out, infl.params_one)
            line(out, infl.cooks_distance[0])
            line(out, infl.cooks_distance[1])
            line(out, infl.resid_score(joint=True))
            matrix(out, infl.resid_score(joint=False))
            line(out, infl.resid_studentized)
            line(out, infl.d_fittedvalues)
            line(out, infl.d_fittedvalues_scaled)
    print(f'Wrote {len(datasets)} Python statsmodels MLEInfluence reference cases to {PATH}')


if __name__ == '__main__':
    generate()
