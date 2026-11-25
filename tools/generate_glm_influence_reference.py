#!/usr/bin/env python3
"""Create deterministic GLMInfluence fixtures from Python statsmodels 0.14.6.

Fortran independently evaluates the likelihood curvature, IRLS leverage and
case-deletion approximations. Only numerical test data is generated here.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'test' / 'fixtures' / 'glm_influence_reference.dat'
FAMILIES = ('gaussian', 'binomial', 'poisson', 'gamma', 'inverse_gaussian', 'tweedie')


def family_instance(name: str):
    if name == 'gaussian':
        return sm.families.Gaussian()
    if name == 'binomial':
        return sm.families.Binomial()
    if name == 'poisson':
        return sm.families.Poisson()
    if name == 'gamma':
        return sm.families.Gamma(link=sm.families.links.Log())
    if name == 'inverse_gaussian':
        return sm.families.InverseGaussian(link=sm.families.links.Log())
    return sm.families.Tweedie(var_power=1.5, link=sm.families.links.Log())


def generate():
    rng = np.random.default_rng(20261124)
    cases = []
    for family_index, name in enumerate(FAMILIES, 1):
        for j in range(12):
            n = 55 + (j % 4) * 17
            k = 3 + (j % 2)
            x = np.column_stack((np.ones(n), rng.normal(size=(n, k - 1))))
            true_beta = np.array([0.20, 0.40, -0.27, 0.14])[:k]
            offset = 0.12 * rng.normal(size=n) if j % 3 == 1 else np.zeros(n)
            exposure = np.exp(0.16 * rng.normal(size=n)) if j % 4 == 2 and name not in ('gaussian', 'binomial') else np.ones(n)
            eta = x @ true_beta + offset + (np.log(exposure) if name not in ('gaussian', 'binomial') else 0)
            mu = np.exp(eta)
            if name == 'gaussian':
                y = eta + rng.normal(0, 0.42, n)
            elif name == 'binomial':
                probability = 1/(1 + np.exp(-eta))
                y = rng.binomial(1, probability).astype(float)
            elif name == 'poisson':
                y = rng.poisson(mu).astype(float)
            elif name == 'gamma':
                y = rng.gamma(4.0, mu / 4.0)
            elif name == 'inverse_gaussian':
                y = rng.wald(mu, 12.0)
            else:
                y = rng.gamma(3.5, mu / 3.5)
                y[rng.random(n) < 0.08] = 0
            opts = {}
            has_offset = bool(np.any(offset))
            has_exposure = bool(np.any(exposure != 1))
            if has_offset:
                opts['offset'] = offset
            if has_exposure:
                opts['exposure'] = exposure
            observed = bool(j % 2 == 0)
            if name == 'inverse_gaussian':
                observed = False  # observed curvature may not be SPD
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    result = sm.GLM(y, x, family=family_instance(name), **opts).fit(maxiter=200, tol=1e-12)
                    influence = result.get_influence(observed=observed)
                    arrays = [result.params, influence.hat_matrix_diag, influence.resid_studentized,
                              influence.cooks_distance[0], influence.cooks_distance[1], influence.d_params,
                              influence.dfbetas, influence.d_linpred, influence.d_linpred_scaled,
                              influence.d_fittedvalues, influence.d_fittedvalues_scaled, result.bse,
                              result.cov_params(), influence.weights if hasattr(influence, 'weights') else np.ones(n)]
                    if not all(np.isfinite(a).all() for a in arrays):
                        raise ValueError('nonfinite reference')
                cases.append(dict(n=n, k=k, family=family_index, observed=int(observed),
                                  scale=float(result.scale), power=1.5,
                                  has_offset=int(has_offset), has_exposure=int(has_exposure),
                                  y=y, x=x, offset=offset, exposure=exposure, params=result.params,
                                  fitted_mean=result.fittedvalues,
                                  weights=result.model.hessian_factor(result.params, observed=observed),
                                  hat=influence.hat_matrix_diag,
                                  stud=influence.resid_studentized,
                                  cook=influence.cooks_distance[0],
                                  cookp=influence.cooks_distance[1],
                                  dparams=influence.d_params,
                                  dfbetas=influence.dfbetas,
                                  linpred=influence.d_linpred,
                                  linpred_scaled=influence.d_linpred_scaled,
                                  fitted=influence.d_fittedvalues,
                                  fitted_scaled=influence.d_fittedvalues_scaled,
                                  bse=result.bse,
                                  cov=result.cov_params()))
            except (ValueError, np.linalg.LinAlgError) as exc:
                print(f'Skipping {name} case {j}: {exc}')
                continue

    def emit(f, value):
        arr=np.asarray(value)
        if arr.ndim == 0:
            f.write(f'{float(arr):.18e}\n')
        elif arr.ndim == 1:
            f.write(' '.join(f'{float(a):.18e}' for a in arr)+'\n')
        elif arr.ndim == 2:
            for row in arr:
                emit(f,row)
        else:
            raise ValueError('Unexpected shape')

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open('w') as f:
        f.write(f'{len(cases)}\n')
        for c in cases:
            f.write(' '.join(str(c[key]) for key in ('n', 'k', 'family', 'observed', 'scale', 'power', 'has_offset', 'has_exposure'))+'\n')
            for key in ('y', 'params', 'offset', 'exposure', 'x', 'fitted_mean', 'weights',
                        'hat', 'stud', 'cook', 'cookp', 'dparams', 'dfbetas', 'linpred',
                        'linpred_scaled', 'fitted', 'fitted_scaled', 'bse', 'cov'):
                emit(f, c[key])
    print(f'Wrote {len(cases)} cases to {OUTPUT}')


if __name__ == '__main__':
    generate()
