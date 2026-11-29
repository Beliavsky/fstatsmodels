#!/usr/bin/env python3
"""Dependent-censoring survival reference cases (statsmodels 0.14.6 + independent NumPy ties)."""
from pathlib import Path
import numpy as np
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'test' / 'fixtures' / 'kernel_survival_reference.dat'


def line(out, a):
    out.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel()) + '\n')


def grouped_reference(t, e, scores, bw, w):
    """Independent definition via full pairwise weights and risk masks."""
    ker = np.exp(-((scores[:, None, :] - scores[None, :, :])/bw)**2).sum(axis=2)
    grid = np.unique(t[e == 1])
    risk = ker @ (t[:, None] >= grid[None, :]).astype(float)
    deaths = ker @ ((t[:, None] == grid[None, :]) & (e[:, None] == 1)).astype(float)
    hz = np.divide(deaths, risk, out=np.zeros_like(risk), where=risk >= 1e-15)
    return grid, (w/w.sum()) @ np.cumprod(np.maximum(1e-12, 1-hz), axis=1)


def generate():
    cases = []
    for mode in range(4):
        for n, k in [(36, 1), (61, 2), (90, 3)]:
            for rep, factor in enumerate([0.4, 1.0, 1.8, 4.0]):
                rng = np.random.default_rng(2409 + 103*mode + 13*n + rep)
                x = rng.normal(size=(n, k))
                b1 = np.linspace(0.5, -0.2, k)
                b2 = np.linspace(-0.45, 0.35, k)
                event_t = rng.exponential(scale=np.exp(-x@b1)*3.0)
                censor_t = rng.exponential(scale=np.exp(-x@b2)*4.0)
                t = np.minimum(event_t, censor_t)
                e = (event_t <= censor_t).astype(int)
                if mode == 3:
                    t = np.round(t*2)/2 + 0.5
                w = np.ones(n) if mode == 0 else rng.integers(0, 8, size=n).astype(float)
                if mode == 1:
                    idx = np.argsort(t)
                    t, e, x, w = t[idx], e[idx], x[idx], w[idx]
                event_fit = PHReg(t, x, e).fit(disp=0, tol=1e-12)
                censor_fit = PHReg(t, x, 1-e).fit(disp=0, tol=1e-12)
                b_event, b_censor = event_fit.params, censor_fit.params
                scores = np.column_stack((x@b_event, x@b_censor))
                bw = n**(-1/3)*factor
                grid, prob = grouped_reference(t, e, scores, bw, w)
                if mode < 3:
                    # Upstream fails to reorder averaging weights with times.
                    # Sort weighted inputs before calling the public Python API.
                    idx = np.arange(n) if mode == 0 else np.argsort(t)
                    sf = SurvfuncRight(t[idx], e[idx], exog=x[idx], bw_factor=factor,
                                       freq_weights=None if mode == 0 else w[idx])
                    np.testing.assert_array_equal(sf.surv_times, grid)
                    np.testing.assert_allclose(sf.surv_prob, prob, atol=2e-9, rtol=2e-9)
                    prob = sf.surv_prob
                cases.append((mode, n, k, factor, t, e, x, w, b_event, b_censor, scores, grid, prob))
    with PATH.open('w') as out:
        out.write(f'{len(cases)}\n')
        for mode, n, k, factor, t, e, x, w, b_event, b_censor, scores, grid, prob in cases:
            out.write(f'{mode} {n} {k} {len(grid)} {factor:.17e}\n')
            line(out, t)
            out.write(' '.join(map(str, e))+'\n')
            line(out, w)
            for row in x:
                line(out, row)
            line(out, b_event)
            line(out, b_censor)
            for row in scores:
                line(out, row)
            line(out, grid)
            line(out, prob)
    print(f'Wrote {len(cases)} cases: 36 upstream, 12 grouped ties; {PATH}')


if __name__ == '__main__':
    generate()
