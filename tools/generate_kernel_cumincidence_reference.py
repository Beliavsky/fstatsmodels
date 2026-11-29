#!/usr/bin/env python3
"""Reference competing-risk curves: statsmodels 0.14.6 and independent grouped Aalen-Johansen."""
from pathlib import Path
import numpy as np
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import CumIncidenceRight

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'test' / 'fixtures' / 'kernel_cumincidence_reference.dat'


def line(out, a):
    out.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel()) + '\n')


def grouped_reference(t, status, scores, bw, w, cutoff=1.):
    """Full matrix + explicit risk masks; independent of sorting/reverse-sum code."""
    kernel = np.exp(-((scores[:, None, :] - scores[None, :, :])/bw)**2).sum(axis=2)
    grid = np.unique(t)
    risk = kernel @ (t[:, None] >= grid[None, :]).astype(float)
    allowed = (risk >= cutoff) & (risk > 0)
    d = np.stack([kernel @ ((t[:, None] == grid[None, :]) & (status[:, None] == k)).astype(float)
                  for k in range(1, status.max()+1)], axis=2)
    hz = np.divide(d, risk[:, :, None], out=np.zeros_like(d), where=allowed[:, :, None])
    surv = np.cumprod(np.maximum(0., 1-hz.sum(axis=2)), axis=1)
    before = np.concatenate([np.ones((len(t), 1)), surv[:, :-1]], axis=1)
    cif = np.cumsum(before[:, :, None] * hz, axis=1)
    w = w/w.sum()
    return grid, np.einsum('i,itk->tk', w, cif), w @ surv


def generate():
    cases = []
    discrepancies = []
    for mode in range(6):
        for n, k, causes in [(42, 1, 2), (67, 2, 3), (94, 3, 3)]:
            for rep, factor in enumerate([0.65, 1., 1.8, 4.]):
                rng = np.random.default_rng(3084 + 102*mode + 13*n + rep)
                x = rng.normal(size=(n, k))
                # Independent event/censor processes conditional on covariates.
                beta = rng.normal(0, .4, size=(k, causes+1))
                durations = rng.exponential(scale=np.exp(-x@beta)*3.)
                status = durations.argmin(axis=1)
                t = durations.min(axis=1)
                if mode >= 4:
                    t = np.round(t*3)/3 + .25
                w = np.ones(n) if mode in (0, 1) else rng.integers(0, 9, size=n).astype(float)
                reduce = mode not in (0, 5)
                first = mode in (1, 2)
                cutoff = 0. if mode == 5 else 1.
                if reduce:
                    event = (status == 1 if first else status > 0).astype(int)
                    be = PHReg(t, x, event).fit(disp=0, tol=1e-12).params
                    bc = PHReg(t, x, 1-event).fit(disp=0, tol=1e-12).params
                    scores = x@np.column_stack([be, bc])
                    scores = (scores-scores.mean(axis=0))/scores.std(axis=0)
                else:
                    be = bc = np.zeros(k)
                    scores = x.copy()
                bw = n**(-1/3)*factor
                grid, cif, surv = grouped_reference(t, status, scores, bw, w, cutoff)
                if mode < 3:
                    # Sort weighted input to bypass Python's unsorted averaging weights bug.
                    idx = np.argsort(t)
                    py = CumIncidenceRight(t[idx], status[idx], exog=x[idx], bw_factor=factor,
                                           dimred=reduce, freq_weights=None if mode < 2 else w[idx])
                    ref = np.column_stack(py.cinc)
                    np.testing.assert_array_equal(py.times, grid)
                    np.testing.assert_allclose(ref, cif, atol=2e-9, rtol=2e-9)
                    discrepancies.append(np.max(np.abs(ref-cif)))
                    cif = ref
                cases.append((mode, n, k, status.max(), scores.shape[1], factor, cutoff,
                              t, status, x, w, be, bc, scores, grid, cif, surv))
    with PATH.open('w') as out:
        out.write(f'{len(cases)}\n')
        for mode,n,k,nc,p,factor,cutoff,t,status,x,w,be,bc,scores,grid,cif,surv in cases:
            out.write(f'{mode} {n} {k} {nc} {p} {len(grid)} {factor:.17e} {cutoff:.17e}\n')
            line(out,t)
            out.write(' '.join(map(str,status))+'\n')
            line(out,w)
            for row in x:
                line(out,row)
            line(out,be)
            line(out,bc)
            for row in scores:
                line(out,row)
            line(out,grid)
            for row in cif:
                line(out,row)
            line(out,surv)
    print(f'Wrote {len(cases)} cases (36 public Python, 36 independent grouped), max upstream discrepancy {max(discrepancies):.3e}')


if __name__ == '__main__':
    generate()
