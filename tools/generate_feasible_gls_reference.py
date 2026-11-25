#!/usr/bin/env python3
"""Deterministic statsmodels 0.14.6 GLSHet reference fixtures for Fortran.

The auxiliary variance link is identity or log; max_iter counts WLS passes.
Both provided and default initial weights are covered. The Python project is
used only for reference generation, not at Fortran runtime.
"""
from __future__ import annotations

from pathlib import Path
import warnings

import numpy as np
from statsmodels.genmod.families.links import Log
from statsmodels.regression.feasible_gls import GLSHet

OUT = Path(__file__).resolve().parents[1] / "test" / "fixtures" / "feasible_gls_reference.dat"


def line(out, values):
    values = np.asarray(values, dtype=float).ravel(order="F")
    out.write(" ".join(f"{v:.17e}" for v in values) + "\n")


def generate():
    rng = np.random.default_rng(20261124)
    cases = []
    for rep in range(4):
        n = 48 + 8 * rep
        t = np.linspace(-1.0, 1.0, n)
        X = np.column_stack([np.ones(n), t, np.sin(4.0*t) + .12*t])
        Z = np.column_stack([np.ones(n), t])
        for vlink in ("identity", "log"):
            for iters in (1, 2, 4):
                for weighted in (False, True):
                    # Use the same true covariance family for both variance links.
                    for attempt in range(40):
                        y = X @ np.array([1.0, -.7, .4]) + (.55*np.exp(.37*t))*rng.normal(size=n)
                        weight = np.exp(.20*t + .06*np.sin(3*t)) if weighted else np.ones(n)
                        kwargs = {"weights": weight} if weighted else {}
                        model = GLSHet(y, X, Z, link=Log() if vlink == "log" else None, **kwargs)
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore", RuntimeWarning)
                            try:
                                fit = model.iterative_fit(maxiter=iters)
                            except Exception:
                                continue
                        if (not np.all(np.isfinite(model.weights)) or
                            not np.all(model.weights > 0) or
                            not np.all(np.isfinite(fit.params)) or
                            not np.all(np.isfinite(fit.bse))):
                            continue
                        if vlink == "identity" and any(np.any(Z @ coef <= 0) for coef in model.history["ols_params"]):
                            continue
                        break
                    else:
                        raise RuntimeError(f"Unable to generate valid GLSHet reference rep={rep} {vlink}")
                    # Exercise both supplied and auto-inserted intercepts in Fortran.
                    xraw = X[:, 1:] if rep in (1, 3) else X
                    zraw = Z[:, 1:] if rep in (2, 3) else Z
                    cases.append((rep, vlink, iters, weighted, y, xraw, zraw, weight, model, fit))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf8") as out:
        out.write(f"{len(cases)}\n")
        for rep, vlink, iters, weighted, y, xraw, zraw, weight, model, fit in cases:
            n = len(y)
            k = xraw.shape[1]
            q = zraw.shape[1]
            out.write(f"{n} {k} {q} {iters} {int(vlink=='log')} {int(weighted)} {int(rep in (1,3))} {int(rep in (2,3))}\n")
            for arr in (y, xraw, zraw, weight, fit.params, fit.bse,
                        fit.cov_params(), fit.fittedvalues, fit.resid, model.weights,
                        np.stack(model.history["self_params"], axis=1),
                        np.stack(model.history["ols_params"], axis=1) if iters>1 else np.empty((2,0))):
                line(out, arr)
            if iters>1:
                resvar = fit.results_residual_regression
                fittedvar = np.exp(resvar.fittedvalues) if vlink == "log" else resvar.fittedvalues
                line(out, resvar.params)
                line(out, fittedvar)
            line(out,[fit.scale,fit.ssr,fit.llf,fit.rsquared])
    print(f"Wrote {len(cases)} reference cases to {OUT} ({OUT.stat().st_size:,} bytes)")


if __name__ == '__main__':
    generate()
