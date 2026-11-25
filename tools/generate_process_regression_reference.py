#!/usr/bin/env python3
"""Generate deterministic grouped ProcessMLE reference fixtures using statsmodels.

Requires NumPy and statsmodels 0.14.6; Fortran runtime has no Python dependency.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
from statsmodels.regression.process_regression import ProcessMLE
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "test" / "fixtures" / "process_mle_reference.dat"
FIT_FIXTURE = ROOT / "test" / "fixtures" / "process_mle_fit_reference.dat"
RNG = np.random.default_rng(982634)


def one_line(f, v):
    f.write(" ".join(f"{z:.17e}" for z in np.asarray(v).ravel()) + "\n")


def write_case(f, y, mean, scale, smooth, noise, time, groups):
    n, km = mean.shape
    ks = scale.shape[1]
    ku = smooth.shape[1]
    kn = 0 if noise is None else noise.shape[1]
    f.write(f"{n} {km} {ks} {ku} {kn}\n")
    for i in range(n):
        f.write(" ".join([f"{y[i]:.17e}", f"{time[i]:.17e}", str(groups[i])]
                  + [f"{q:.17e}" for q in mean[i]]
                  + [f"{q:.17e}" for q in scale[i]]
                  + [f"{q:.17e}" for q in smooth[i]]
                  + ([] if noise is None else [f"{q:.17e}" for q in noise[i]])) + "\n")


def generate_values():
    with FIXTURE.open("w") as f:
        f.write("170\n")
        for icase in range(170):
            gcount = 3 + icase % 6
            sizes = RNG.integers(2, 7, size=gcount)
            groups = np.repeat(np.arange(gcount) * 13 + 41, sizes)
            n = len(groups)
            km = 1 + (icase % 3)
            ks = 1 + ((icase // 3) % 2)
            ku = 1 + ((icase // 5) % 2)
            kn = 0 if (icase % 5 == 0) else 1 + ((icase // 7) % 2)
            mean = np.column_stack([np.ones(n)] + [RNG.normal(size=n) for _ in range(km-1)])
            scale = np.column_stack([np.ones(n)] + [RNG.uniform(-.5, .5, n) for _ in range(ks-1)])
            smooth = np.column_stack([np.ones(n)] + [RNG.uniform(-.4, .4, n) for _ in range(ku-1)])
            noise = None if kn == 0 else np.column_stack(
                [np.ones(n)] + [RNG.uniform(-.4, .4, n) for _ in range(kn-1)])
            time = np.concatenate([np.cumsum(RNG.uniform(.3, 1.2, m)) for m in sizes])
            # Test arbitrary interleaving of group observations, including order within a group.
            perm = RNG.permutation(n)
            mean, scale, smooth = mean[perm], scale[perm], smooth[perm]
            if noise is not None: noise = noise[perm]
            time, groups = time[perm], groups[perm]
            y = RNG.normal(size=n) * .7 + mean[:, 0] * .3
            theta = np.concatenate([RNG.normal(0, .2, km),
                                    RNG.normal(-.15, .15, ks),
                                    RNG.normal(-.3, .15, ku),
                                    RNG.normal(-.6, .15, kn)])
            mod = ProcessMLE(y, mean, scale, smooth, noise, time, groups)
            llf = mod.loglike(theta)
            score = mod.score(theta)
            ncv = min(n, 5)
            cov = mod.cov.get_cov(time[:ncv],
                        np.exp(scale[:ncv] @ theta[km:km+ks]),
                        np.exp(smooth[:ncv] @ theta[km+ks:km+ks+ku]))
            assert np.isfinite(llf) and np.isfinite(score).all()
            write_case(f, y, mean, scale, smooth, noise, time, groups)
            one_line(f, theta)
            one_line(f, [llf])
            one_line(f, score)
            for line in cov: one_line(f, line)
    print("wrote", FIXTURE)


def generate_fits():
    with FIT_FIXTURE.open("w") as f:
        f.write("5\n")
        for icase in range(5):
            ngroups = 16 + icase * 2
            sizes = np.full(ngroups, 5, dtype=int)
            groups = np.repeat(np.arange(ngroups) * 4 + 10, sizes)
            n = len(groups)
            time = np.tile(np.array([0., .35, .85, 1.25, 2.]), ngroups)
            mean = np.column_stack([np.ones(n), RNG.normal(size=n)])
            scale = np.ones((n, 1))
            smooth = np.ones((n, 1))
            noise = None if icase in (0, 3) else np.ones((n, 1))
            theta = np.array([.8, -.4, -.35, -.65] + ([] if noise is None else [-1.2]))
            mod = ProcessMLE(np.zeros(n), mean, scale, smooth, noise, time, groups)
            y = mean @ theta[:2]
            for g in np.unique(groups):
                ix = groups == g
                sc = np.exp(scale[ix] @ theta[2:3])
                sm = np.exp(smooth[ix] @ theta[3:4])
                cov = mod.cov.get_cov(time[ix], sc, sm)
                if noise is not None:
                    cov[np.diag_indices_from(cov)] += np.exp(2 * theta[4])
                y[ix] += RNG.multivariate_normal(np.zeros(ix.sum()), cov)
            # Interleave groups to verify noncontiguous grouping in the fitter.
            perm = RNG.permutation(n)
            y, mean, scale, smooth, time, groups = (a[perm] for a in (y, mean, scale, smooth, time, groups))
            if noise is not None: noise = noise[perm]
            mod = ProcessMLE(y, mean, scale, smooth, noise, time, groups)
            # Match default statsmodels OLS + zero starting parameters, with a
            # precision-controlled SciPy BFGS reference and a generous budget.
            init = mod._get_start()
            result = minimize(lambda z: -mod.loglike(z), x0=init,
                              jac=lambda z: -mod.score(z),
                              method="BFGS", options={"gtol": 2e-7, "maxiter": 600})
            assert np.isfinite(result.fun) and np.isfinite(result.x).all()
            write_case(f, y, mean, scale, smooth, noise, time, groups)
            one_line(f, [-result.fun])
            one_line(f, result.x)
            one_line(f, mod.score(result.x))
            print(f"fit {icase+1}: {result.success=}, {result.message=}, llf={-result.fun:.9f}")
    print("wrote", FIT_FIXTURE)


if __name__ == "__main__":
    generate_values()
    generate_fits()
