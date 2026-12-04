# v0.420.0 — Additional Gaussian and binomial GEE links

## New functionality

`gee_fit` and `gee_weighted_fit` now accept optional `link` and `start_params`
arguments appended to their previous signatures. The independence and
exchangeable solvers now support:

| Family | Default | Additional links |
| --- | --- | --- |
| Gaussian | identity | log, inverse |
| Binomial (Bernoulli) | logit | probit, cloglog |

All previous family defaults are retained. The inverse aliases `inv` and
`inverse_power`, the identity alias `ident`, and the complementary log-log
alias `complementary_log_log` are accepted. An intercept, if desired, is a
column of the supplied design matrix; `start_params` is in that original
coefficient coordinate system.

```fortran
fit = gee_fit(y,x,groups,family='gaussian',link='log', &
    cov_struct='exchangeable',cov_type='bias_reduced')
fit = gee_fit(y,x,groups,family='binomial',link='probit', &
    cov_struct='independence')
fit = gee_weighted_fit(y,x,groups,weights,family='binomial', &
    link='cloglog',cov_struct='exchangeable')
fit = gee_fit(y,x,groups,family='gaussian',link='inverse', &
    start_params=initial)
```

The existing GEE estimating equations and cluster covariance calculations
are reused with the actual inverse-link derivative. The shared GLM prediction
link engine supplies the noncanonical means and derivatives. Robust, naive
and Mancl–DeRouen bias-reduced inference are supported subject to the previous
weight-mode restrictions. Pearson dispersion is used for Gaussian models;
unit dispersion is retained for Bernoulli models. Association estimation uses
Pearson residuals, including for binomial models.

Gaussian responses may be negative for either link. Automatic inverse-link
initialization selects the sign of the weighted or unweighted response mean;
a feasible supplied start is necessary for mixed-sign predictors. Scoring
backtracking keeps the initial predictor signs for the inverse link and rejects
invalid probabilities or extreme predictors rather than clipping them.
Convergence is tested using the undamped scoring step on the new links.
A feasible root is not necessarily globally unique. Difficult designs, separated
binomial data, and boundary solutions may fail to converge. The Gaussian log
predictor is bounded by 120 in absolute value for numerical safety; inverse
predictor magnitudes below 1e-60 are rejected. These are numerical safeguards,
not statistical constraints in upstream statsmodels.

`gee_fit_constrained` accepts the same `link` and a starting coefficient vector
in full coordinates for independence/exchangeable fits; the supplied start is
projected into the affine restriction space. Constrained score tests use the
free-coordinate sensitivity. Other correlation structures reject the new
explicit link/start arguments rather than silently ignoring them.

`fit%predict` uses the stored normalized link; invalid new-link prediction rows
return NaN. Existing structured fits may have an empty `link` field, denoting
their historical family default. `fit%qic`, `gee_qic(...,link=...)`, and
`gee_compare_score_test` use the appropriate inverse-link derivative rather
than assuming canonical links. QIC's default trace is D'D/scale, and its
optional independence trace is D'V^-1D/scale. Both analytical quasi-likelihood
and upstream-style truncated trapezoidal integration are available.

## Verification

GNU Fortran 14.2.0, `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`, using all 255 library source units
compiled from scratch and linked into a static archive. The public umbrella
module was used by the tests and examples.

- 84 independent dense-equation references, across four links, seven fitting
  configurations and three datasets per configuration. The independent
  generator solves the estimating equations and association equation jointly;
  all 72 direct upstream statsmodels 0.14.6 fitting checks passed. In cases
  where the existing Fortran precision/right weighting differs from upstream,
  dense reference calculations are used.
- 264 ordinary/weighted fits, 264 QIC comparisons (including 72 direct upstream
  quadrature checks in the generator), 24 nonzero constrained fits and 48
  added-regressor/restriction score comparisons. Constrained prediction and
  QIC and the standalone QIC entry point are tested.
- 63,406 numerical comparisons; maximum scaled error 2.0898295201854509e-12
  (absolute error divided by 1+absolute reference).
- Positive, negative and mixed-sign Gaussian inverse means, offsets, negative
  Gaussian responses for log links, automatic and supplied starts, weight
  scaling, unit weights, reversed rows, covariance selection, rejection of
  malformed starts, invalid links and singular inverse predictions.
- 21 targeted regression executables (including the new suite) and nine
  examples passed; the final expanded new suite was rerun using the same clean
  build. The optional v0.413.0 historical GEE fixture archive was extracted
  for the historical runs but is not included in this reduced release.
- Re-running the generator produced a byte-identical fixture.

```sh
python tools/generate_gee_links_reference.py
python tools/verify_gee_links_gfortran.py
# After extracting the optional v0.413.0 historical GEE fixtures:
python tools/verify_gee_links_gfortran.py --regressions
```

The FPM, optimized and Windows builds and complete historical runtime suite
were not tested. The preexisting executable-stack linker warning remains.

## Translation scope and next priorities

The four added links translate actual upstream GEE functionality, using the
already translated inverse-link mathematics. The existing supplementary
precision-weight conventions are retained. This release does not add links
to AR(1), nested, stationary, unstructured or SCAD-regularized GEE. Remaining
binomial links (log-log, cauchit, identity, log and log-complement), noncanonical
links for the other GLM families, arbitrary distance functions, custom
dispersion, exposure, weighted score tests, weighted QIC and weighted
constrained fitting remain pending. Next: reuse the new link metadata and
working-moment machinery in the structured GEE solvers.
