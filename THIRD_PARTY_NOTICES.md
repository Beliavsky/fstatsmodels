# Third-party components and provenance

## SciFort modules (copied from the user's attached scifort-main.zip)

The following files were copied unchanged from the user-provided archive,
which identifies itself as MIT-licensed:

- `src/vendor/scifort/kinds.f90`
- `src/vendor/scifort/constants.f90`
- `src/vendor/scifort/math.f90`
- `src/vendor/scifort/linalg.f90`
- `src/vendor/scifort/linalg_svd.f90`
- `src/vendor/scifort/log_gamma.f90`
- `src/vendor/scifort/incomplete_gamma.f90`
- `src/vendor/scifort/incomplete_beta.f90`
- `src/vendor/scifort/normal.f90`
- `src/vendor/scifort/student_t.f90`

The SciFort MIT license is reproduced as `licenses/SciFort-MIT.txt`.
The attached original may contain additional provenance declarations in its
`THIRD_PARTY_LICENSES.md`, `CODE_PROVENANCE.md` and individual module headers;
users redistributing other SciFort files should check those records as well.

## New implementation

The `src/statsmodels*.f90` modules, including
`src/sarimax_state.f90` and `src/var.f90`, are new
Fortran implementations using the attached SciFort/NumPy numerical APIs and
public statistical formulas. They were not translated or copied from Python
statsmodels except for the explicitly attributed MacKinnon numerical tables
and STL algorithm adaptation below. Python statsmodels was used to generate reference test values.

Reference projects: https://www.statsmodels.org/ and
https://github.com/Beliavsky/scifort .

## Stationarity-test numerical tables

The ADF p-value polynomial coefficients and critical-value tables in
`src/tsa.f90` are transcribed from statsmodels 0.14.6
`statsmodels/tsa/adfvalues.py` (BSD-3-Clause license; copyright statsmodels
developers). Their provenance traces to MacKinnon (1994, 2010).
The original statsmodels BSD-3-Clause license must be retained; see
`licenses/statsmodels-BSD-3-Clause.txt`.

## Version 0.10.0: Vector autoregression

`src/var.f90` is a new Fortran implementation of standard VAR
estimation, forecasting, structural shock orthogonalization using a Cholesky
factor, forecast-error variance decomposition, and Wald/F Granger testing.
No Python statsmodels source code was copied for the VAR implementation.
Numerical reference comparisons were generated with Python statsmodels 0.14.6.
See `tools/reference_var.py` and `docs/CONTINUATION_0.10.0.md`.

## Version 0.11.0: Johansen critical values and VECM

`src/vecm.f90` independently implements the standard reduced-rank
Gaussian likelihood estimation and forecasting algorithms for Johansen tests
and vector error-correction models. Its **critical-value tables** (90%, 95%,
99%; trace and maximum-eigenvalue, deterministic orders -1, 0, 1, system size
up to 12) are numerical data adapted from the BSD-3-Clause licensed
`statsmodels/tsa/coint_tables.py` in statsmodels 0.14.6 (copyright statsmodels
contributors). The retained BSD-3-Clause license is
`licenses/statsmodels-BSD-3-Clause.txt`. The original tables document
MacKinnon-Haug-Michelis cointegration distributions and LeSage's
statsmodels-provenance table implementation. All non-table Fortran algorithms
are new implementations of published numerical methods. See
`docs/CONTINUATION_0.11.0.md`.

## Version 0.12.0: VECM inference and extended deterministic terms

The additional VECM equations, asymptotic covariance formulas, trend alignment
and Wald tests are independent Fortran implementations of standard reduced-rank
regression and likelihood results. The field names and reference conventions
parallel statsmodels 0.14.6. Python statsmodels and SciPy were used to generate
numerical reference fixtures; no additional Python code was copied.

## Version 0.13.0: Seasonal indicators, auxiliary VAR selection and joint Wald tests

Seasonal indicators, the auxiliary unrestricted-VAR information criteria,
and joint Wald covariance calculations are independently implemented from
published regression and econometric formulas. The API conventions and
reference values were verified against Python statsmodels 0.14.6; no additional
Python source code or numerical tables were copied. Reproducible fixtures are
in `tools/generate_test_vecm_seasonal.py` and `test/test_vecm_seasonal.f90`.

## Version 0.14.0: Cointegration-vector Wald and residual diagnostics

The new Wald and multivariate residual-diagnostic routines are independent
Fortran implementations of published econometric formulas and asymptotic
reference distributions. Numerical reference fixtures are generated using
Python statsmodels 0.14.6 and SciPy; no additional Python source code or
tables were copied. See `docs/CONTINUATION_0.14.0.md` and
`tools/generate_test_vecm_diagnostics.py`.


## Version 0.16.0: Restricted-null LR bootstrap critical values

The bootstrap-calibrated cointegration-space LR routine was independently
implemented in Fortran from reduced-rank regression and residual-bootstrap
principles. The deterministic Park-Miller generator, restricted-model fitting,
statistics and empirical quantiles are new code, not copied from statsmodels.
Numerical validation uses independent Python NumPy/SciPy matrix calculations
and statsmodels 0.14.6 fits. No new third-party source files or numerical
critical-value tables have been imported; existing license notices remain.

## v0.17.0 VECM likelihood-ratio additions

Adjustment-space and normalized-vector LR methods are independently coded
from published reduced-rank Gaussian likelihood equations, including
Johansen and Johansen–Juselius. Numerical tests refer to statsmodels
0.14.6, SciPy generalized eigenproblems and SciPy optimization; no
third-party source was copied into this addition.


## Version 0.18.0: Joint alpha/beta LR and weak-exogeneity bootstrap

The joint constrained-likelihood method and restricted-null residual
bootstrap are independent Fortran implementations of econometric formulas.
No new Python statsmodels implementation code or numerical tables are
reproduced. Independent reference values were calculated with Python
statsmodels 0.14.6 and SciPy (generalized eigensolvers and optimization).
See `docs/CONTINUATION_0.18.0.md` and
`tools/reference_vecm_joint_weak_bootstrap.py`.


### v0.19.0: joint VECM LR bootstrap
The restricted-null VECM bootstrap and indexed-alpha Wald interface are new
Fortran code following established multivariate Gaussian likelihood and
residual bootstrap methods. Tests compare with independent SciPy optimization
and statsmodels 0.14.6 unrestricted VECM estimation. No external Python
source has been copied into the implementation.

## v0.20.0 general adjustment-coefficient LR tests

The Gaussian concentrated-likelihood, analytic-gradient BFGS optimizer, and
null-constrained residual-bootstrap methods in `vecm.f90` are new
Fortran implementations of standard statistical methods. No third-party
source code is copied for this extension. Python statsmodels 0.14.6 and
SciPy were used independently to produce the regression test references;
see `tools/reference_vecm_alpha_lr.py`.

## Version 0.22.0: Fully coupled VECM restricted-null LR bootstrap

The bootstrap simulation, local Park–Miller generator, constrained profile
likelihood evaluation, and finite-sample empirical critical values use newly
written Fortran implementations of standard statistical methods. No new
third-party source or numerical table is copied. The tests independently
compare against Python statsmodels 0.14.6 and SciPy, using numerical
finite-difference optimization; see
`tools/reference_vecm_joint_linear_bootstrap.py` and
`docs/CONTINUATION_0.22.0.md`.

## Version 0.28.0: Stable constrained-VECM linear algebra

The QR-based affine-constraint projection, solve-based likelihood gradients, and
restriction diagnostics are independently written Fortran implementations of
standard numerical methods. No new third-party source files or data tables were
introduced. The numerical reference uses public NumPy/SciPy linear algebra and
previously validated Python statsmodels fixtures.

## v0.30.0 robust regression

`src/robust.f90` is newly written Fortran code implementing
classical Huber, Tukey and Hampel influence functions and published
H1/H2/H3 asymptotic covariance formulas. Python statsmodels 0.14.6 was
used as the numerical test oracle, not as a source of copied code.

## v0.31.0: quantile regression

`src/quantile.f90` independently implements IRLS quantile regression
and published kernel-density covariance/bandwidth formulas. Python statsmodels
0.14.6 was used solely as the numerical test reference. No additional
Python source, third-party tables, or external libraries are imported.
See `docs/CONTINUATION_0.31.0.md` and `tools/reference_quantreg.py`.

## Version 0.32.0: LOWESS and KDE

`src/nonparametric.f90` is an independent Fortran implementation
of standard local-linear LOWESS and fixed-bandwidth kernel density methods.
The public algorithms, bandwidth conventions and reference values were
compared to Python statsmodels 0.14.6, and the normal-reference constants are
mathematical numerical constants matching that implementation. No Cython or
Python statsmodels source code was copied. Retained third-party notices for
other modules are unchanged. See `tools/reference_nonparametric.py`.

## v0.33.0 kernel regression and multivariate KDE

The `kernel.f90` implementation is original MIT-licensed Fortran
source, with the public API and mathematical algorithms compared against
Python statsmodels 0.14.6 (BSD-3-Clause). The new code does not embed Python
statsmodels source or require Python at runtime.

## v0.35.0: Mixed-variable regression and KDE

The Gaussian, Aitchison–Aitken, and Wang–Ryzin product kernel formulas
are independently implemented in `kernel.f90`; this module
was not copied from Python statsmodels. Python statsmodels 0.14.6 was
used to generate frozen reference values (`tools/reference_kernel_mixed.py`).
See `docs/CONTINUATION_0.35.0.md` for numerical and API conventions.

## v0.36.0 conditional kernel density

`src/conditional_kde.f90` is an original MIT-licensed Fortran
implementation of product-kernel conditional density/CDF estimators and
conditional bandwidth selection based on published definitions. It reuses the
original kernel primitives in `kernel.f90`. Python statsmodels
0.14.6 is used solely for independent numerical comparisons. The pairwise
conditional CV-LS objective is implemented directly rather than copying the
0.14.6 `imse` pair-array behavior.

## Version 0.37.0: Probit and NB2 discrete regression

`discrete.f90` is a new independent implementation of the
Bernoulli Probit and negative-binomial NB2 log likelihoods, analytic scores,
BFGS optimization and observed-information inference, based on published
statistical formulas. No Python statsmodels source is reproduced. Numerical
references were generated with statsmodels 0.14.6 and SciPy using
`tools/reference_discrete.py`; the vendored SciFort routines remain subject
to their existing notices.

## Version 0.38.0: Ordered Logit and Ordered Probit

`src/ordered.f90` is original MIT-licensed Fortran, independently
implementing cumulative-logit and cumulative-probit proportional-odds
likelihoods, analytic scores, BFGS estimation, and observed-information
inference. It does not reproduce code from Python statsmodels. Numerical
fixtures were produced with statsmodels 0.14.6 using
`tools/reference_ordered.py`. Existing third-party notices still apply.

## Version 0.39.0: Zero-inflated Poisson and ZINB-2

`src/zero_inflated.f90` is an independent Fortran implementation
of public zero-inflated count-model likelihood formulas, analytic gradients,
BFGS optimization and full observed-information inference. No Python
statsmodels source code was copied. Python statsmodels 0.14.6 and SciPy are
used in `tools/reference_zero_inflated.py` solely to generate comparison
fixtures, including the independent numerical ZIP Hessian verification.

## Version 0.96.0: unit-root tests

`src/unitroot.f90` is an independent Fortran implementation of
Zivot–Andrews break-search regressions and the range unit-root record statistic.
The ZA Monte Carlo critical-value and p-value lookup table and the
Aparicio–Escribano–Sipols range-test simulation lookup table reproduce
numerical values distributed with statsmodels 0.14.6 (BSD-3-Clause).
The implementation attributes statsmodels, and the lookup tables follow
its numerical conventions. The original statistical publications should be
credited when citing these algorithms. Reference fixtures are produced
using statsmodels 0.14.6 by `tools/generate_unitroot_fixtures.py`.

## Version 0.97.0: Time-series trend / cycle filters

`src/filters.f90` is an independent MIT-licensed Fortran
implementation of the published Hodrick-Prescott penalized second-difference
trend estimator, Baxter-King symmetric band-pass weights, and
Christiano-Fitzgerald asymmetric random-walk weights. Python statsmodels
0.14.6 (BSD-3-Clause) is used solely for numerical reference fixtures in
`tools/generate_filters_fixtures.py`; no Python source has been copied.
For further details see `docs/CONTINUATION_0.97.0.md`.

## Version 0.98.0: Classical seasonal decomposition and STL

`src/seasonal.f90` implements moving-average seasonal
decomposition and a Fortran adaptation of the Cleveland et al. STL algorithm.
The STL implementation follows the BSD-3-Clause statsmodels 0.14.6 Cython
implementation by Kevin Sheppard (2019), which itself was adapted from the
original NETLIB Fortran STL routines. The statsmodels BSD-3-Clause notices
and disclaimers are preserved in `licenses/statsmodels-BSD-3-Clause.txt`.
Other original-package code remains under its existing licenses.
Numerical fixtures are generated using statsmodels 0.14.6.

- https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/tsa/stl/_stl.pyx
- Cleveland, Cleveland, McRae, and Terpenning (1990), *STL: A
  Seasonal-Trend Decomposition Procedure Based on Loess*.

## Version 0.99.0: Multiple seasonal-trend decomposition (MSTL)

`src/mstl.f90` implements the iterative MSTL algorithm following
`statsmodels/tsa/stl/mstl.py` (statsmodels 0.14.6). It reuses the
BSD-3-Clause-licensed STL numerical core in `seasonal.f90`.
Statsmodels MSTL adapts the multiple-seasonal decomposition described by
Bandara, Hyndman, and Bergmeir (2021), *MSTL: A Seasonal-Trend
Decomposition Algorithm for Time Series with Multiple Seasonal Patterns*.
The BSD-3-Clause license is retained in `licenses/`.
Python statsmodels and SciPy are used for the independent reference fixtures.

- https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/tsa/stl/mstl.py
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.tsa.seasonal.MSTL.html


## Version 0.100.0: STLForecast seasonal adjustment and forecast composition

`src/stl_forecast.f90` implements additive STL-based forecasting
following `statsmodels.tsa.forecasting.stl.STLForecast` (statsmodels 0.14.6).
The Fortran module composes existing STL/LOESS decomposition with an AutoReg,
SES, or Holt model or with externally supplied nonseasonal forecasts. Its
conditional AutoReg solver is an original MIT-licensed Fortran implementation.
The underlying STL implementation remains subject to its BSD-3-Clause
attribution; see the v0.98.0 notice. The Python statsmodels class is used for
independent numerical reference fixtures; no Python code is copied.

- https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/tsa/forecasting/stl.py


## Version 0.103.0: Modified proportional Denton temporal disaggregation

`src/denton.f90` independently implements the modified
proportional first-difference Denton method. Its banded Cholesky solver is
original Fortran code under the repository's MIT license. Python statsmodels
0.14.6 (BSD-3-Clause) is used for independent numerical fixtures and API
conventions; no Python implementation has been copied into the module.

- https://www.statsmodels.org/v0.14.6/generated/statsmodels.tsa.interp.denton.dentonm.html
- Denton (1971), Journal of the American Statistical Association.

## Version 0.105.0: Distance dependence and distance-covariance test

`src/dist_dependence.f90` is an independent, MIT-licensed Fortran
2008 implementation of distance covariance, distance correlation and dCov
independence tests following Székely, Rizzo and Bakirov (2007). Python
statsmodels 0.14.6 (BSD-3-Clause) is used to generate independent numerical
reference values and establish API/test conventions; no Python source code
is copied. The seedable Fortran permutation generator is an independently
implemented Park–Miller PRNG, not the NumPy random stream.

- https://www.statsmodels.org/stable/stats.html
- Székely, G. J., Rizzo, M. L., and Bakirov, N. K. (2007),
  *Measuring and testing dependence by correlation of distances*,
  Annals of Statistics 35(6), 2769–2794.

## Version 0.107.0: Nodewise regularized inverse covariance

`src/regularized_covariance.f90` independently implements the
nodewise LASSO estimator in Python statsmodels 0.14.6
(`statsmodels.stats.regularized_covariance`) under the repository's MIT
license. Python statsmodels (BSD-3-Clause) supplies API conventions and
numerical test fixtures; no Python source is copied into the Fortran module.
Python's default active-set solver does not reach a valid LASSO optimum on
13 of the benchmark cases; those cases use an independently converged
NumPy/coordinate-descent reference. The Fortran vector-penalty overload
is a documented extension.

- https://www.statsmodels.org/stable/_modules/statsmodels/stats/regularized_covariance.html

## Version 0.108.0: SIR, PHD and SAVE dimension reduction

`src/dimred.f90` is an independent, MIT-licensed Fortran 2008
implementation of Sliced Inverse Regression (Li 1991), Principal Hessian
Directions (Li 1992), and Sliced Average Variance Estimation, including
the Li-Zhu bias correction. Python statsmodels 0.14.6
(`statsmodels.regression.dimred`, BSD-3-Clause) supplied API and numerical
reference conventions, but no Python source was copied into the Fortran
module. The reference fixtures were generated by Python statsmodels.

- https://www.statsmodels.org/stable/generated/statsmodels.regression.dimred.SlicedInverseReg.html
- https://www.statsmodels.org/stable/generated/statsmodels.regression.dimred.PrincipalHessianDirections.html
- https://www.statsmodels.org/stable/generated/statsmodels.regression.dimred.SlicedAverageVarianceEstimation.html

### v0.109.0 covariance reduction

The `core.f90` estimator independently implements the
CovarianceReduction/CORE Wishart likelihood and gradient from
`statsmodels.regression.dimred`, following the algorithm of Cook and Forzani
(2008). The algorithms and numerical conventions were checked against
statsmodels 0.14.6 (BSD-3-Clause); no Python source was copied into the
Fortran implementation. Reference fixtures store generated numerical results.

## Version 0.110.0: regularized SIR / Grassmann dimension reduction

`src/dimred_regularized.f90` independently implements the penalized
Sliced Inverse Regression objective, analytic derivatives and a QR-retracted
Grassmann optimization based on standard formulas and the publicly described
`SlicedInverseReg.fit_regularized` behavior of statsmodels 0.14.6 (BSD-3-Clause).
Python statsmodels was executed to produce the committed reference fixture;
no Python source code was incorporated into the Fortran implementation.
See `docs/CONTINUATION_0.110.0.md` and the retained statsmodels BSD license.

### Inter-rater reliability numerical references (v0.111.0)

The independent Fortran `statsmodels_inter_rater` implementation follows
published formulas for Fleiss' kappa, Randolph's free-marginal kappa and
weighted/unweighted Cohen's kappa. The deterministic test fixtures were
computed with Python statsmodels 0.14.6 (BSD-3-Clause). No Python source was
incorporated. Reference: https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.inter_rater.cohens_kappa.html


## Lilliefors critical-value calibration data (v0.112.0)

`src/gof_tables.f90` contains the calibrated critical-value and
large-sample continuation coefficients transcribed from
`statsmodels/stats/_lilliefors_critical_values.py` in Python statsmodels
0.14.6, licensed under BSD-3-Clause. Original statsmodels project copyright
and license terms are reproduced in `licenses/statsmodels-BSD-3-Clause.txt`.
The corresponding hypothesis test algorithms in `src/gof.f90`
are independent Fortran implementations. Numerical reference outputs were
produced with statsmodels 0.14.6; generator `tools/reference_gof.py`.

## Version 0.115.0: Forward selection and regularized knockoff effects

The forward-selection rank statistics and penalized OLS effect scores in
`src/knockoff.f90` are original Fortran implementations of
standard regression algorithms compatible with the published
`statsmodels.stats.knockoff_regeffects` (statsmodels 0.14.6) conventions.
The reference generator uses Python statsmodels, scikit-learn and NumPy
without bundling their source or binary code into the Fortran library.
No new third-party Fortran code has been introduced. See
`docs/CONTINUATION_0.115.0.md` for limitations and numerical provenance.

## Version 0.118.0 — PSS cointegration critical values and p-value response surfaces

`src/pss_tables.f90` contains asymptotic critical values (90%,
95%, 99%, 99.9%) and fitted p-value polynomial coefficients from the
BSD-3-Clause-licensed statsmodels 0.14.6 source file
`statsmodels/tsa/ardl/pss_critical_values.py`, originally computed by simulation
for the Pesaran, Shin and Smith (2001) bounds test. The statsmodels BSD license
is retained in `licenses/statsmodels-BSD-3-Clause.txt`.
`src/ardl.f90` independently implements standard ARDL/UECM
least-squares, recursive forecasting, information-criterion order selection and
Wald restriction calculations. Reference fixtures were produced using
Python statsmodels 0.14.6. See `docs/CONTINUATION_0.118.0.md`.

## Categorical GEE numerical reference (v0.125.0)

`src/categorical_gee.f90` independently implements ordinal
and nominal categorical GEE estimating equations, with mathematical conventions
based on the default ordinal/nominal independent working covariance in Python
statsmodels 0.14.6. The tests compare against independently executed Python
statsmodels outputs; no Python source files or numerical tables were incorporated.
The source code is newly authored under MIT; statsmodels is distributed under
BSD-3-Clause (license retained in `licenses/statsmodels-BSD-3-Clause.txt`).

## Version 0.135.0: Jonckheere–Terpstra ordered-trend test

`src/jonckheere_terpstra.f90` is an independently written,
MIT-licensed Fortran implementation of the Jonckheere–Terpstra
statistical test and Kendall tie-adjusted asymptotic inference. The
public statsmodels 0.15 API and algorithm were consulted as a reference:
https://www.statsmodels.org/stable/_modules/statsmodels/stats/nonparametric.html
Python source was not copied. Reference fixtures independently enumerate
between-group observation pairs and use SciPy for checks.

## Version 0.138.0: nonparametric runs, sign and median tests

`src/runs.f90` independently implements published statistical
formulas. The reference fixture `test/fixtures/runs_reference.dat` was
computed using Python statsmodels 0.14.6 (BSD-3-Clause) and NumPy/SciPy;
no Python source files or calibration tables were copied into the module.
Fortran code is MIT-licensed; see its SPDX header.

## v0.149.0 — Leybourne–McCabe Monte Carlo critical-value tables

`src/leybourne.f90` contains two 65-point numerical tables of
simulated upper-tail percentiles and test-statistic critical values for
constant-only and constant-plus-trend Leybourne–McCabe stationarity tests.
These numerical data were transcribed from `statsmodels/tsa/_leybourne.py`
in statsmodels v0.15.0, copyright the statsmodels authors, BSD-3-Clause:
https://github.com/statsmodels/statsmodels/blob/v0.15.0/statsmodels/tsa/_leybourne.py .
The source's BSD-3-Clause license is provided in
`licenses/statsmodels-BSD-3-Clause.txt`. The surrounding Fortran test
algorithm is an independent implementation of the published method.

## Version 0.157.0: Engle-Granger cointegration test

`src/coint_tables.f90` contains numerical MacKinnon 1994
p-value response-surface coefficients and 2010 cointegration critical-value
coefficients transcribed from `statsmodels.tsa.adfvalues` (0.14.6),
BSD-3-Clause copyright statsmodels developers. Keep the original license
`licenses/statsmodels-BSD-3-Clause.txt`. The Engle-Granger first-stage
regression, residual ADF dispatch, diagnostics, and tests are new Fortran
implementations. The statistical sources are MacKinnon (1994, 2010).

## Version 0.168.0: Repeated-measures ANOVA

`src/anovarm.f90` uses an independent Fortran derivation of
balanced factorial orthogonal-contrast sums of squares. Numerical values
were generated using Python `statsmodels.stats.anova.AnovaRM` 0.14.6;
no Python implementation source or numerical tables were copied into the
new module. The Python project is BSD-3-Clause licensed, with notice kept
at `licenses/statsmodels-BSD-3-Clause.txt`.

## Version 0.200.0: GP covariance derivative adaptation (Apache-2.0)

`src/gp_exact.f90` includes a **modified adaptation** of the squared-exponential
value, first-derivative and cross-derivative covariance formulas from
`ots22/gpf/src/cov_sqexp.f90`, developed by the contributors to `ots22/gpf`,
at https://github.com/ots22/gpf (Apache License 2.0). The changes include
self-contained array interfaces, shape and error checking, correlated noise,
multidimensional derivative observations and dense conditioning. A copy of
its Apache-2.0 license is included in `licenses/gpf-Apache-2.0.txt`. The
modified file carries an attribution and change notice at the top. No NLopt,
LAPACK, or other GPF dependencies were incorporated.

The API of `lazy-fortran/fortgp` (Copyright 2025 lazy-fortran, MIT) informed
the design of the exact-GP utility and its known-answer test. No source code
from that project was copied or linked. Its license is reproduced for
reference in `licenses/fortgp-MIT.txt`. See https://github.com/lazy-fortran/fortgp.

The grouped nonstationary `src/process_regression.f90` is an independent
Fortran implementation of `statsmodels.regression.process_regression.ProcessMLE`
using standard public mathematical formulas; no code from the above GP
repositories is incorporated into that module.

## Version 0.201.0: projected-process sparse GP (Apache-2.0)

`src/gp_projected.f90` adapts the reduced-rank covariance representation,
Woodbury marginal likelihood, and inducing-point conditioning approach from
`ots22/gpf/src/gp_sparse.f90`, contributors to the Apache-2.0 `gpf` library:
https://github.com/ots22/gpf/blob/master/src/gp_sparse.f90. It is a modified,
self-contained implementation: arbitrary inducing locations, derivative
observations, heteroscedastic independent noise, stable Cholesky solves, full
predictive covariance and an independently implemented FITC diagonal correction.
The full Apache License 2.0 notice remains in `licenses/gpf-Apache-2.0.txt`,
and this file is marked with an SPDX license identifier and modification notice.
No LAPACK/NLopt dependencies or upstream library modules are included. The
Python/NumPy fixture generator independently constructs dense covariance
matrices; the Fortran implementation uses reduced systems.

## Version 0.202.0: Generalized least squares

`src/gls.f90` independently implements Gaussian generalized least squares
with supplied covariance matrices using the standard Cholesky whitening and
SVD least-squares formulas. Statsmodels 0.14.6 was used only as a numerical
reference to generate tests. **No external Fortran or Python source was
copied or adapted** in the new module. No additional runtime dependencies or
third-party license obligations are introduced.

## v0.222.0: GLMInfluence numerical reference

`src/glm_influence.f90` is an independent implementation of the generalized
linear-model influence formulas described by
`statsmodels.stats.outliers_influence.GLMInfluence` and
`statsmodels.genmod.generalized_linear_model.GLMResults.get_influence`.
Statsmodels 0.14.6 (BSD-3-Clause) is used only to produce deterministic
numerical reference fixtures. No Python or third-party source was copied.
The existing statsmodels BSD-3-Clause attribution file is retained at
`licenses/statsmodels-BSD-3-Clause.txt`.

## v0.223.0: Extreme-value copula numerical verification

`src/extreme_value_copula.f90` independently implements the public mathematical
Pickands dependence functions of the Huesler-Reiss, Tawn asymmetric logistic,
and asymmetric mixed extreme-value copulas. Python statsmodels 0.14.6
`statsmodels.distributions.copula.extreme_value` and `depfunc_ev`
(BSD-3-Clause, attributed via `licenses/statsmodels-BSD-3-Clause.txt`) were
used as numerical reference oracles and to establish the parameter conventions.
No Python source code or tables were copied into the Fortran implementation.
The Huesler-Reiss tail-density formula is algebraically stabilized relative
to direct evaluation of the Python expression. `scipy.optimize` was used only
for independent reference fitting; SciPy is not a Fortran runtime dependency.

## Version 0.224.0 — AR(1) GEE working correlation

`src/gee_ar1.f90` is independently written Fortran based on the published
Liang–Zeger generalized estimating-equations method and the usual AR(1)
tridiagonal precision identity. Its grid-based Pearson residual moment
convention and results are tested against
`statsmodels.genmod.cov_struct.Autoregressive(grid=True)` in Python
statsmodels 0.14.6 (BSD-3-Clause). No Python implementation was copied.
The reference Python package license is retained in
`licenses/statsmodels-BSD-3-Clause.txt`.


## Version 0.229.0: Kernel-adjusted marginal survival

`src/kernel_survival.f90` is independently written in Fortran following
Zeng (2004), DOI 10.1214/009053604000000508, and the algorithm and numerical
conventions of statsmodels 0.14.6 (`duration/survfunc.py` and
`duration/_kernel_estimates.py`, BSD-3-Clause). The reference generator
uses statsmodels and an independent NumPy risk-mask calculation. The
upstream license remains in `licenses/statsmodels-BSD-3-Clause.txt`.


## Version 0.230.0: Kernel-adjusted competing-risk cumulative incidence

The cumulative incidence routines in `src/kernel_survival.f90` are
independently implemented following the algorithm and API of statsmodels
0.14.6 (`duration/survfunc.py` and `duration/_kernel_estimates.py`,
BSD-3-Clause), the grouped Aalen–Johansen recursion and Zeng (2004).
The reference generator uses statsmodels and an independent NumPy
risk-mask calculation. The upstream license is retained in
`licenses/statsmodels-BSD-3-Clause.txt`.


## Version 0.231.0: Elastic-net regularized Cox regression

`phreg_fit_regularized` in `src/duration.f90` is independently written
Fortran implementing the mathematical objective and interface of
statsmodels 0.14.6 `PHReg.fit_regularized` (`duration/hazard_regression.py`,
`base/elastic_net.py`, BSD-3-Clause), using a proximal Newton algorithm
with coordinate soft thresholding and full KKT checks. Statsmodels and
SciPy are used for numerical reference generation, not at runtime. The
upstream license remains in `licenses/statsmodels-BSD-3-Clause.txt`.


## Version 0.232.0: Weighted and stratified survival tests

The extended `survdiff` in `src/duration.f90` independently implements the
weighted hypergeometric risk-set statistics and interface of statsmodels
0.14.6 `duration/survfunc.py` (BSD-3-Clause), with a sorted sweep and
generalized Fleming–Harrington weights. Python statsmodels, NumPy and SciPy
are used solely for reference generation. The retained upstream license is
`licenses/statsmodels-BSD-3-Clause.txt`.


## Version 0.233.0: Cox residual diagnostics and cluster covariance

`phreg_diagnostics` and clustered `phreg_fit` in `src/duration.f90`
independently implement Cox martingale, Schoenfeld and score residuals and
CR0 inference following statsmodels 0.14.6 `duration/hazard_regression.py`
(BSD-3-Clause), with corrected risk-set and tie handling. Python
statsmodels, NumPy and SciPy are used for reference generation. See the
retained upstream license in `licenses/statsmodels-BSD-3-Clause.txt`.

## Version 0.243.0: binomial rejection regions and equivalence power

The four new proportion functions implement binomial-tail inversion and
normal-based TOST power independently from the statistical formulas.
They reuse the already bundled MIT-licensed SciFort incomplete-beta,
normal and logarithmic routines listed above. Python statsmodels 0.14.6
and SciPy were used to generate and compare numerical reference values.

## Version 0.244.0: Multiple-sample proportion tests

The new omnibus and pairwise tests use the standard Pearson chi-square
formula and independent binomial score tests, with the existing Fortran
multiple-testing implementation. The APIs correspond to statsmodels 0.14.6
`statsmodels.stats.proportion`; its Python implementation is used for
reference checks. The reference generator also uses exact rational
arithmetic and SciPy distribution tails. No new third-party Fortran code
is copied or required.

## Version 0.245.0: Grouped kernel covariance

`src/kernel_covariance.f90` independently implements the grouped
kernel covariance formula and bandwidth rule described in
`statsmodels.stats.correlation_tools` (statsmodels 0.14.6, BSD-3-Clause;
see `licenses/statsmodels-BSD-3-Clause.txt`). The Fortran implementation
factors pair sums into group summaries and uses log-space weights.
Python statsmodels and independent pair enumeration are used for
reference tests. See `docs/CONTINUATION_0.245.0.md`.

## Version 0.246.0: Ordinary NB-P regression

The new ordinary NB-P likelihood, score and information paths in
`src/truncated_negbin.f90` independently implement the negative binomial
likelihood corresponding to statsmodels 0.14.6 `NegativeBinomialP`. They
reuse existing Fortran optimization and SciFort special-function routines.
Python statsmodels, SciPy and mpmath are used for reference checks only.
No new third-party Fortran source is copied or required.

## Version 0.262.0 — nested GEE working correlation

`gee_nested_fit` in `src/gee.f90` is independently written Fortran using the
nested variance-component moment equations documented in
`statsmodels.genmod.cov_struct.Nested`. The implementation uses hierarchical
prefix sums and rank-one inverse updates instead of the Python dense pair
matrix. Reference generation uses the BSD-3-Clause statsmodels 0.14.6
implementation as a numerical comparison where its assumptions apply.
See `licenses/statsmodels-BSD-3-Clause.txt`.

## Version 0.278.0: Grouped regression

`src/oneway_ls.f90` independently implements grouped regression and
coefficient-equality tests corresponding to statsmodels
`sandbox.regression.onewaygls.OneWayLS` (0.14.6), using existing Fortran
OLS/WLS and standard statistical formulas. Statsmodels and SciPy supply
reference values in `tools/generate_oneway_ls_reference.py`. No Python
implementation source is copied.

## Version 0.279.0: Kernel ridge regression

`src/kernel_ridge.f90` independently implements kernel ridge regression
corresponding to statsmodels `sandbox.regression.kernridgeregress_class.GaussProcess`
(0.14.6), using the upstream RBF scale and default ridge convention and
standard linear algebra formulas. Statsmodels, NumPy and SciPy are used
by `tools/generate_kernel_ridge_reference.py` for numerical references. No
Python implementation source is copied.

## Version 0.280.0: Orthogonal-series density estimation

`src/density_orthopoly.f90` independently implements the orthogonal
projection density estimator described by Josef Perktold in statsmodels
`sandbox.nonparametric.densityorthopoly` (BSD-licensed, version 0.14.6),
using its Fourier, Chebyshev and Hermite basis conventions. It adds the
Legendre basis, explicit change-of-variables density Jacobians, least-squares
cross-validation and positive-part normalization. The numerical reference
generator uses statsmodels, NumPy and SciPy. No Python implementation source
is copied.

## Version 0.281.0: Maximum product-of-spacings estimation

`src/maximum_spacing.f90` independently implements the objective of
`statsmodels.sandbox.distributions.estimators.logmps` and `fit_mps`
(statsmodels 0.14.6, Josef Perktold, BSD). The optional multiplicity-weighted
tie convention follows SciPy's generalized product-spacing objective.
The Moran test uses the Cheng and Stephens (1989), Biometrika 76, 385–392,
approximation with exact Dirichlet null moments. Sorting, small SPD inversion
and incomplete gamma routines are reused from this project's `iv_gmm.f90`.
No third-party Python implementation source is copied.

## Version 0.282.0: Binned continuous-distribution fitting

`src/binned_distribution.f90` independently implements the multinomial
likelihood and minimum-distance criteria of `fitbinned` and `fitbinnedgmm`
in statsmodels `sandbox.distributions.estimators` (0.14.6, Josef Perktold,
BSD). The legacy weights reproduce upstream; two-step inverse-probability
weights and multinomial covariance are added. Stable exponential differences,
Cholesky and chi-square tails use the bundled SciFort implementation. The
reference generator uses NumPy, SciPy and statsmodels. No third-party Python
implementation source is copied.

## Version 0.283.0: Transformed continuous distributions

`src/transformed_distribution.f90` independently implements the continuous
change-of-variables distribution constructions in statsmodels
`sandbox.distributions.extras.Transf_gen` and `TransfTwo_gen` (0.14.6,
Josef Perktold, BSD). Adds analytic monotone density, clipped inverse
branches, log-domain probabilities, inferred support and quantile inversion.
The numerical reference generator uses NumPy, SciPy and statsmodels.
No third-party Python implementation source is copied.

## Version 0.284.0: Azzalini skew distributions

`src/skew_distributions.f90` independently implements the distribution
definitions of `SkewNorm_gen` and `ACSkewT_gen` in statsmodels
`sandbox.distributions.extras` (0.14.6, BSD). The skew-t distribution is
due to Azzalini and Capitanio (2003), JRSS B 65, 367–389. Numerical
probability integration and analytic moments are independently implemented;
normal and Student t special functions are reused from bundled SciFort.
Gamma random sampling follows Marsaglia and Tsang (2000), ACM TOMS 26,
363–372. The reference generator uses SciPy and statsmodels. No third-party
Python implementation source is copied.

## Panel regression (v0.286.0)

`src/panel_regression.f90` is an independent MIT implementation of panel
regression mathematics motivated by statsmodels 0.14.6
`statsmodels.sandbox.panel.panelmod` (`PanelModel`, `repanel_cov`) and the
standard within/between variance-component estimators. It reuses the
existing Fortran OLS and sandwich routines. No upstream Python source was
copied into the implementation. The Python reference generator uses
statsmodels OLS/GLS, sandwich covariance and the bundled Grunfeld dataset,
plus NumPy and SciPy for independent numerical reference calculations.
The statsmodels dataset is used to generate a small regression fixture.

## Panel AR(1) regression (v0.287.0)

`src/panel_ar1.f90` is an independent MIT implementation of panel AR(1)
regression motivated by `statsmodels.sandbox.regression.ar_panel.PanelAR1`
in statsmodels 0.14.6 and standard Cochrane–Orcutt and Prais–Winsten
transformations. It uses the existing SciFort SVD and distribution
utilities. No Python implementation source is copied. The reference
generator uses NumPy, SciPy and statsmodels OLS/GLS and the upstream
conditional objective.

## Short-panel feasible GLS (v0.288.0)

`src/short_panel_gls.f90` is an independent MIT implementation of the
mathematics of `statsmodels.sandbox.panel.panel_short.ShortPanelGLS` and
`ShortPanelGLS2` (statsmodels 0.14.6), extended with Gaussian conditional
second-moment updates for unbalanced panels. It reuses existing SciFort
SVD and distribution routines. No upstream Python source was copied.
The reference generator uses NumPy, SciPy and the upstream statsmodels
GLS, ShortPanelGLS and ShortPanelGLS2 implementations for comparisons.

## Information-theoretic statistics (v0.289.0)

`src/infotheo.f90` is an independent MIT implementation of standard discrete
information-theoretic measures motivated by `statsmodels.sandbox.infotheo`
(statsmodels 0.14.6). No upstream Python implementation source was copied.
The reference generator uses mpmath, NumPy, SciPy and working upstream
Shannon, mutual-information and equal-frequency binning routines.

## Continuous-time diffusion models (v0.290.0)

`src/diffusion.f90` is an independent MIT implementation of standard scalar
SDE transition and fitting formulas motivated by
`statsmodels.sandbox.tsa.diffusion` (statsmodels 0.14.6). No upstream Python
implementation source was copied. The reference generator uses SciPy and
NumPy and compares the OU transition formula to upstream `OUprocess`.

## Compound Poisson and Merton jump diffusions (v0.291.0)

`src/jump_diffusion.f90` is an independent MIT implementation of standard
compound-Poisson and Merton Gaussian-jump process formulas, motivated by
`statsmodels.sandbox.tsa.diffusion.CompoundPoisson` and
`statsmodels.sandbox.tsa.diffusion2.JumpDiffusionMerton` (statsmodels 0.14.6).
No upstream Python implementation source was copied. The Poisson sampler
uses the transformed rejection algorithm described by W. Hoermann (1993).
Reference tests use NumPy and SciPy.

### Continuous dependence measures (v0.297.0)

`src/mv_measures.f90` is an independent MIT implementation of the Gaussian KDE
and histogram information estimators described in statsmodels
`sandbox.distributions.mv_measures` (statsmodels 0.14.6, BSD-3-Clause).
The reference generator imports statsmodels and SciPy for comparisons; neither
is required by the Fortran library at runtime. No upstream source code is copied.


## Version 0.299.0: Mixture and clipped distributions

`src/otherdist.f90` independently implements the mixture and clipping
constructions described by Josef Perktold in statsmodels
`sandbox.distributions.otherdist` (0.14.6, BSD-3-Clause), using standard
probability formulas. The Fortran implementation adds normalized finite
truncation, log-domain tails, generalized quantiles, component sampling,
and explicit point-mass methods. The reference generator uses SciPy, NumPy
and statsmodels. No upstream Python implementation source is copied.

## Version 0.302.0: Functional-form specification tests

`src/functional_form.f90` independently implements the kernel residual-product
statistic described by `TestFForm` in statsmodels
`sandbox.nonparametric.kernel_extras` (0.14.6, BSD-3-Clause) and standard Mammen
wild-bootstrap formulas. It uses symmetric full-sample category counts,
log-domain pair weights, bandwidth grid search and model-refitting callbacks.
The reference generator cross-checks upstream statistic evaluations. No
upstream Python source is copied into the Fortran implementation.

## Version 0.304.0: Multivariate elliptical distributions

`src/mv_elliptical.f90` independently implements standard multivariate normal
and Student-t distribution formulas, motivated by Josef Perktold's classes in
`statsmodels.sandbox.distributions.mv_normal` (statsmodels 0.14.6, BSD-3-Clause).
No upstream Python source is copied. The reference generator imports
SciPy, NumPy, mpmath and statsmodels.

## Version 0.305.0: Multivariate elliptical distribution fitting

`src/mv_elliptical_fit.f90` is an independent implementation of Gaussian MLE
and the normal-gamma latent-scale EM/ECME algorithm, extending the existing
`statsmodels.sandbox.distributions.mv_normal` distribution interfaces. No
third-party source code or numerical tables were added. The reference
generator uses NumPy and SciPy (joint likelihood optimization and density
evaluation).

## Version 0.349.0: deterministic minimum covariance determinant

`src/robust_covariance.f90` implements the DetMCD algorithm using published
statistical formulas and the algorithm structure in
https://www.statsmodels.org/dev/_modules/statsmodels/robust/covariance.html .
The upstream statsmodels BSD-3-Clause license is retained in
`licenses/statsmodels-BSD-3-Clause.txt`. See the continuation notes for references,
including Hubert, Rousseeuw and Verdonck (2012), and details of the independent
NumPy/SciPy reference generator.

## Version 0.350.0: deterministic S covariance

The independent Fortran implementation in `src/robust_covariance.f90` follows
the algorithm structure of `statsmodels.robust.covariance.CovDetS` and Hubert,
Rousseeuw, Vanpaemel and Verdonck (2015), DOI: 10.1016/j.csda.2014.07.013.
The statsmodels BSD-3-Clause license is retained in `licenses/`. The reference
generator uses NumPy/SciPy and statsmodels MAD; see `docs/CONTINUATION_0.350.0.md`.

## Version 0.352.0: deterministic S regression

`src/resistant_linear_model.f90` is an independent numerical implementation
following the algorithm in `statsmodels.robust.resistant_linear_model.RLMDetS`
(BSD-3-Clause, see `licenses/statsmodels-BSD-3-Clause.txt`), and Salibian-Barrera
and Yohai (2006). See `docs/CONTINUATION_0.352.0.md` for the mathematical
references, interface changes and independent reference calculations.

## Version 0.353.0: deterministic MM regression

The independent numerical implementation `rlm_det_smm` in
`src/resistant_linear_model.f90` follows the two-stage algorithm of
`statsmodels.robust.resistant_linear_model.RLMDetSMM` (BSD-3-Clause, see
`licenses/statsmodels-BSD-3-Clause.txt`). See `docs/CONTINUATION_0.353.0.md`
for the sources, interface differences and reference calculations.


## Version 0.359.0: multicollinearity diagnostics

`src/multicollinearity.f90` follows the numerical definitions and null-space
classification of the BSD-3-Clause statsmodels development module
`statsmodels.stats.multicollinearity`, authored by Josef Perktold. Consulted:
https://www.statsmodels.org/dev/_modules/statsmodels/stats/multicollinearity.html .
The original statsmodels BSD-3-Clause license is retained in
`licenses/statsmodels-BSD-3-Clause.txt`. The Fortran numerical implementation
uses independent scaling and cyclic Jacobi sweeps. See
`docs/CONTINUATION_0.359.0.md` for numerical differences, references and tests.

## Version 0.360.0: general ARMA innovations estimation

`src/innovations_estimator.f90` and `src/armax_gls.f90` implement the numerical
method described by Brockwell and Davis (2016), section 5.1.3, and upstream
statsmodels PR #11229, https://github.com/statsmodels/statsmodels/pull/11229/files
(BSD-3-Clause, `licenses/statsmodels-BSD-3-Clause.txt`). The independently
implemented Fortran pivoted solve and scaled covariance calculations are
explained in `docs/CONTINUATION_0.360.0.md`.


## Version 0.361.0: covariance variance flooring and multivariate least squares

Independent numerical implementations in `src/correlation_tools.f90` and
`src/multivariate_ls.f90` follow the corresponding statsmodels algorithms
(BSD-3-Clause, `licenses/statsmodels-BSD-3-Clause.txt`). Consulted upstream
sources are listed in `docs/CONTINUATION_0.361.0.md`. The shared SVD and
regression hypothesis routines are existing project code.

## Version 0.364.0: exact binomial confidence intervals

`src/proportion.f90` independently implements the probability-ordered test
and inversion described by statsmodels `proportion_confint` and SciPy
`binomtest`, including the latter's relative probability tie tolerance.
The interval-hull breakpoint algorithm is a new numerical implementation
of test inversion; no Python source was copied. References:
https://www.statsmodels.org/stable/generated/statsmodels.stats.proportion.proportion_confint.html
and https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.binomtest.html.
SciPy and statsmodels were used for numerical reference calculations.

## Treatment-effect target groups and propensity clipping (v0.365.0)

Independent Fortran implementation of upstream statsmodels treatment-effect
formulas (PR #10233 and `ps_bounds` API). No Python source copied. References:
https://github.com/statsmodels/statsmodels/pull/10233 and
https://github.com/statsmodels/statsmodels/blob/main/statsmodels/treatment/treatment_effects.py .
Independent references use Python statsmodels 0.14.6 Logit and NumPy/SciPy.

## Probit treatment selection (v0.367.0)

Independent implementation of Probit selection and joint estimating-equation
inference, following the statsmodels TreatmentEffect notebook and score-based
GMM formulation (BSD-3-Clause, `licenses/statsmodels-BSD-3-Clause.txt`).
https://www.statsmodels.org/stable/examples/notebooks/generated/treatment_effect.html
Existing Fortran likelihood and derivative routines are reused. No Python
source copied. Numerical references use statsmodels 0.14.6 and SciPy.

## v0.372.0: robust positive-response GLM covariance

Independent Fortran implementation of GLM observed-information sandwich
formulas verified against the installed BSD-licensed statsmodels 0.14.6
`genmod.generalized_linear_model.GLM.hessian_factor`, `score_factor`,
`stats.sandwich_covariance` and `base.covtype.get_robustcov_results`.
The Python reference generator calls these upstream APIs. No upstream Python
source code was copied into the Fortran implementation; the existing
Fortran cluster aggregation kernel is reused.

## v0.373.0: weighted positive-response GLM regularization

Independent extension of the existing Fortran fixed-dispersion GLM solver to
translate observation weighting in statsmodels `GLM.fit_regularized`, using
weighted family deviance, score and expected-information formulas. Numerical
references use statsmodels 0.14.6 and SciPy's constrained optimization and
root solvers. No upstream Python source code was copied into Fortran.
https://www.statsmodels.org/v0.14.6/generated/statsmodels.genmod.generalized_linear_model.GLM.fit_regularized.html
