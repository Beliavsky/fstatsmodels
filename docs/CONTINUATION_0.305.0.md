# Continuation 0.305.0 — Multivariate Gaussian and Student-t fitting

New module `src/mv_elliptical_fit.f90` implements weighted Gaussian MLE and
Student-t location, shape and degrees-of-freedom fitting. This is an
independent extension of the distribution interfaces in statsmodels
`sandbox.distributions.mv_normal`, not a direct translation of an upstream
fitting routine. No external linear algebra library is required.

## Usage

```fortran
use statsmodels, only : mv_elliptical_fit_results, mvnormal_fit, mvt_fit, &
    mv_elliptical_fit, mv_fit_success
! x has shape (nobs,p), weights has length nobs, real(real64).
type(mv_elliptical_fit_results) :: normal, student, fixed
normal = mvnormal_fit(x)
student = mvt_fit(x) ! estimate df, starting at 8
fixed = mvt_fit(x,df=4.0_dp,weights=weights,regularization=0.05_dp)
if (.not. student%converged) error stop 'fit failed'
print *, student%df, student%location, student%shape
print *, student%model%cov() ! actual covariance, only defined when df>2
print *, student%model%logpdf(x)
```

`mvnormal_fit(x,weights,regularization)` fits a Gaussian distribution.
`mvt_fit(x,df,estimate_df,weights,regularization,maxiter,tol,df_bounds)`
fits a Student-t. Providing `df` fixes it unless `estimate_df=.true.`;
omitting df estimates it unless `estimate_df=.false.`. The default starting
or fixed df is 8. The generic `mv_elliptical_fit` takes the same arguments;
its default without df or `estimate_df=.true.` is the Gaussian model.
Positive infinite df means Gaussian if df estimation is disabled.
Fixed finite df must be at least 1e-6. The default estimation interval is
[0.2,200], and user bounds must be within [1e-6,1e6]. Initial values outside
the interval are clipped. A bound optimum is reported by `df_at_bound`.
The default maximum iteration count is 1000 and tolerance is 1e-8.

## Estimation and regularization

The Gaussian estimator uses the weighted mean and weighted scatter divided
by the sum of weights (MLE, not the unbiased covariance denominator).
Weights must be finite, nonnegative, and have positive representable sum.
Zero-weight rows are ignored completely, even when their entries are NaN.
Positive-weight rows must be finite. Fractional weights are allowed; integer
frequency weights are equivalent to row replication. The weighted likelihood
is the sum of weights times log densities, rather than a likelihood rescaled
to the number of input rows.

For Student-t fitting with p dimensions, EM uses the latent precision
expectation tau_i = (df+p)/(df+delta_i), where delta_i is the squared
Mahalanobis distance in the current shape metric. The new location is the
mean weighted by observation weights times tau_i. The shape update divides
the corresponding weighted scatter by the sum of the *observation weights*,
not the sum of weights times tau_i. This estimates shape, not covariance;
when df>2 the covariance equals shape*df/(df-2). The `model` object reports
undefined moments as NaN.

When df is free, an ECME step searches for maxima of the observed likelihood
conditional on the new location and shape. It brackets roots of the analytic
log-df score on a log-spaced grid and compares them with interval endpoints.
The search is local overall and the finite bracket grid cannot guarantee
finding all stationary points. Gamma-ratio, digamma and log1p calculations
avoid loss of accuracy for large df. The objective must not materially
decrease; the iterations stop on small parameter and objective changes.

`regularization=r` must satisfy 0<=r<1. The coordinates are centered and
scaled by their weighted marginal standard deviations before fitting. In
these coordinates the shape update is (1-r)*scatter+r*I, maximizing the
penalized average log likelihood

    (1-r)*average_loglike - r/2*(logdet(S)+trace(inv(S)))

where S is the standardized shape. In original coordinates the fixed target
is the diagonal matrix of initial weighted marginal variances. If a coordinate
is constant and r>0, its scale is its absolute value (or one if zero); this
fallback is not translation equivariant for constant coordinates. This
regularization can permit estimation when the unregularized scatter is
singular or when n<=p. Numerically singular matrices may still be rejected.
The procedure uses Cholesky factorizations and triangular solves, without
explicitly forming an inverse. AIC/BIC are NaN for penalized fits; ordinary
AIC/BIC use the weighted log likelihood and sum of weights as the sample size
(appropriate for frequency weights, not arbitrary survey weights).

## Results and diagnostics

`mv_elliptical_fit_results` contains `model`, `location`, `shape`, `df`,
`loglike`, `aic`, `bic`, `posterior_weights`, `nobs`, `npositive`, `nparams`,
`weight_sum`, `regularization`, `estimated_df`, `df_at_bound`, `converged`,
`iterations`, and `status`. Posterior weights contain latent precisions,
not the supplied observation weights or outlier probabilities. They are 1
for Gaussian positive-weight rows and 0 for excluded rows.

`loglike_history`, `objective_history`, and `df_history` include the starting
point and every accepted iteration. Objective history is in standardized
coordinates, with the above penalty; likelihood history is the unpenalized
weighted log likelihood in the input coordinates. Gaussian fitting is
closed-form and reports zero iterations. Status codes are `mv_fit_success`
(0), `mv_fit_budget` (1; iteration budget exhausted or no acceptable further
update), `mv_fit_invalid` (2), and `mv_fit_singular` (3). The last valid iterate
may be returned on failure; check status/convergence before using it. There
is no parameter standard-error calculation yet. A converged local optimum
need not be the global optimum, and an upper-bound Student-t fit is not
identical to the Gaussian limit.

## Reference verification

- `tools/generate_mv_elliptical_fit_reference.py` independently optimizes
  the likelihood in Python using NumPy/SciPy. The fixture includes 74 fits
  covering different dimensions, Gaussian and Student-t samples, outliers,
  weighted and unweighted samples, fixed/free df and regularization.
- `test/test_mv_elliptical_fit.f90` checks all 74 reference fits, including
  26 estimated-df and 48 weighted cases. Eight estimated-df fits land on
  interval bounds. Across 1,687 accepted EM/ECME iterations and 9,492 scalar
  comparisons, the maximum scaled numerical discrepancy is 1.6333789e-8;
  maximum scaled df error is 6.9452568e-9 and maximum scaled likelihood error
  is 2.2632073e-10. Tests also check weight replication, invalid inputs,
  singular shapes, the Gaussian limit, unit scaling and convergence histories.
- `example/mv_elliptical_fit_example.f90` compares Gaussian and Student-t
  fits to a heavy-tailed sample and demonstrates fixed-df regularized fitting.
- `python tools/verify_mv_elliptical_fit_gfortran.py --all --jobs 4` verifies
  the complete source tree. Use `--regressions` for related earlier runtime
  tests; older omitted reference fixtures must be restored or regenerated.

## Suggested next development

Implement finite multivariate Gaussian mixture estimation by EM, building on
these elliptical distribution objects and the previous mixture-distribution
infrastructure. Include multiple deterministic/seeded initializations,
log-sum-exp responsibilities, diagonal/full/tied/spherical covariance options,
regularization, prediction of component probabilities, simulation and AIC/BIC.
This is an independent extension of the sandbox mixture interfaces rather than
an exact upstream model port.

## Build and regression verification

GNU Fortran 14.2 with runtime checking enabled: all 226 library source units
and 635 test/example source files compiled or were reused. The new test and
example passed, as did all six selected earlier runtime regression suites
(elliptical distributions, multivariate probability, multivariate covariance,
multivariate mean, copulas and extreme-value copulas). FPM was not available.
The linker emitted a pre-existing executable-stack warning. The reduced archive
preserves the files in the v0.304.0 reduced archive plus the seven new files;
older omitted reference fixtures are listed in OMITTED_PREVIOUS_FIXTURES.txt.
