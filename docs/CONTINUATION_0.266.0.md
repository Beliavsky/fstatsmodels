# v0.266.0: GEE quasi-likelihood information criteria

Implements the model-selection functionality of `GEE.qic` and `GEEResults.qic`
in statsmodels 0.14.6. See Pan (2001), "Akaike's information criterion in
 generalized estimating equations", Biometrics 57, 120–125,
 doi:10.1111/j.0006-341X.2001.00120.x.

## Interface

```fortran
use statsmodels, only : gee_fit, gee_results, gee_qic, gee_qic_results
! x includes any desired intercept.
fit = gee_fit(y,x,groups,family="poisson",cov_struct="exchangeable")
criteria = fit%qic(y,x,scale=1.0_dp)
if (criteria%status /= 0) error stop criteria%message
print *, criteria%ql, criteria%qic, criteria%qicu
```

The type-bound method is inherited by nested, unstructured and stationary
GEE; AR(1), independence and exchangeable return the base result type. The
arguments `y` and `x` must be the original responses and design in the same
row order as the fit. The result's stored fitted means account for the
original offset without supplying it again. The method cannot independently
verify the contents/order of the supplied design. The optional `cov_type`
selects `robust`, `naive`, or `bias_reduced`; the default is the fitted
covariance type. Bias-reduced covariance must have been computed and be
available. With fewer than two independent groups, only naive covariance
can be used. Penalized GEE is intentionally rejected (different effective
model dimension); categorical GEE has a separate result type and is not
covered.

Standalone interface:

```fortran
criteria = gee_qic(y,x,mu,cov_params,family,scale, &
    trace_method="statsmodels")
```

Here `mu` contains fitted means for the supplied design/response; the
covariance is an externally supplied coefficient covariance, and `scale`
is mandatory. It must be finite and strictly positive. The covariance must
have shape `(p,p)` and be finite; it is the caller's responsibility to supply
a statistically appropriate covariance (the standalone routine does not
check positive semidefiniteness). Gaussian identity, Bernoulli-logit, and
Poisson-log canonical links are supported. Binomial requires 0/1 responses
and strictly interior means, and Poisson requires nonnegative integer
responses and strictly positive means. Extremely large inputs must have
representable intermediate arithmetic, including covariance rescaling.

Result fields: `ql`, `qic`, `qicu`, `trace_penalty`, `scale`, `scale_supplied`,
`nobs`, `df` (number of design columns), `n_step` (zero for exact calculation),
`trace_method`, `cov_type`, `status`, `message`. Status zero indicates success;
status one indicates invalid input/unavailable covariance; status two
indicates detected nonfinite arithmetic. Invalid criteria are quiet NaNs.

## Numerical definitions and compatibility

The saturated-normalized quasi-likelihood is the negative of half the
unit deviance divided by common dispersion `phi`:

```
Gaussian: Q = -sum((y-mu)**2)/(2*phi)
Bernoulli: Q = sum(y*log(mu)+(1-y)*log(1-mu))/phi
Poisson:   Q = sum(y*log(mu/y)-(mu-y))/phi
```

For Poisson y=0 the contribution is `-mu/phi`. The implementation uses a
logarithm series near zero Bernoulli probabilities and a dedicated series
for `z-log(1+z)` near saturated Poisson means. The exact formulas avoid the
truncated trapezoidal integration used by statsmodels and the corresponding
quadrature approximation error. Exact `Q` is the default. If `n_step` is
supplied (2 through 1000000), reproduce the upstream trapezoid path from
`g=-0.99999` to `g=1` for comparison (1000 points is its default). At the last
node we use the supplied mean directly to avoid cancellation to a zero
Poisson mean; binomial variance is clipped as in statsmodels. Extreme cases
may differ slightly from the upstream arithmetic. Use exact QL in preference
to this compatibility mode for ordinary computation.

```
QIC  = -2*Q + 2*trace(Omega*C)
QICu = -2*Q + 2*p
D    = diag(dmu/deta)*X
```

`C` is the supplied or selected coefficient covariance. The default
`trace_method="statsmodels"` uses `Omega = D^T D / phi`, exactly the trace
convention in statsmodels 0.14.6. `trace_method="independence"` instead uses
`Omega = D^T diag(1/V(mu)) D / phi`, the inverse independence-information
covariance in the canonical GEE formulation. For the three supported canonical
links, the derivative equals the unscaled variance function. The two trace
conventions agree for Gaussian identity but not generally for the other two
families. Do not mix conventions when ranking models. `trace_penalty` returns
the trace before multiplication by two. Design-column scaling and matching
covariance transformation preserve the trace under changes of coefficient
units; no n-by-n working matrices are constructed. The exact computation is
O(n*p^2) time and O(n*p+p^2) workspace.

QIC compares models fitted to identical responses/observations with the same
family, scale, trace method and covariance convention; QICu is intended for
mean-model selection, not working-correlation selection. Smaller values are
preferred; the absolute values depend on quasi-likelihood normalization and
should not be compared with ordinary AIC. For unknown dispersion, pass the
same estimate for all models being compared. If omitted, the method uses the
individual fit's scale (`scale_supplied=.false.`); it does not silently
rescale the supplied covariance matrix to match a new scale. Compare with
consistent covariance conventions as in statsmodels. QIC is a relative
criterion, not a formal hypothesis test or proof that a working correlation
structure is correct.

## Verification and build

`tools/generate_gee_qic_reference.py` reads the existing bias-reduced fixture
with 205 independent reference models spanning all six structures. It uses
statsmodels family deviance, independently integrated quasi-likelihood and
both trace formulas; all 615 compatibility-mode results are cross-checked
against `GEE.qic` with the same fitted means and covariance. The new compact
fixture contains the three criteria and trace for every covariance and
method. `test/test_gee_qic.f90` checks both the standalone API and independent
Fortran fits, plus scale handling, invalid inputs, changes of coefficient
units, reordered observations, near-saturated means, and 60000 observations.

```
fpm build
fpm test --target test_gee_qic
fpm run --example gee_qic_example
```

`python tools/verify_gee_qic_gfortran.py --all --regressions --jobs 4` provides
a dependency-ordered GNU Fortran verification without FPM. See
`docs/BUILD_VERIFICATION_0.266.0.md` for the recorded results.
