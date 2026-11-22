# v0.80.0 — Structural vector autoregression (SVAR)

This release adds `statsmodels.tsa.vector_ar.svar_model.SVAR`-style
**structural VAR estimation** and analysis. It extends v0.79.0 rather than
replacing any previous algorithm. The new standalone MIT-licensed module is
`src/svar.f90`; both the original and portable FPM variants
export its public symbols through `use statsmodels`.

## Algorithms

Given an already fitted reduced-form VAR(p)

\[
 y_t = c_t + \sum_{j=1}^p \Phi_j y_{t-j} + u_t, \quad
 E[u_tu_t^T]=\widehat\Sigma_u,
\]

the structural equation is

\[
 A u_t=B\varepsilon_t,\quad E[\varepsilon_t\varepsilon_t^T]=I,\quad
 P=A^{-1} B,\quad \Sigma_{\mathrm{struct}}=PP^T.
\]

- `svar_fit(y,lags,...)` fits the reduced form with the existing `var_fit`,
  then estimates the unknown structural entries of `A` and `B`.
- `svar_fit_from_var(reduced,...)` takes an existing successful `var_results`,
  avoiding a duplicate reduced-form fit.
- `A_free(k,k)` and `B_free(k,k)` are logical masks: **true means estimate**,
  false means fixed at the corresponding supplied `A` or `B` entry. When `A`
  or `B` is omitted, it defaults to identity. Free entries in the supplied
  matrices serve as initial values for the optimizer. This is the Fortran
  counterpart of unknown entries marked `'E'` in Python statsmodels.
- The likelihood is Gaussian for the residuals, **conditional on the
  reduced-form fit**, using the reduced-form **unbiased** covariance matrix
  `reduced%sigma_u` just as statsmodels 0.14.6 `SVAR` does:

\[
 \ell(A,B)=-\frac{T}{2}\left[k\log(2\pi)+2\log|\det B|
 -2\log|\det A| + \operatorname{tr}\left(B^{-1}A
 \widehat\Sigma_u A^TB^{-T}\right)\right].
\]

  Our implementation uses the mathematically standard `log|det(B)|`; it does
  not copy a statsmodels 0.14.6 implementation quirk that computes
  `slogdet(B**2)` element by element. Both are equivalent for triangular
  `B` but can differ for a fully dense, nondiagonal `B`.
- The order condition checks that there are at most `k(k+1)/2` free
  structural parameters. The local rank condition checks the Jacobian of
  the unique implied covariance entries with respect to free parameters.
  A rank-deficient model or a singular `A` or `B` is rejected with a
  nonzero status and an informative message.
- For exactly identified *recursive* schemes (unit-lower-triangular `A`
  with all its strict-lower entries free and a free diagonal `B`, or identity
  `A` with all lower-triangular `B` entries free), Cholesky identification
  provides an analytic solution. Other locally identified systems use a
  damped, line-searched numerical BFGS maximizer with a numerical gradient.
- The structural moving-average coefficient at horizon `h` is

\[
 \Theta_h=\Psi_h A^{-1}B,\qquad
 \Psi_0=I,\quad \Psi_h=\sum_{j=1}^{\min(h,p)}\Phi_j\Psi_{h-j}.
\]

  In Fortran, `irf(periods)` returns an array of shape `(response, shock,
  periods+1)`, with horizon 0 in the **first** slice.
- `fevd(horizons)` computes normalized cumulative shock variance shares

\[
 \omega_{jk}(h)=\frac{\sum_{s=0}^{h-1}\Theta_s(j,k)^2}
 {\sum_r\sum_{s=0}^{h-1}\Theta_s(j,r)^2},\quad h\ge1.
\]

  It returns shape `(response, horizon, structural_shock)` and sums to 1
  over shocks for each response/horizon. This uses the *fitted structural*
  covariance. For overidentified models, that can differ from the
  reduced-form forecast error covariance if the structural restrictions are
  misspecified; do not silently interpret the two as identical.
- `forecast(steps)` and `forecast_cov(steps)` delegate to the reduced-form
  VAR. They provide forecasts for the observed variables and prediction
  error covariance using its unbiased residual covariance, not structural
  restrictions, which matches the usual SVAR forecasting convention.

## Minimal public API example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : svar_fit, svar_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(200,2), A(2,2), B(2,2)
logical :: A_free(2,2), B_free(2,2)
type(svar_results) :: fit
real(dp), allocatable :: responses(:,:,:), shares(:,:,:)
! Fill y(time,variable) with two nondegenerate observed series.
A=0.0_dp
B=0.0_dp
A(1,1)=1.0_dp
A(2,2)=1.0_dp
B(1,1)=1.0_dp
B(2,2)=1.0_dp
A_free=.false.
B_free=.false.
A_free(2,1)=.true.
B_free(1,1)=.true.
B_free(2,2)=.true.
fit=svar_fit(y,1,A=A,B=B,A_free=A_free,B_free=B_free)
if (fit%status/=0) error stop 'SVAR fit failed'
responses=fit%irf(12)
shares=fit%fevd(12)
```

`fit` provides `A`, `B`, `impact`, `implied_cov`, `A_free`, `B_free`, the
full `reduced` VAR results, `structural_llf`, `structural_objective`,
`n_parameters`, `identification_rank`, `iterations`, `converged`, `status`,
and `message`. `A`/`B` are always **numeric matrices** (not character arrays
with `'E'` markers).

See the complete executable `example/svar_identification.f90`.

## Independent numerical verification

Run from either package root:

```bash
bash tools/verify_svar_gfortran.sh
```

The clean-build script compiles the new module with **GNU Fortran 2008** and
runtime array checks. The original source variant uses its existing
`numpy_fortran` for reduced-form OLS (that large vendor module requires
Fortran 2018 compilation); the portable source variant uses
`scifort_linalg_svd` instead.

The new test suite reads `test/data/svar_reference.txt`, generated with

```bash
python tools/generate_svar_reference.py
```

using **statsmodels 0.14.6**, NumPy, and SciPy. It includes:

- **8 fixed-structural-matrix cases** checked against `VAR.fit` and
  `SVARProcess.svar_ma_rep` for the reduced-form fit, likelihood,
  structural impulse responses, forecast-error variance decomposition,
  and implied covariance.
- **12 fitted structural models**, including exactly identified 2- and
  3-variable AB schemes, B-only schemes, overidentified A-only schemes,
  diagonal B models, upper triangular A models, and VAR lag orders 1 and 2.
  Structural log likelihood, estimated A/B, and impulse responses are
  compared with statsmodels `SVAR.fit` (with a separate SciPy numerical
  likelihood minimization when the old optimizer reports false convergence).
- Negative tests ensure that underidentified, rank-deficient, and singular
  structural specifications fail gracefully. A test also exercises
  `svar_fit_from_var` and checks the recursive implied covariance exactly.
- An end-to-end public-API example and a separate check of the real umbrella
  `statsmodels` module with existing project objects.

**Measured:** all 20 statsmodels reference cases pass in both packages.
The original and portable builds were independently compiled and executed
with GNU Fortran 14.2.0 on this platform. The actual original umbrella
module compiled and linked with existing objects, and the example ran.

Note: `SVARResults.fevd()` in statsmodels 0.14.6 raises a `TypeError`
because it calls `SVARResults.irf` with an unsupported `var_decomp` keyword.
Our FEVD references are independently computed from the actual statsmodels
`SVARProcess.svar_ma_rep` output instead. This is a documented workaround,
not a claim that Python's `SVARResults.fevd` runs successfully.

## Limitations and next algorithm

- This is a Gaussian SVAR with **A/B zero/equality-to-fixed-number**
  restrictions. General nonlinear or long-run identifying restrictions,
  Bayesian SVAR and sign-restriction identification are not implemented.
- The objective is not globally convex under arbitrary restrictions. BFGS
  convergence depends on initial `A` and `B` entries; check `status` and
  `converged`, especially for dense or near-unidentified models.
- Only local identification is tested. Normalization (including signs and
  scale) is the user's responsibility for nonrecursive structures.
  Standard errors for A/B, asymptotic IRF bands and bootstrap bands are
  not yet implemented.
- Rank checks use a double-precision finite-difference Jacobian and can be
  sensitive to extremely ill-scaled structural matrices.
- The `fevd` shares assume independent unit-variance structural shocks.
  Fixed-parameter forecast intervals are inherited from the reduced-form VAR.
- No new BLAS/LAPACK dependency was introduced by the SVAR module. The
  original package's existing regression code still links those libraries.
- The full `fpm test` suite and an all-sources clean build remain unverified
  here; the targeted suites and original umbrella integration check passed.

**Recommended next new family:** `statsmodels.distributions.copula` — Gaussian,
Student-t, Clayton, Frank and Gumbel copulas for multivariate dependence,
with rank-based fitting, simulation and likelihood estimation. This adds a
new family of statistical algorithms rather than further optimizer work.
