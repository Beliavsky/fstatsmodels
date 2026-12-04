# v0.325.0 — Multiple structural-break regression

Adds `bai_perron_fit`, an independent implementation of pure structural-change
least squares, following the dynamic-programming method of Bai and Perron
(2003). It extends the existing statsmodels-inspired structural-stability
and time-series tools; it is not a literal translation of a Python API.
The routine, result type and status constants are exported by `statsmodels`,
`statsmodels_tsa` and the new `statsmodels_multiple_breaks` module. No additional
external dependencies are needed.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels_tsa, only : bai_perron_fit, multiple_break_results, bp_success
! Declare and initialize real(dp) y(n), x(n,p), with an intercept column if desired.
type(multiple_break_results) :: fit
fit = bai_perron_fit(y, x, max_breaks=4, min_size=15)
fit = bai_perron_fit(y, x, nbreaks=2, min_size=15)
fit = bai_perron_fit(y, x, max_breaks=4, min_size=15, criterion='aic')
fit = bai_perron_fit(y, max_breaks=4, min_size=15)  ! intercept-only mean shifts
```

The complete runnable example is `example/multiple_breaks_example.f90`.
Always check `fit%status==bp_success` before using the selected model.
`x` has shape `(n,p)`, with rows in observation order. When supplied, its
columns are used as-is (there is no implicit intercept). Omitting `x` uses
an intercept-only model. `min_size` defaults to the larger of `p+1` and
`ceiling(0.15*n)`; it must be in `p+1:n`. `max_breaks` defaults to the smaller
of 5 and `floor(n/min_size)-1`, or to `nbreaks` if supplied without a maximum.
`nbreaks` requests a particular count; otherwise the criterion selects one
from zero through the maximum. Both `'bic'` (default) and `'aic'` and their
uppercase spellings are accepted. If `nbreaks` is given with `max_breaks`,
the complete path through that maximum is still computed.

A break at index t means **the previous regime ends at observation t**, and
the next starts at t+1, using ordinary one-based Fortran observation indices.
All regimes are disjoint, contiguous, and at least `min_size` observations
long. There is no sorting or omission of missing observations.

## Result fields

- `status`, `nobs`, `nvars`, `min_size`, `max_breaks`, `nbreaks`, `criterion`.
- `feasible(0:max_breaks)` reports whether a full-rank partition exists for
  each count. The other path arrays have the same zero-based count index.
- `break_path(max_breaks,0:max_breaks)` holds the optimal break dates for
  every feasible count, with zero in unused slots.
- `ssr_path`, `log_ssr_path`, `aic`, `bic` contain the optimum residual sums
  of squares, their natural logarithms, and information criteria. Infeasible
  counts have NaN numerical fields. Exact zero normalized SSR gives negative
  infinity in `log_ssr_path`; extremely small raw SSR may underflow to zero
  while the log value remains finite.
- `breaks(nbreaks)`, `params(nvars,nbreaks+1)`, `segment_ssr(nbreaks+1)`,
  `ssr`, `fittedvalues(nobs)`, `resid(nobs)`, and `regime(nobs)` describe the
  selected partition. Regime labels are one-based. A zero-break model has an
  allocated zero-length `breaks` array.

The path can remain available even when a requested fixed break count is
infeasible. Do not assume selected-model arrays have been allocated when
`status` is nonzero.

## Algorithm and complexity

The model is y_t = x_t' beta_j + e_t for t in regime j. For each permissible
segment a..b, compute its least-squares residual sum of squares C(a,b).
Let D(b,k) be the smallest total SSR for the first b observations with k
regimes. With D(0,0)=0 and other unreachable states marked unavailable,

    D(b,k) = min_a [D(a-1,k-1) + C(a,b)],

where b-a+1 >= min_size. Predecessors give the minimizing break dates by
backtracking. The implementation processes starts in increasing order;
all predecessor states for a given start have already been finalized.
Every segment cost is calculated once and immediately used to update all
reachable break counts. It does not store an n-by-n matrix of costs.

Each segment is extended by one observation using Givens rotations to
update the triangular QR factor of [X,y] and accumulate squared orthogonal
residuals. This avoids normal equations and the cancellation involved in
computing SSR as a difference of large squared norms. The selected segments
are refitted with the same QR method and back substitution. Columns of X
and y are independently scaled by their maximum absolute values before
calculation; results are converted back to their original units.

For p regressors and K maximum regimes, work is O(n^2*(p^2+K)), and storage
is O(n*(p+K)+p^2); when max_breaks=0, work reduces to O(n*p^2). These are
worst-case bounds. Exact computed-cost ties retain the first visited
predecessor (not necessarily a uniquely meaningful break date).

Candidate segments must pass a nonpivoted QR rank screen: each diagonal
must exceed 64*epsilon times the largest absolute entry of its triangular
column. Singular segments are excluded, not fit with a pseudoinverse.
This rank screen is not a condition-number estimate or an SVD; very
ill-conditioned regressors may need to be redesigned before fitting.
Global optimality is with respect to admitted segments and computed SSRs.

## Selecting break count

For m breaks, K=m+1 regimes, p regressors per regime, and a common Gaussian
error variance, the parameter count used is d=K*p+m+1 (including break
locations and error variance). Up to a common Gaussian constant,

    AIC = n*log(SSR/n) + 2*d
    BIC = n*log(SSR/n) + log(n)*d.

The log variance is evaluated on the scaled data, and the common scale term
is added for reported AIC/BIC. An information-criterion-only floor of
`epsilon(1.0_dp)**2` on the normalized residual variance keeps scores finite
for exact or nearly exact fits. This does not modify the minimized objective
or returned SSR. Smaller scores are preferred; exact score ties favor fewer
breaks. Criteria assume a common Gaussian variance and should not be treated
as formal structural-break tests; serial correlation or changing variance
can cause over-selection. No p-values or break-date confidence intervals
are returned.

## Numerical limits and status codes

Inputs must be finite, with 1..64 regressors and n > p. A budget guard
limits n to 200,000, each of the normalized design and DP state dimensions
to four million elements, and a conservative work estimate to 200 million.
For multiple breaks the estimate is n*(n+1)/2*(p*p+p+K); for zero breaks
it is n*(p*p+p+1). Very large multiple-break problems may therefore require
a smaller sample or another algorithm. Extremely disparate input scales or
very large offsets can lose information in floating-point arithmetic.
Unrepresentably large SSRs or coefficients return a numerical status.

- `bp_success=0`: fit completed successfully.
- `bp_invalid=1`: invalid dimensions, arguments, or nonfinite input.
- `bp_infeasible=2`: no full-rank partition for the requested count, or none
  for any admissible count when selecting by information criteria.
- `bp_numerical=3`: unrepresentable SSR or selected fit output.
- `bp_budget=4`: resource guard exceeded.

The implementation handles the pure structural-change model only. It does
not implement common coefficients shared across regimes, heterogeneous
variance maximum likelihood, serial-correlation-robust structural-break
inference, sequential supF tests, or confidence sets for break dates.

Reference: Bai, J. and Perron, P. (2003), Computation and analysis of multiple
structural change models, *Journal of Applied Econometrics* 18(1), 1–22.
DOI: 10.1002/jae.659.

## Verification

The Python reference generator independently enumerates all permissible
partitions and uses NumPy SVD least squares for each segment. It covers 80
randomized datasets, one to four regressors, mean and slope changes, no-break
models, fixed-count and AIC/BIC selection, some locally singular segments,
and input scales spanning many orders of magnitude. Additional Fortran
cases exercise exact fits, rank-deficient designs, infeasible counts,
invalid inputs, and the work guard. The reference fixture is included.

GNU Fortran 14.2 with `-std=f2018 -Werror=implicit-interface -fcheck=all`
passed 11,190 checks (maximum scaled error 3.20e-14), and the standalone
`-O3 -march=native` test passed the same checks (4.41e-14). The integrated
verification confirmed compilation of 246 library source units and 675
example/test source files using the prior checked build cache, and ran six
prior runtime suites: long-memory diagnostics, ARFIMA, stability, breakvar,
block jackknife, and Diebold-Mariano. FPM was not installed. The GNU linker
reported existing executable-stack warnings from `glm_power_enet.o` and
one older test object; these did not cause test failures.

```sh
python tools/generate_multiple_breaks_reference.py  # optional; needs NumPy
python tools/verify_multiple_breaks_gfortran.py --all --regressions --jobs 5
```

The verification driver can reuse compiled objects through `--build`.
Use a fresh build directory if changing compiler flags. The reduced-size
archive retains all fixtures for the new test and regression suites above,
but excludes unrelated bulky historical test fixtures. Applying the
incremental update to a complete previous source tree preserves them.

## Suggested next development

Implement the Chow–Denning joint multiple-horizon variance-ratio test and
wild-bootstrap inference, or extend structural-change estimation with
formal supF tests and break-date uncertainty. The former is a distinct
statistical test family and complements v0.324.0.
