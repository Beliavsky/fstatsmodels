# Statsmodels-to-Fortran continuation — v0.133.0

Release date: 2026-11-17. This version extends v0.132.0 with the delete-block jackknife estimator introduced by Python statsmodels 0.15.0. All previous source modules, tests and examples remain present in the portable and original FPM packages.

## New algorithm: `statsmodels.tsa.stattools.block_jackknife`

The independent MIT-licensed `src/block_jackknife.f90` implements the bias-corrected delete-block jackknife estimate and its standard error for a scalar or vector-valued statistic. The module requires only `iso_fortran_env` and `ieee_arithmetic`. It is also re-exported by `statsmodels_tsa` and by the main `statsmodels` convenience module.

The algorithm follows the published statsmodels 0.15.1 implementation: partition `n` observations into `B` contiguous, **nonoverlapping** blocks of lengths `n/B`, giving one extra observation to each of the first `mod(n,B)` blocks. For each block, evaluate the caller's statistic on the sample with this block removed. Let `theta_full` be the full-sample estimate and `theta_delete(b)` the estimate omitting block `b`. Compute pseudovalues

```
pseudo(b) = B * theta_full - (B - 1) * theta_delete(b)
theta_jack = sum(pseudo(b)) / B
se = sqrt(sum((pseudo(b) - theta_jack)**2) / (B * (B - 1)))
```

These equations apply componentwise to vector-valued estimates. `B=-1` (the default) selects classical delete-one jackknife (`B=n`), including the same behavior for uneven block partitions. Bias is reported as `theta_jack - theta_full`.

The algorithm invokes the caller's statistic `B+1` times. It reuses a single deletion buffer and requires `O(n + B*k)` additional storage for a statistic with `k` outputs, rather than an `O(B*n)` matrix of deleted samples. Time complexity depends on callback cost.

## API

```fortran
use statsmodels, only : block_jackknife, block_jackknife_results
! For scalar function real(dp) function average(data)
type(block_jackknife_results) :: fit
fit = block_jackknife(data, average, n_blocks=10)
if (fit%status /= 0) error stop 'Jackknife failed'
print *, fit%theta_jack, fit%se, fit%bias
```

For vector statistics, provide a **function returning `real(dp), allocatable :: result(:)`** (fixed vector length across all deleted samples) and use `type(block_jackknife_vector_results)`. The generic name `block_jackknife` resolves automatically from the callback's result rank. Explicit entry points `block_jackknife_scalar` and `block_jackknife_vector` are also available. See `example/block_jackknife_example.f90` for both forms.

Each results type exposes `theta_jack`, `se`, `theta_full`, `bias`, `nobs`, `n_blocks`, `block_sizes`, `status`, and `message`. The scalar type has scalar real fields, and the vector type has allocatable rank-one real fields.

Status `0`: success; `1`: invalid data or block count; `2`: callback returned nonfinite value or failed to provide a result; `3` (vector): output size changed after block removal. Unlike Python statsmodels, the Fortran implementation rejects nonfinite inputs and outputs explicitly. Callbacks must be defined for the reduced sample lengths and must not modify their input; Fortran `intent(in)` provides a strong interface contract.

**Statistical limitations:** When data have serial correlation, a user must choose sufficiently large blocks; the procedure does not select an optimal block length or account for correlations between different blocks. Nonoverlapping block placement can affect the result. The formula provides first-order bias correction only; it is not a moving-block or iterated jackknife estimator.

## Verification and provenance

- Official API: https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.block_jackknife.html
- Published source: https://www.statsmodels.org/dev/_modules/statsmodels/tsa/stattools/_stattools.html
- Generator `tools/make_block_jackknife_reference.py` independently implements the published pseudovalue formulas. Python statsmodels 0.14.6 is installed in the verification environment and does not provide this function, so reference fixtures are **not a direct execution of Python statsmodels 0.15**.
- `test/fixtures/block_jackknife_reference.dat` contains 708 deterministic cases for means, variances, lag-one autocovariance, and vector-valued statistics with uneven blocks, default delete-one, AR(1)-like data, outliers and constant observations. The suite checks 3,186 reference numbers and invalid-input/error conditions; largest scaled discrepancy observed: `1.2890e-13`.
- `test/test_block_jackknife.f90` compares the Fortran outputs with the independent Python fixtures.
- `tools/verify_block_jackknife_gfortran.sh` compiles a minimal strict GNU Fortran dependency closure, executes the fixture suite, then executes with no arguments (FPM-style).
- `tools/verify_full_block_jackknife_gfortran.py` builds the complete package and runs `example/block_jackknife_example.f90` through `use statsmodels`.

See `docs/BUILD_VERIFICATION_0.133.0.md` for final compilation results. An actual Windows FPM build may remain unverified if FPM is not available in the test environment. The original FPM variant retains its existing LAPACK/BLAS dependencies; the portable version does not require those libraries.

## Suggested next new algorithm

Implement the **Hamilton regression filter**, `statsmodels.tsa.filters.hamilton_filter.hamilton_filter`, introduced in Python statsmodels 0.15.0. This offers a distinct trend-cycle extraction method complementary to the existing HP, BK, and CF filters. Alternatively implement the Jonckheere–Terpstra ordered-sample test from `statsmodels.stats.nonparametric`.
