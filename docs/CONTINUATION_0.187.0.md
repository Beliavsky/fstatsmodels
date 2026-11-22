# Statsmodels-to-Fortran v0.187.0 — Edgeworth expansions

## New statistical algorithms

Translated `statsmodels.distributions.edgeworth` from Python statsmodels
0.14.6 into an independent Fortran module, `src/edgeworth.f90`.
Both variants export its API through `statsmodels_edgeworth` and the umbrella
`statsmodels` module.

| Fortran interface | Purpose |
| --- | --- |
| `expanded_normal(cumulants)` | Construct the Edgeworth-expanded normal distribution from `κ1,κ2,...,κk` for `2 <= k <= 6` |
| `edgeworth_normal_distribution` | Holds the mean, standard deviation, Hermite-series coefficients, and status/message |
| `dist%pdf(x)` | Evaluate the approximate PDF at `real(real64) :: x(:)` |
| `dist%cdf(x)` | Evaluate the approximate CDF |
| `dist%sf(x)` | Evaluate the approximate survival function |
| `edgeworth_evaluation_result` | Returns `values(:)`, `status`, and `message` |
| `cumulant_from_moments(moments,n,status)` | Calculate cumulant of order `n` from the first `n` raw moments, or central moments with first element zero |

For `expanded_normal`, the first cumulant is the mean and the second is the
**variance**, not the standard deviation. A nonpositive variance, nonfinite
cumulants, or an unsupported number of cumulants returns a nonzero status.
The cumulant conversion helper supports orders `1:40` using a moment-cumulant
recurrence (upstream Python's partition enumeration only supports `1:4`).
Invalid moment inputs yield a quiet NaN and an optional nonzero status.

The PDF is represented using the probabilists' Hermite polynomials:

`f(x) = phi(z) / sigma * sum_j c_j H_j(z)`, where `z=(x-mu)/sigma`.

Let `a_m = kappa_(m+2) / ((m+2)! sigma^(m+2))`. The Hermite coefficients are
constructed by a formal-power-series recurrence:

`P_0(u)=1` and
`P_s(u) = 1/s * sum_{m=1}^s m*a_m*u^(m+2)*P_(s-m)(u)`.

The monomials in `sum_s P_s(u)` determine the Hermite orders. This is
algebraically equivalent to the Faà di Bruno partition enumeration in the
Python implementation for `k <= 6`, without explicitly listing partitions.
The CDF and survival function analytically integrate the Hermite corrections:

`CDF(x) = Phi(z) - phi(z)*sum_{j>=1} c_j*H_(j-1)(z)`.

`SF(x) = Phi(-z) + phi(z)*sum_{j>=1} c_j*H_(j-1)(z)`.

The Fortran implementation uses `erfc` for the standard-normal tails. PDF,
CDF and SF are evaluated on vector arguments. The model's status and result's
status must be checked before using their values.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : expanded_normal, edgeworth_normal_distribution, &
    edgeworth_evaluation_result

type(edgeworth_normal_distribution) :: model
type(edgeworth_evaluation_result) :: result

! First four cumulants of chi-squared distribution with 12 df.
model=expanded_normal([12.0_real64,24.0_real64,96.0_real64,576.0_real64])
if (model%status/=0) error stop 'Cannot construct Edgeworth distribution'
result=model%pdf([6.0_real64,12.0_real64,18.0_real64])
if (result%status/=0) error stop 'Cannot evaluate the PDF'
print *,result%values
```

A complete runnable example is in `example/edgeworth_example.f90`.

## Verification

The checked-in `tools/generate_edgeworth_reference.py` script produces two
fixtures from Python statsmodels 0.14.6:

- `test/data/edgeworth_reference.txt`: 700 distribution cases spanning
  2–6 cumulants, Gaussian, gamma, chi-squared, Poisson, and generic
  near-normal cumulants, evaluated at 25 standardized offsets each.
  Each case verifies PDF, CDF, and survival probabilities.
- `test/data/edgeworth_cumulant_reference.txt`: 700 moment/cumulant cases
  from noncentral normal moments and centered moments, using upstream
  `cumulant_from_moments` for orders 1–4.

`test/test_edgeworth.f90` checks these fixtures, the CDF/SF identity, two
higher-order normal cumulants, invalid input handling, and extreme tails.
**70,712** numerical and validation checks passed in both variants with a
maximum scaled discrepancy of **3.35758e-13**.

GNU Fortran 14.2.0 verification used
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds -O0`.

| Verification | Portable | BLAS/LAPACK |
| --- | ---: | ---: |
| Library files compiled/reused | 141/141 | 142/142 |
| Files actually recompiled | 2 | 2 |
| Example/test sources compiled/reused | 395/395 | 395/395 |
| Python reference datasets, distributions | 700/700 | 700/700 |
| Python reference datasets, cumulants | 700/700 | 700/700 |
| Numerical/validation assertions | 70,712 | 70,712 |
| Maximum scaled discrepancy | 3.35758e-13 | 3.35758e-13 |

For each variant, the new module and modified umbrella module were compiled,
with unchanged objects and modules reused from the verified v0.186.0 build.
The new test and example compiled, linked, and executed. All 395 test/example
sources were checked, reusing verified prior objects where unchanged.
The retained Bernstein, asymmetric-kernel, empirical, count-distribution,
power, moment-helper, discrete goodness-of-fit, Poisson-rate, and OLS
regression tests passed, as did `rates_example`.

Run from either package directory:

```sh
python tools/verify_edgeworth_gfortran.py --all
```

This command does a fresh source compilation when no `--reuse` argument is
supplied; the verification summarized above used `--reuse` with the previous
version's object cache. If regenerating the checked-in fixtures, use
`python tools/generate_edgeworth_reference.py` with statsmodels 0.14.6.
`fpm build` on native Windows was not executed because FPM is unavailable in
the verification environment.

## Limitations and cautions

- Edgeworth is an **asymptotic**, not necessarily positive or monotone,
  approximation. Densities can be negative and CDFs can go outside `[0,1]`,
  particularly in the tails. The translation does not clip or renormalize,
  following Python statsmodels. For example, the 12-df chi-square expansion
  has a slightly negative PDF at zero.
- The expanded normal supports 2–6 cumulants, the limit of Python statsmodels
  0.14.6's implemented Faà di Bruno partitions; higher-order expansions,
  quantile inversion, and random sampling are not added in this release.
- Inputs and evaluation points must be finite `real(real64)` values; invalid
  inputs return nonzero status. Absolute standardized deviations exceeding
  40 are handled as normal-tail limits to avoid overflow.
- The moment-cumulant recurrence can lose relative precision or overflow at
  high orders and for large raw moments; errors are flagged where possible.

## Suggested next statistical algorithm

Continue with a distinct missing distribution family rather than refining
Edgeworth implementation: e.g. the discretized continuous-count family
`statsmodels.distributions.discrete.DiscretizedCount` or mixture-distribution
functions from `statsmodels.distributions.mixture_rvs`, after checking source
coverage to avoid duplication.
