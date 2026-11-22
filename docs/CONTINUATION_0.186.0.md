# Statsmodels-to-Fortran v0.186.0 — Bernstein-polynomial distributions

## New statistical algorithms

Implemented the previously missing univariate and bivariate family from
`statsmodels.distributions.bernstein` (tested against Python statsmodels 0.14.6).
Bernstein-polynomial distributions smoothly approximate a distribution on the
unit interval `[0,1]`, or a bivariate distribution on `[0,1]^2`, from cell
probabilities on a regular grid.

The new module `src/bernstein.f90` provides:

| Interface | Purpose |
| --- | --- |
| `bernstein_uv_from_data(sample, k_bins)` | Build a univariate distribution from observations and equal-width bin counts |
| `bernstein_uv_from_cdf(cdf_grid)` | Construct from a grid of cumulative probabilities, of length `k_bins+1` |
| `bernstein_bv_from_data(sample, k_bins)` | Build a bivariate distribution from observations (`nobs,2`) and integer bin counts for each axis |
| `bernstein_bv_from_cdf(cdf_grid)` | Construct from a CDF grid shaped `(nbin1+1,nbin2+1)` |
| `uv%pdf(x)`, `uv%cdf(x)` | Evaluate univariate density or CDF at vector points |
| `bv%pdf(x)`, `bv%cdf(x)` | Evaluate joint density or CDF at points shaped `(npoints,2)` |
| `bv%marginal(dimension)` | Get a univariate marginal distribution (axis 1 or 2) |
| `bernstein_bv_marginal(bv, dimension)` | Equivalent module-level marginal extraction |

The result types are `bernstein_uv_distribution`, `bernstein_bv_distribution`,
and `bernstein_evaluation_result`. All expose a `status` integer (`0` on
success) and explanatory `message`; evaluation results include `values(:)`.
All the interfaces are also exported by the umbrella `statsmodels` module.

The univariate PDF is a mixture of beta densities, computed as

`n * sum_{j=0}^{n-1} p_j * BinomialPMF(j; n-1, x)`,

where `p_j` are adjacent differences of the supplied CDF grid. The bivariate
PDF uses the analogous tensor product and a factor `n1*n2`. CDFs use the
cumulative grid coefficients and the Bernstein basis of degree `n`. The
binomial basis is computed by a normalized recurrence from its mode, avoiding
underflow in evaluating high-degree polynomials.

`bernstein_uv_from_data` and `bernstein_bv_from_data` match the statsmodels
0.14.6 `from_data` histogram bin-edge convention, including floating-point
rounding at exact bin boundaries. Unlike statsmodels 0.14.6's Python helper,
the Fortran constructors do not assert that the first nonnegative bin edge
rounds to exactly zero; all positive bin counts are accepted.

The optional univariate `method` argument accepts `binom`, `beta`, and
`bpoly`. All three evaluate the same Bernstein polynomial; Fortran uses the
numerically stable binomial-basis implementation for each.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : bernstein_uv_distribution, bernstein_evaluation_result, &
    bernstein_uv_from_data

type(bernstein_uv_distribution) :: dist
type(bernstein_evaluation_result) :: pdf, cdf

dist = bernstein_uv_from_data([0.1_real64,0.3_real64,0.4_real64, &
    0.7_real64,0.9_real64], 5)
if (dist%status /= 0) error stop 'Failed to fit Bernstein distribution'
pdf = dist%pdf([0.25_real64,0.5_real64,0.75_real64])
cdf = dist%cdf([0.25_real64,0.5_real64,0.75_real64])
if (pdf%status /= 0 .or. cdf%status /= 0) error stop 'Evaluation failed'
print *, pdf%values
print *, cdf%values
```

A complete runnable main program including a bivariate example is at
`example/bernstein_example.f90`.

## Numerical verification

`tools/generate_bernstein_reference.py` generates 740 deterministic datasets
using Python statsmodels 0.14.6:

- 240 univariate `from_data` cases;
- 140 univariate direct-CDF-grid cases;
- 220 bivariate `from_data` cases;
- 140 bivariate direct-CDF-grid cases.

These cover endpoints, repeated observations, irregular bin counts, asymmetric
cell probabilities, non-square bivariate grids, marginal PDF/CDF values, and
the three accepted univariate basis method names. The fixture is
`test/data/bernstein_reference.txt`.

For both variants, 53,214 numerical and validation assertions pass, with
maximum scaled discrepancy **8.88178e-15**. A separate test evaluates a
600-bin uniform Bernstein distribution and checks both PDF and CDF against
exact uniform values. Invalid CDF grids, evaluation locations, bin counts,
and method names are rejected with nonzero status.

GNU Fortran 14.2.0 verification used
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds -O0`:

| Check | Portable | BLAS/LAPACK |
| --- | ---: | ---: |
| Library files compiled/reused | 140/140 | 141/141 |
| Example/test source files compiled/reused | 393/393 | 393/393 |
| Python reference datasets | 740/740 | 740/740 |
| Numerical/validation assertions | 53,214 | 53,214 |

The new module and modified umbrella module were compiled; other previously
verified unchanged library modules and test/example objects were reused from
the v0.185.0 build. The new test and example were compiled and linked in both
variants. The retained asymmetric kernels, empirical distributions, discrete
count distributions, statistical power, moments, discrete goodness of fit,
Poisson-rate and OLS regression suites passed.

Run from either FPM package directory:

```sh
python tools/verify_bernstein_gfortran.py --all
```

This command performs a clean compilation when no `--reuse` option is supplied.
`fpm build` on native Windows was not run because FPM is not available in the
verification environment.

## Limitations

- This release covers 1D and 2D Bernstein distributions; the generic
  arbitrary-dimension `BernsteinDistribution`, random sampling via `rvs`, and
  conditional distributions are not yet translated.
- Observations and evaluation locations must lie in `[0,1]`; invalid inputs
  return nonzero status. Manual CDF grids must represent a proper discrete
  probability distribution (zero on lower edges, unit mass at the top corner,
  nonnegative cell masses). This validation is stricter than Python's generic
  constructor.
- Evaluation is O(`n_points * n_bin1 * n_bin2`) for bivariate grids;
  this implementation does not call BLAS or require SciPy at runtime.
- No new library dependency was introduced. The implementation is original
  Fortran code and is not a mechanical translation of Python/SciPy internals.

## Next development

Continue covering missing distribution algorithms, such as the Edgeworth
expanded-normal family (`statsmodels.distributions.edgeworth`) or the
arbitrary-dimensional Bernstein distribution, rather than refactoring the
newly added routines.
