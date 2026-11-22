# Statsmodels-to-Fortran v0.188.0 — DiscretizedCount

## New statistical algorithms

Added `statsmodels.distributions.discrete.DiscretizedCount` to both Fortran
packages as `src/discretized_count.f90` (module
`statsmodels_discretized_count`). The umbrella module `statsmodels` re-exports
all public entry points. This implements **continuous-to-integer-count
transformation**, not estimation of the parameters from observations.

| Interface | Description |
| --- | --- |
| `discretized_count('gamma',shape=[a],scale=s)` | Build discrete gamma distribution |
| `discretized_count('weibull',shape=[c],scale=s)` | Build discrete Weibull distribution |
| `discretized_count('lognorm',shape=[sigma],scale=s)` | Build discrete lognormal distribution |
| `discretized_count('expon',scale=s)` | Build discrete exponential distribution |
| `discretized_count(cdf_fn,sf_fn,shape=...,scale=...)` | Arbitrary continuous distribution using callbacks |
| `discretized_count_model` | Holds distribution parameters and (optional) callback procedure pointers |
| `model%evaluate(counts)` | Vector PMF, log-PMF, CDF and SF (`count_distribution_results`) |
| `model%ppf(probabilities)` | Quantiles (inverse CDF) |
| `model%isf(probabilities)` | Inverse survival quantiles |
| `model%rvs(n)` | Draw `n` pseudorandom integer counts using Fortran `random_number` |
| `discretized_count_quantile_results` | Array of quantiles, status and diagnostic message |

### Statistical definition

Let `X` have base continuous CDF `F` and survival function `S`. For a count
`k >= 0` and interval offset `d`, the implementation follows the exact
statsmodels 0.14.6 equations:

- `pmf(k) = S(k+d) - S(k+1+d)`
- `cdf(k) = F(k+1+d)`
- `sf(k)  = S(k+1+d)`
- `logpmf(k) = log(pmf(k))` where strictly positive, otherwise `-Inf`.

The survival function is used for differences instead of CDF subtraction to
preserve tail precision. For `k<0`, PMF and CDF are zero and SF is one.
Quantile inversion uses bracketing and binary search over nonnegative integers,
with a configurable `max_count` (default 1,000,000). At endpoints, PPF(0) and
ISF(1) return -1; PPF(1) and ISF(0) return positive infinity. Quantile outputs
are real-valued to represent infinity, but finite results are integers.

Both constructors support optional `d_offset` and `max_count`. The four built-in
families support the SciPy conventions for their base shape and scale. The
callback constructor accepts two functions with the interface

```fortran
function base_probability(x,shape,scale) result(value)
    real(real64), intent(in) :: x
    real(real64), intent(in) :: shape(:)
    real(real64), intent(in) :: scale
    real(real64) :: value
end function
```

Pass callbacks implementing **both** the continuous CDF and survival function;
module-level procedures are recommended so procedure pointers remain valid
for as long as the distribution model is used. Arbitrary numbers of shape
parameters are accepted for callback distributions.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : discretized_count, discretized_count_model, &
    count_distribution_results, discretized_count_quantile_results

type(discretized_count_model) :: model
type(count_distribution_results) :: probabilities
type(discretized_count_quantile_results) :: quantiles

model = discretized_count('gamma', shape=[2.5_real64], scale=1.8_real64)
if (model%status /= 0) error stop 'Invalid base distribution'
probabilities = model%evaluate([0,1,2,3,4])
if (probabilities%status /= 0) error stop 'Evaluation failed'
quantiles = model%ppf([0.05_real64, 0.5_real64, 0.95_real64])
if (quantiles%status /= 0) error stop 'Quantiles failed'
print *, probabilities%pmf, probabilities%cdf, quantiles%values
```

See `example/discretized_count_example.f90` for a complete runnable example,
including an arbitrary user-defined continuous distribution callback.

## Reference verification

`tools/generate_discretized_count_reference.py` generates 400 reproducible
reference datasets (100 per family), covering 12 integer evaluation points
per dataset, offsets `0`, `0.15`, `-0.2` and `0.75`, and 9 inverse-quantile
levels for each unshifted subset. The reference sources are:

- 300 datasets: direct calls to `statsmodels.distributions.discrete.DiscretizedCount`
  in Python statsmodels 0.14.6 (exponential, gamma, Weibull).
- 100 lognormal datasets: CDF/SF differences computed from SciPy lognormal,
  because statsmodels 0.14.6 raises `SyntaxError: duplicate argument 's'`
  while constructing `DiscretizedCount(stats.lognorm)` with `add_scale=True`;
  with `add_scale=False` it does not supply lognorm's shape argument when
  computing the CDF. This upstream issue is outside the Fortran implementation.

The fixture resides in `test/data/discretized_count_reference.txt`, with a
Fortran verification program in `test/test_discretized_count.f90`. Additional
checks cover probability and log-PMF consistency, CDF/SF callbacks, PPF and ISF
endpoints, pseudo-random samples, unsupported families and invalid parameters.

Maximum scaled numerical difference in the reference comparisons:
`1.3466e-15` in both variants. The new Fortran test performs **20,089 checks**
for each variant. Compile with `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=bounds -O0`.

Reproduce from either package root:

```bash
python tools/verify_discretized_count_gfortran.py --all
```

The verifier uses GNU Fortran and, for the BLAS variant, `-llapack -lblas`.
It checks representative retained distributions, Edgeworth, Bernstein,
empirical distributions, moments, power, regression, goodness-of-fit and
Poisson-rate functionality, along with all library and example/test sources.

## Limitations and compatibility details

- This release covers the `DiscretizedCount` distribution's core evaluation,
  inversion and sampling, **not** `DiscretizedModel` parameter estimation or
  general moments/entropy methods.
- The current exposed count domain is nonnegative integers, matching the
  upstream discrete distribution's default support. For a positive `d_offset`,
  statsmodels 0.14.6 may yield a PMF that sums to less than one over that
  restricted domain even while CDF(0) includes lower continuous mass; this
  implementation follows its formulas rather than silently renormalizing.
- Upstream also marks the offset behavior as not verified for all methods.
  Cross-library inverse-quantile comparisons use only unshifted bases.
- Quantiles requiring counts above `max_count` return nonzero status rather
  than overflowing or running indefinitely.
- The built-in gamma CDF/SF uses SciFort's regularized incomplete-gamma
  implementation already included in the package; arbitrary continuous
  distribution families can be supplied using CDF/SF callbacks.
- `rvs` uses Fortran's global random-number generator; call `random_seed` for
  reproducible simulations.
- A native Windows `fpm build` was not available in the verification environment.

Next suggested development: implement `statsmodels.distributions.discrete.DiscretizedModel`
maximum-likelihood fitting (using the new count distribution) or move to another
missing statsmodels algorithm family.
