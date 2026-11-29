# v0.283.0 — Transformed continuous distributions

## Scope and source

Adds `src/transformed_distribution.f90`, independently implementing
`statsmodels.sandbox.distributions.extras.Transf_gen` and `TransfTwo_gen`
(statsmodels 0.14.6). The unified Fortran API supports strictly increasing
and decreasing transformations, and continuous U-shaped and hump-shaped
transformations with one turning point. It extends upstream with analytic
monotone densities, stable log-tail probabilities, inferred support,
clipped branches for asymmetric finite supports and numerical quantiles.
The new type and callback interfaces are exported from `statsmodels`.

## API

```fortran
use statsmodels, only : transformed_distribution, transformed_scalar_callback, &
    transformed_logtails_callback
type(transformed_distribution) :: d
! With real(real64) params(:), lower, upper and integer info:
call d%init_monotone(params, lower, upper, forward, inverse, derivative, &
    base_pdf, info, decreasing=.false., base_cdf=base_cdf, base_sf=base_sf)
! Alternative base_logtails=base_logtails; optional base_ppf and base_isf.
call d%init_two_branch(params, lower, upper, turning, forward, inverse_left, &
    inverse_right, derivative_left, derivative_right, base_pdf, info, &
    hump=.false., base_logtails=base_logtails)
```

The required `lower,upper` are the endpoints of the underlying continuous
random variable, possibly IEEE infinities. `turning` must be finite and
strictly inside these bounds. The forward callback must return the
appropriate one-sided limits at the endpoints, including infinities if
necessary. The monotone direction and two-branch shape flags default to
increasing and U-shaped respectively. The two-branch inverse callbacks
must return the left and right roots in **original-variable order**, not in
increasing/decreasing derivative order. Derivative callbacks return the
signed inverse derivative `dx/dy`, NOT the forward derivative. The absolute
value is taken internally. All scalar callbacks have interface

```fortran
function cb(x, params) result(value)
    use iso_fortran_env, only : real64
    real(real64), intent(in) :: x
    real(real64), intent(in) :: params(:)
    real(real64) :: value
end function
```

The log-tail callback instead is a subroutine with scalar input `x`,
rank-1 `params` input and scalar `lc,ls` outputs (log CDF and log survival).
Supply `base_cdf` or `base_logtails` at initialization. The latter takes
precedence when both are supplied. Optional `base_sf` supplements an
ordinary CDF. Optional `base_ppf`, `base_isf` are only used in monotone
initialization and avoid numerical quantile inversion. All callbacks share
one copied parameter vector; its length may be zero. The caller owns
parameter validation specific to its distributions. Callback targets must
remain valid throughout the lifetime of the object (use module or external
procedures, or internal procedures only while their host is active).
Initialization replaces all previous state. `info=0` indicates successful
initialization, `info=1` invalid input; the latter leaves the object unusable.
Initialization checks endpoint ordering and the specified turning point but
cannot verify the global shape or normalization of arbitrary callbacks.

Type-bound procedures:

* `call d%support(a,b)` returns transformed support bounds.
* `d%transform(x)` transforms an original observation or simulated draw.
* `d%pdf(y)`, `d%cdf(y)`, `d%sf(y)`, `d%logcdf(y)`, `d%logsf(y)`.
* `call d%logtails(y,lc,ls)` evaluates both log tails at once.
* `d%ppf(p[,status])`, `d%isf(p[,status])` invert CDF and survival respectively.
  The optional status is 0 on success, 1 for invalid input/state, 2 for
  invalid callbacks or lack of a representable finite numerical quantile.
  Exact p=0 or 1 returns the appropriate support endpoint, possibly infinite.

Outside the transformed support, CDF/survival saturate and density is zero.
Invalid input or uninitialized objects return IEEE quiet NaN. At a finite
turning point the density sums both inverse-Jacobian terms, allowing a
positive infinity for integrable singularities. For finite endpoints
originating at infinite base endpoints, the PDF returns zero (the point
value at an isolated endpoint does not change the distribution). At other
boundaries the corresponding branch density is used. Indeterminate products
`0*infinity` return NaN rather than assuming a limit. The PDF uses ordinary
floating-point products; extreme density factors may underflow/overflow.

## Numerical methods and limitations

For a monotone transform the CDF is the original CDF or survival evaluated
at its inverse, and the density is `f_X(x)*abs(dx/dy)`. For a U-shaped
transform the CDF is the probability between the inverse roots, with roots
clipped to the respective branch supports. Its survival is the sum of the
outside tails. For a hump-shaped transform these two events are exchanged.
The density sums the contributions of all active branches. Probability
calculations use log-difference and log-sum formulas with the smaller
leading probability and stable complements. Inconsistent callback tails
are rejected; log-CDF and log-SF must correspond to the same normalized
continuous distribution. Base log tails can preserve probabilities below
ordinary floating-point range; very narrow intervals may still lose
precision if both endpoint CDFs round to the same value.

Numerical quantile inversion brackets and bisects the smaller log tail,
using exponential bracket expansion on unbounded sides and floating-point
adjacency termination. Optional analytic base quantiles avoid that search
for monotone transforms. Finite precision limits how close a quantile can
be to a turning point or transformed support boundary. The routine does
not automatically find inverse functions, estimate Jacobians, discover
turning points, handle more than two branches, or generate base random
variates. It assumes continuous, atom-free distributions on one interval.
Callbacks should support IEEE infinities as required and avoid unsafe math
compiler flags. `example/transformed_distribution_example.f90` constructs
an exp-transformed normal, evaluates probabilities, and adapts the type to
the vector log-tail callback expected by `fitbinned` (also suitable for MPS).

## Verification

`tools/generate_transformed_distribution_reference.py` compares 54 upstream
CDF, quantile and two-branch PDF values and generates 1,116 reference rows
for 93 models using SciPy and analytic unequal-branch uniform formulas.
`test/test_transformed_distribution.f90` exercises ordinary CDF-only,
CDF/survival, log-tail and direct-monotone-quantile callback configurations,
covering increasing/decreasing lognormal and shifted lognormal, folded
normal, squared/reflected squared normal, squared/reflected uniform with
unequal branch lengths, reciprocal exponential and log-logistic models.
All 8,928 quantile inversions and 35,838 scalar checks passed; maximum
scaled error `abs(actual-reference)/(1+abs(reference))` is 1.74053e-13.
Additional checks exercise tail probabilities down to 1e-300, log tails
below ordinary underflow, singular and finite turning-point densities,
normalization, support clipping, invalid state and reinitialization.

GNU Fortran 14.2 with `-std=f2018 -Werror=implicit-interface -fcheck=all`
compiled the two new/changed library units and 455 dependent or new
test/example files. The 202 unchanged library source units and remaining
unchanged test/example objects were reused after verifying source equality
against v0.282.0. All 204 library units and 591 test/example files compiled
or were reused. Seven previous runtime suites passed: grouped distribution
fitting, maximum spacings, orthogonal-series density, distribution-quantile
GMM, kernel ridge regression, discretized MLE and general GMM. The example
also successfully fitted a grouped lognormal distribution. This was not a
full runtime test of every example and test. FPM was unavailable; GNU ld
emitted executable-stack warnings for internal-procedure callbacks.

```sh
fpm test --target test_transformed_distribution
fpm run --example transformed_distribution_example
python tools/verify_transformed_distribution_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement Azzalini skew-normal and Azzalini–Capitanio skew-t distributions
from `statsmodels.sandbox.distributions.extras.SkewNorm_gen` and
`ACSkewT_gen`. Include density and log density, stable CDF/survival,
quantiles, analytic moments when finite, and random variate generation.
These are distinct from the Hansen skew-t distribution and complement
transformed-distribution and callback-based fitting capabilities.
