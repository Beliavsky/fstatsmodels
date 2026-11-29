# v0.298.0: Multivariate probability grids

## Scope

Independent Fortran implementations of `prob_bv_rectangle`,
`prob_quantize_cdf` and `prob_mv_grid` from
`statsmodels.sandbox.distributions.quantize` are available from
`statsmodels_quantize` and the umbrella module `statsmodels`. No new
runtime dependencies are required. Upstream uses NumPy broadcasting and
successive differences of CDF arrays. The Fortran version accepts separate,
nonuniform axes directly, avoiding the legacy list-of-slices indexing
that fails on current NumPy. The direct rectangle callback and numerical
diagnostics extend the upstream functionality.

## Usage

```fortran
type(probability_grid_axis) :: axes(3)
type(probability_grid_results) :: grid
axes(1)%edges = [0.0_dp,0.1_dp,0.5_dp,1.0_dp]
axes(2)%edges = [0.0_dp,0.3_dp,1.0_dp]
axes(3)%edges = [0.0_dp,0.2_dp,0.8_dp,1.0_dp]
grid = prob_mv_grid(axes,cdf=my_cdf)
if (grid%status /= quantize_success) error stop 'Invalid probability grid'
print *, grid%at([2,1,3]),grid%total
```

`my_cdf(x)` accepts a real(dp) rank-one coordinate vector and returns a
scalar real(dp) joint CDF. The alternative
`prob_mv_grid(axes,rectangle=my_rectangle)` calls a user-supplied function
with two rank-one vectors (lower and upper bounds) and returns the scalar
rectangle probability. Exactly one callback is required. The public
abstract interfaces are `quantize_cdf_callback`,
`quantize_bivariate_cdf_callback`, and `quantize_rectangle_callback`.
The rectangle function can use survival functions, numerical integration,
or `mv_rectangle_probability` from the existing multivariate probability
module. The caller is responsible for checking integration convergence
and choosing a suitable tolerance; the grid does not estimate callback
errors. A callback can return NaN to signal failure. See
`example/quantize_example.f90` for the Clayton copula and normal cases.

`prob_quantize_cdf(binsx,binsy,cdf,diagnostics,max_points,negative_tol)`
returns an allocatable matrix of shape `(size(binsx)-1,size(binsy)-1)`.
The callback takes two scalar arguments. The optional `diagnostics`
argument returns the same diagnostics type used by the general grid.
`prob_bv_rectangle(lower,upper,cdf,negative_tol)` returns a scalar for
rank-one length-two bounds, using four CDF evaluations for a nondegenerate
rectangle. Both wrappers use the same cached-grid implementation. Invalid
matrix results have shape (0,0); invalid scalar results are NaN. A
zero-width rectangle has probability zero, assuming otherwise valid inputs.

## Layout and algorithm

Every axis has at least two strictly increasing edges; IEEE infinities
are permitted, NaN is not. Each cell is the product of half-open
intervals `(lower,upper]`, following the CDF convention. For continuous
variables endpoint inclusion does not affect the mass. `shape` gives
cell counts per dimension, and `strides` gives the column-major indexing
strides. `probabilities` is a flat array in Fortran storage order with
axis one varying fastest. `grid%at(index)` accepts a rank-one vector of
one-based cell indices; invalid indices or unsuccessful grids return NaN.

For d axes with e_k edges each, cached CDF mode makes exactly
product(e_k) evaluations when successful. Successive differences and
in-place compaction along each dimension yield product(e_k-1) cells,
using O(d*product(e_k)) arithmetic and O(product(e_k)) temporary storage,
instead of independently evaluating 2**d corners per cell. Direct mode
makes product(e_k-1) calls. The memory/evaluation budget `max_points`
(default one million) limits vertices in CDF mode and cells in both modes.
Overflow-safe size checks occur before grid-sized allocations.

## Diagnostics and numerical limitations

Status values are `quantize_success=0`, `quantize_invalid=1`,
`quantize_invalid_probability=2`, `quantize_budget=3`. The latter is
returned for a size cap or allocation failure. `message` explains the
status. `evaluations` counts callback calls, and `used_rectangle`
identifies the direct path. `total` is the sum of returned cell masses
and `raw_total` is the sum before clipping, both compensated. Neither
is normalized to one: finite boundaries may cover only part of the
support. On success the grid provides `minimum_raw`, `roundoff` (per cell),
`max_roundoff`, `clipped_cells`, and `cancellation_cells`. The roundoff
indicator is (2*d+8)*epsilon times the sum of absolute corner CDF values.
It is a conservative arithmetic-scale indicator, not a rigorous numerical
error bound or a bound on the accuracy of the user CDF. Cells whose
absolute raw value is at most their positive roundoff indicator are
counted as cancellation-dominated (including possible genuine zero
cells). Small negative cell masses within the larger of the roundoff
indicator and optional nonnegative `negative_tol` are clipped to zero;
small overshoots of one are similarly clipped. Materially negative or
nonfinite masses, CDF values outside [0,1], and materially excessive total
probability are rejected. `negative_tol` defaults to zero and is also an
absolute tolerance in the total-mass check. The direct path has a zero
arithmetic indicator because its internal errors are unknown; this does
not mean that its probabilities are exact. A failed grid should not be
used, and any available diagnostics on failure may be partial.

No method can recover tail cells from CDF values rounded to the same
number. A test with normal intervals above 9 and 10 standard deviations
shows all four CDF-based cells cancel to zero while direct normal survival
probabilities remain positive. For a dependent distribution choose a
suitable direct integration callback in that situation. CDF differencing
also amplifies numerical integration errors; diagnostics cannot validate
a CDF globally. The grid is dense and its size grows exponentially with
dimension; it is intended for moderate dimensions or coarse grids.

## Verification

```sh
python tools/generate_quantize_reference.py
python tools/verify_quantize_gfortran.py --all --regressions --jobs 4
```

The reference generator uses independent product probabilities, explicit
long-double corner sums for Clayton copulas, and conditional normal
quadrature for correlated normal distributions. It makes 168 direct
upstream cross-checks (prebroadcasting the grid to work around upstream's
NumPy indexing bug). The Fortran suite passes 132 reference grids (26,278
cells), 80 direct-mode grid comparisons, 36 bivariate wrapper grids, 583
standalone rectangle comparisons and 43,998 scalar comparisons. Maximum
absolute discrepancy 2.55042e-15. Includes one- through five-dimensional
reference grids, infinite endpoints, partial support, exact cache counts,
axis permutation, a 40-dimensional single-cell direct grid, invalid
bounds, allocation guards, invalid CDFs, clipping and tail cancellation.
GNU Fortran 14.2 with runtime checks enabled; FPM unavailable. All 219
library source units and 621 test/example sources compiled or were reused
from the verified previous build. All 20 earlier runtime regression suites
passed. The linker emitted executable-stack
warnings from other existing modules and test/example callbacks.

## Recommended next development

Implement `ParametricMixtureD` and `ClippedContinuous` from
`statsmodels.sandbox.distributions.otherdist`: finite and discretely mixed
continuous distributions, mixture log densities and stable tails, quantile
inversion, component sampling, explicit omitted mixing mass, and one- or
two-sided clipped distributions with separate point masses and continuous
densities. This would complement transformed distributions, order
statistics, and general-purpose distribution fitting.
