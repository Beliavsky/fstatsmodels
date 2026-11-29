# v0.299.0: Mixture and clipped distributions

## Scope

`statsmodels_otherdist` (also exported by `statsmodels`) implements
continuous mixtures and clipped distributions motivated by the experimental
`ParametricMixtureD` and `ClippedContinuous` in
`statsmodels.sandbox.distributions.otherdist` (statsmodels 0.14.6).
No new runtime dependencies. Unlike upstream, the retained mixing law is
normalized consistently for evaluation and simulation, the sampled component
actually determines the base parameters, and the clipping mass is not
confused with a continuous density. Two-sided clipping and quantiles are
added. The strict survival function is P(Y > x), including at a point mass.

## Continuous component interface

Reuse the `order_statistic_distribution` type introduced in v0.296.0.
A base continuous distribution is represented by n=k=1, with user-supplied
PDF/log-PDF, CDF/SF or log-tail callbacks, support and optional quantile
callbacks. Other continuous order-statistic laws (n>1) are also valid
components. The callback parameters are copied into the objects; procedure
pointer targets must remain valid throughout their lifetime. See
`docs/CONTINUATION_0.296.0.md` and `example/otherdist_example.f90` for complete
callback examples. No changes to the order-statistic module are required.
The caller is responsible for valid parameters, normalized component laws,
consistent and monotone CDFs and accurate callbacks.

## Finite mixtures

```fortran
use statsmodels, only : order_statistic_distribution, parametric_mixture_distribution, mixture_success
! Declare and initialize the component objects first.
type(order_statistic_distribution) :: components(2)
type(parametric_mixture_distribution) :: mix
integer :: status, indices(1000)
real(dp) :: draws(1000)
! ... component initialization ...
call mix%init(components,[3.0_dp,1.0_dp],status)
if (status /= mixture_success) error stop 'mixture initialization'
print *, mix%pdf(0.0_dp),mix%logsf(10.0_dp),mix%ppf(0.5_dp)
call mix%rvs(draws,indices)
```

`mix%init(components,weights,status,truncated,max_omitted,labels)` accepts
finite nonnegative relative weights by default, including very large weights.
Zero-weight entries need not have initialized components; they are removed.
`labels` optionally supplies integer component labels (by default original
one-based indices). `mix%weights(w,labels)` returns allocatable arrays of
normalized weights and optional labels for the retained positive-weight
components. A normalized weight that underflows can still contribute to
log-domain probabilities via its finite logarithm; it is effectively absent
from ordinary floating-point sampling. `mix%support(lo,hi)` returns the
outermost support boundaries of the retained components, including infinities.
Supports need not overlap. The density and tails are weighted sums computed
using log-sum-exp, with the larger tail reconstructed from the smaller one.
`ppf` and `isf` use adaptive bracketing and bisection in the smaller log tail.
At zero and one they return the specified outer support endpoints. Interior
quantiles use the leftmost numerically detected CDF crossing, subject to
floating-point resolution (including in flat gaps of disconnected support).
Sampling selects a component by binary search in the cumulative weights and
then uses its inverse-transform sampler. `mix%rvs(x,labels)` accepts rank-one
output arrays and optional same-length component labels. Evaluations cost
O(number of retained components) per x; numerical inversion requires repeated
evaluations. No mixture parameter fitting is provided.

## Discrete mixing and truncation

`mix%init_discrete(first,last,pmf,build,status,max_omitted,max_components)`
accepts inclusive integer bounds on a finite retained portion of a discrete
mixing law. The public `mixture_pmf_callback` accepts an integer k and returns
a real(dp) PMF; `mixture_component_builder(k,component,status)` initializes an
`order_statistic_distribution` for that k and returns integer status 0 on
success. The builder is called only for strictly positive PMF values. The
caller chooses the interval, e.g. using mixing-distribution quantiles; the
implementation does not automatically search the infinite support. The
maximum number of candidate indices defaults to 100,000, checked using
int64 arithmetic before allocation. `mix%init(...,truncated=.true.)` is the
alternative when the individual component probabilities are already known.
These weights must be actual mixing probabilities with sum <= 1 (within
roundoff), rather than arbitrary relative weights. The maximum allowed
omitted mass defaults to 1e-3, with a roundoff allowance of 64*epsilon;
`max_omitted` must lie in [0,1).

`mix%mixing_mass(retained,omitted)` reports the summed input mass and its
complement for successful truncated initialization or a cutoff rejection.
For a regular finite relative-weight mixture they are 1 and 0. In the
truncated case all methods describe the conditional mixture given that the
mixing index is retained, not the original unnormalized subdistribution and
not a mixture with excluded indices clipped to endpoints. The omitted mass
bounds the absolute CDF error from truncation (and total variation distance
is no greater than this mass), assuming exact PMF values and normalized
components. It is not a density error or relative tail error bound. Omitted
mass computed from a sum near one may round to zero; do not treat a zero
diagnostic as a guarantee of exact infinite-support evaluation.

## Clipped distributions

```fortran
type(clipped_continuous_distribution) :: c
! base is an initialized order_statistic_distribution.
call c%init(base,status,clip_lower=0.0_dp,clip_upper=4.0_dp)
if (status /= mixture_success) error stop 'clipping initialization'
print *, c%pmf(0.0_dp),c%pmf(4.0_dp),c%pdf(2.0_dp)
```

`c%init(base,status,clip_lower,clip_upper)` represents
Y=min(max(X,clip_lower),clip_upper). The bounds default to negative and
positive infinity respectively. A finite equal pair of clipping bounds is
allowed, as are clips outside the original support; the result can be a
degenerate distribution with a single atom. `support` reports the actual
clipped support. For distinct clipping bounds, the lower atom has mass
F_X(lower), the upper atom has mass S_X(upper), and the open interior density
is unchanged. The `pmf`/`logpmf` functions use exact equality at atoms, while
`pdf`/`logpdf` return zero/negative infinity at clipping boundaries and
outside them. They must not be added together as if they were densities with
respect to the same measure. `cdf` and `sf` describe P(Y<=x) and P(Y>x);
`sf(lower)` excludes the lower point mass. Log-tail functions preserve tiny
atom probabilities if the base supplies stable log tails. `ppf`, `isf`, and
`rvs` clip base quantiles/variates, returning endpoints directly when known.
No parameter estimation or likelihood fitting of mixed continuous/discrete
observations is supplied. Only a continuous base law is supported.

## Status and validation

`mixture_success=0`, `mixture_invalid=1`, `mixture_cutoff=2`,
`mixture_budget=3`. A failed initialization leaves the object unusable for
evaluation: scalar functions return NaN and weight arrays are empty. Invalid
probabilities and NaN evaluation inputs return NaN; zero-density events have
log density -infinity. A status code from initialization cannot verify the
behavior of arbitrary callbacks at every argument. Finite probability and
quantile calculations are subject to double precision, especially at nearly
degenerate support boundaries and for vanishing mixture weights.

## Verification

```sh
python tools/generate_otherdist_reference.py
python tools/verify_otherdist_gfortran.py --all --regressions --jobs 4
```

The reference generator computes independent SciPy weighted log sums and
numerical inversions, and analytic clipping transformations. It checks 188
upstream scalar PDF/CDF values (the reference generator compares atom masses
separately where upstream places them in its PDF). The Fortran tests pass 324
mixture probability cases, 140 mixture quantiles, 491 clipped probability
cases, 240 clipped quantiles, and 7,098 scalar comparisons. Maximum scaled
probability discrepancy 6.3891e-16; maximum scaled quantile discrepancy
9.3814e-14. The tests include 80,000 Poisson-mixture samples (checking
component frequencies and conditional moments) and 80,000 clipped-normal
samples (checking atom frequencies and mean), as well as disjoint supports,
weights with normalized values below real64 underflow, tiny atom
probabilities, degenerate laws, scale extremes 1e-150 and 1e150, and invalid
inputs. GNU Fortran 14.2 with runtime checks enabled; FPM unavailable.
All 220 library source units and 623 test/example sources compiled or were
reused from the verified build. All 21 earlier runtime regression suites
passed. The linker emitted executable-stack warnings
associated with callback procedures.

## Recommended next development

Implement the general continuous-distribution goodness-of-fit statistics
from `statsmodels.sandbox.distributions.gof_new.GOF` and `asquare`: one-sided
and two-sided Kolmogorov-Smirnov, Kuiper, Cramer-von Mises, Watson U^2,
Stephens' circular statistic A, and Anderson-Darling A^2, with stable
log-tail callbacks, appropriate null calibrations and Monte Carlo p-values.
This extends the existing Lilliefors and normal-specific Anderson-Darling
procedures to arbitrary specified continuous null distributions.
