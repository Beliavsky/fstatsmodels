# v0.289.0 — discrete information-theoretic statistics

## Scope and interfaces

Motivated by `statsmodels.sandbox.infotheo` (statsmodels 0.14.6). All new
interfaces are available from `statsmodels_infotheo` and the public
`statsmodels` umbrella. Real arguments and results use `real(dp)`
(`dp=real64`). Functions return IEEE NaN for invalid inputs, except
`discretize` (zero-length result) and `empirical_joint` (nonzero status and
message). No additional compiled dependency is needed; the module uses
existing `scifort_math` utilities.

- `shannonentropy(px,logbase)` accepts a vector or joint probability matrix;
  as upstream, individual entries must belong to [0,1], but the sum is not
  required to equal 1. Returns `-sum(p*log(p))/log(base)` with `0 log 0=0`.
  `shannoninfo(px,logbase)` is elemental, including +infinity at zero.
- `renyientropy(px,alpha,logbase,measure)` accepts a vector of probabilities
  and order alpha >= 0, including IEEE positive infinity. Default order 1,
  default measure `'R'` (Renyi). Measure `'T'` or the separate function
  `tsallisentropy(px,alpha,logbase)` computes Tsallis entropy. Both use
  `S=sum(p**alpha)` over positive probabilities. Renyi entropy is
  `log(S)/(1-alpha)/log(base)`, Tsallis entropy is
  `(S-1)/(1-alpha)/log(base)`. For alpha=0 use the number of positive
  probabilities; for alpha=1 return Shannon entropy; for infinity return
  min-entropy for Renyi, zero for Tsallis. For orders near one the normalized
  probability sum is evaluated using `expm1` and `log1p`, not subtraction of
  two nearly equal numbers. Log scaling and a separate maximum term preserve
  rare-event contributions in near-degenerate distributions.
- `condentropy`, `mutualinfo`, `corrent`, `covent` each accept either a joint
  matrix `w` alone (and optional `logbase`), or `px,py,pxpy,logbase`, where
  the optional joint matrix is omitted to assume independence. **Rows are
  Y categories and columns are X categories** throughout, matching the
  upstream `outer(py,px)` convention. Marginal distributions must agree with
  the joint distribution. `condentropy(w)` is H(X|Y), `mutualinfo(w)` is
  I(X;Y), `corrent(w)` is I(X;Y)/H(Y) (undefined if H(Y)=0), and `covent(w)`
  is the variation of information H(X|Y)+H(Y|X). It is not a covariance in
  the ordinary moment sense. Transpose `w` to exchange X and Y. The
  divergence formulation of mutual information avoids cancellation from
  subtracting large entropies, including a log-domain fallback when the
  independence probability underflows.
- `crossentropy(p,q,logbase)` and `kl_divergence(p,q,logbase)` return
  `-sum(p*log(q))/log(base)` and `sum(p*log(p/q))/log(base)`, respectively.
  A positive p paired with zero q gives +infinity. Zero p terms have the
  usual limiting interpretation. KL uses centered, nonnegative contributions
  and a Taylor series when p and q are nearly equal.
- `information_divergence(p,q,alpha,logbase,measure)` returns the Tsallis
  relative entropy (default `'T'`) or Cressie-Read divergence (`'CR'`).
  In this order convention, with `S=sum(p**alpha*q**(1-alpha))`, Tsallis
  divergence is `(S-1)/(alpha-1)/log(base)` and Cressie-Read divergence is
  `(S-1)/(alpha*(alpha-1))/log(base)`. This Cressie-Read order corresponds
  to lambda=alpha-1 in the usual power-divergence parameterization. At
  alpha=1 both use KL(p||q); at alpha=0 Tsallis gives q mass outside the p
  support and Cressie-Read gives KL(q||p). Nonnegative finite orders only.
  The implementation uses centered scalar terms, swapping p and q for
  alpha<1/2 to maintain the order-zero limit. `gencrossentropy(px,py,pxpy,
  alpha,logbase,measure)` applies the same divergence to the joint and the
  product of its margins. At alpha=1 this is mutual information.
- `logbasechange(a,b)` returns the multiplier log(a)/log(b) to convert a
  value expressed in base a to base b. `natstobits` and `bitstonats` are
  elemental. Default logarithm base is 2; specify `exp(1.0_dp)` for nats.
  Valid bases are finite and >1. The generalized measures are divided by
  log(base) as a unit convention, so their order-one limit is in the same
  units as Shannon entropy.

Except Shannon entropy/self-information, probability arguments must have
entries in [0,1] and total mass within 1e-10 of one. Accepted distributions
are normalized internally (marginal checks use relative 1e-10 tolerance).
For extremely small tails, results may still be limited by floating-point
range and rounding. No estimation of differential entropy is provided.

## Empirical distributions

`discretize(x,method,nbins)` returns a 1-based integer bin label for each
finite real observation. Default `nbins=floor(sqrt(size(x)))`.
`method='ef'` (or `'equal-frequency'`, default) uses
`ceil(nbins*average_rank/n)`, exactly preserving tied ranks (empty bins
possible). Sorting is O(n log n); integer arithmetic computes bin boundaries.
`method='ew'` (or `'equal-width'`) uses `nbins` equal intervals spanning
[min(x),max(x)], left-closed/right-open except the last, which includes the
maximum. Constant inputs enter bin one for equal-width binning. Extreme
ranges that would overflow subtraction are scaled first. Invalid inputs
return an empty integer array.

`empirical_joint(x,y,weights,max_cells)` accepts equal-length integer
category labels (including negative labels) and optional finite nonnegative
real observation weights. It returns `empirical_joint_results`, with
`status`, `message`, sorted `xlabels` and `ylabels`, `probabilities(ny,nx)`,
`px(nx)` and `py(ny)`. Weights are scaled by their maximum before accumulation
so large weights do not overflow. Labels with zero total weight are kept.
The dense joint table is limited by optional `integer(int64) max_cells`
(default 10 million cells), and default integer indexing limits. This is
not a sparse high-cardinality contingency-table implementation. Empirical
entropy and mutual information are plug-in estimates; no finite-sample bias
correction, hypothesis test, missing-data treatment or bin-count optimizer
is provided. Continuous-data results depend on the discretization chosen.

## Differences from upstream

The upstream log-base conversion, nats/bits conversion, nonunit-base Renyi
formula and infinite-order base handling are inconsistent with their stated
mathematical definitions. These are corrected. The unfinished Tsallis and
`gencrossentropy` calculations are implemented using the explicitly stated
conventions above. `covent` uses the documented sum of both conditional
entropies rather than the undefined upstream `condent` call. The upstream
conditional entropy also broadcasts the wrong dimension under its outer
product convention; the Fortran implementation consistently uses rows Y.
Equal-width binning uses actual fixed-width intervals instead of upstream's
floor-width, moving-boundary code that calls the obsolete `stats.fastsort`.
Direct comparisons with upstream use the mathematically valid subset of its
interfaces, including transposing rectangular joint matrices to match the
working upstream conditional-entropy broadcasting convention.

## Verification

`tools/generate_infotheo_reference.py` constructs 936 entropy, 900
relative-divergence, 1008 joint-distribution, 192 discretization, and 40
empirical-joint cases (3076 cases). It uses 400-decimal-digit mpmath for
independent formulas, NumPy/SciPy for discretization and table references,
and 128 direct upstream statsmodels checks. `test/test_infotheo.f90`
performs 30176 scalar comparisons and additional edge checks, including
near-degenerate probabilities, probability values down to 1e-310,
near-identical distributions, orders near zero and one, zero supports,
positive infinity, invalid inputs, rank ties, overflow-safe equal-width
binning and large weights. The maximum scaled discrepancy (scaled by
max(1,abs(reference))) is 4.279e-13; selected tiny positive entropies and
relative divergences also pass separate relative-error checks.

```sh
python tools/generate_infotheo_reference.py
python tools/verify_infotheo_gfortran.py --all --regressions --jobs 4
```

Test reference generation requires Python, NumPy, SciPy, mpmath and
statsmodels; the Fortran test reads the included text fixture. GNU Fortran
14.2 was used with bounds/runtime checks and explicit-interface enforcement;
FPM was not installed. See `example/infotheo_example.f90`.

## Recommended next development

Implement continuous-time diffusion models from
`statsmodels.sandbox.tsa.diffusion`, including exact simulation and transition
densities for arithmetic Brownian motion, geometric Brownian motion,
Ornstein-Uhlenbeck and Schwartz log-price models, Brownian bridges,
Euler-Maruyama simulation with user-supplied drift/diffusion coefficients,
and likelihood-based parameter estimation. These are a distinct stochastic
process family rather than further refinements of the new entropy routines.

Integrated verification: 210 library source units and 603 test/example
sources compiled or reused, and 11 earlier runtime regression suites passed.
The linker emitted the pre-existing executable-stack warning from
`glm_power_enet.o`; no build or runtime test failed.
