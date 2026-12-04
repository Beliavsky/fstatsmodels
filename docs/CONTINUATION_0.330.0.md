# v0.330.0 — Martingale difference divergence

Adds `mdd_statistics`, `mdd_test`, `mdd_results`, and `mdd_test_results` in
`statsmodels_martingale_difference`, reexported by `statsmodels_dist_dependence`
and `statsmodels`. No additional Fortran dependencies. This independent
implementation extends statsmodels rather than translating an existing Python API.

## Usage

```fortran
use statsmodels, only : mdd_statistics, mdd_test, mdd_results, mdd_test_results, mdd_success
! x is real(real64), either n-vector or (n,p) matrix. y is an n-vector.
type(mdd_results) :: s
type(mdd_test_results) :: t
s = mdd_statistics(x,y)
t = mdd_test(x,y,nresamples=999,seed=12345,wild='mammen')
if (t%status == mdd_success) print *, t%statistic, t%pvalue
```

`mdd_statistics` requires at least two observations; `mdd_test` requires at
least four. Rows of a matrix `x` are observations. `y` is a scalar response
observed n times. The argument order is predictor then response. All values
must be finite, with matching sample lengths. `mdd_test` defaults to 199
resamples, seed 12345, method='wild', wild='rademacher'. Other accepted weights
are 'mammen' and 'normal'; method='permutation' selects response permutations
instead. `nresamples=0` calculates the observed statistic without p-values.

## Statistics and conventions

Reference: Shao and Zhang (2014), *Martingale Difference Correlation and Its
Use in High-Dimensional Variable Screening*, JASA 109, 1302–1318,
https://doi.org/10.1080/01621459.2014.887012. For U-centering, see Park, Shao
and Yao (2015), *Partial Martingale Difference Correlation*, Electronic
Journal of Statistics 9, 1492–1517, https://doi.org/10.1214/15-EJS1047.
For related wild-bootstrap theory, see Lee, Zhang and Shao (2020), *Testing
Conditional Mean Independence for Functional Data*, Biometrika 107,
331–346, https://doi.org/10.1093/biomet/asz070.

For observations (x_i,y_i), use A_ij = ||x_i-x_j||_2 and
B_ij = (y_i-y_j)**2/2. The D-centered matrices subtract the two row means
and add the grand mean. The biased squared MDD is the mean of the products
of the two D-centered matrices, including the diagonals. Its normalizer is
the product of their root mean squares; their normalized inner product
is the biased squared MDC. The latter is between zero and one. `mdd` and
`mdc` are the square roots of these biased estimates. For constant data the
biased correlation is defined as zero. `distance_variance_x` and `variance_y`
are the root mean squares of the D-centered A and B matrices, respectively;
the latter equals the empirical variance of y using denominator n.

The U-centered matrix for zero-diagonal raw A is

    Au_ij = A_ij - (sum_k A_ik + sum_k A_jk)/(n-2)
                 + sum_kl A_kl / ((n-1)*(n-2)), i /= j
    Au_ii = 0

and likewise Bu. The unbiased squared MDD is sum(Au*Bu)/(n*(n-3)).
The bias-corrected squared MDC is this numerator divided by the product of
the two U-centered norms, using the same denominator in each inner product.
The ratio itself is not generally unbiased. Both signed quantities may be
negative; they must not be square-rooted. The signed correlation is bounded
by [-1,1] by Cauchy–Schwarz. For n<4 both U statistics are quiet NaNs and
`unbiased_available` is false. A near-zero U-centered norm is considered
degenerate when <=64 machine eps times the corresponding D-centered norm;
then `unbiased_nondegenerate` is false and the signed correlation is zero.

The implementation shifts and power-of-two scales data to avoid overflow in
pairwise differences and to preserve representable changes around large
common offsets. Constant columns do not determine the scaling. Physical
units are restored after computing the statistics. If an individual result
is too large for real64, that field is NaN and `units_overflow` is true;
other fields, dimensionless correlations and inference remain usable when
status is zero. Underflow to zero for unrepresentably small results is
possible. As with other Euclidean distance methods, separate rescaling of
predictor columns changes the metric; standardize them before calling if
that is desired. Common nonzero scaling of x or y preserves MDC.

## Inference

The null hypothesis is E(y|x)=E(y). With H=Au*Bu (elementwise product),
D=||Au||_U * ||Bu||_U and q=n*(n-3), the observed test statistic is

    T = n*sum(H)/(q*D).

In the wild-bootstrap version, replace H_ij by H_ij*w_i*w_j for independent
mean-zero unit-variance multipliers, keeping D fixed. This is a
U-centered multiplier-bootstrap statistic (not a literal implementation
of any particular external software's finite-sample test). The permutation
version permutes the indices of Bu simultaneously in both dimensions;
its norm remains unchanged. Permutation inference is appropriate under
exchangeability, e.g. independent paired observations with X and Y
independent under the null; it is not generally valid for conditional-mean
independence with conditional heteroskedasticity. The wild test targets the
weaker conditional-mean null for independent pairs under suitable moment
and nondegeneracy conditions. Its p-values are asymptotic approximations,
not exact finite-sample probabilities. Neither test has a serial-dependence
or fitted-model residual correction. Do not directly apply these p-values
to overlapping time-series lag vectors as though the pairs were independent.

Both methods return (1 + #draws >= observed)/(B+1), using a numerical tie
tolerance 256*epsilon*max(1,abs(observed),abs(draw)). `mcse` is the plug-in
Monte Carlo uncertainty sqrt(p*(1-p)/(B+1)); it is not a sampling standard
error for MDD. `draws` contains the B dimensionless statistics, not p-values.
No global RNG state is changed. A local Park–Miller generator (multiplier
16807, modulus 2147483647) supplies uniform variates; the normal weights
use one Box–Muller cosine draw per observation. Seeds must lie between 1
and 2147483646. Fisher–Yates shuffles generate permutations with replacement
across replicates. No exact permutation enumeration is attempted.

Result status constants: `mdd_success=0`, `mdd_invalid=1`,
`mdd_degenerate=2` (test cannot be normalized), `mdd_budget=3`.
Do not use numeric results from unsuccessful calls. For nresamples=0,
pvalue and mcse are NaNs and draws is unallocated. In a degenerate test,
its nested `statistics` can still be valid, so consult the nested status.

## Complexity and resource limits

For p predictors and n observations, the statistics use two passes over
unique pairwise distances: O(n^2 p) time and O(np+n) working memory,
without allocating an n-by-n matrix. A test with resampling additionally
caches the packed upper triangle (U-centered A for permutations, or its
product with U-centered B for the wild bootstrap). Each draw then costs
O(n^2) time. Peak extra memory is O(np+n^2+B), with no full dense distance
matrix or replicate matrix. Guards limit np to 10 million, cached pairs to
8 million (64 MB), B to one million and the estimated work expression
n*(n-1)/2 * (2*p+B+2) to 200 million. Very large samples require a future
fast univariate algorithm or approximate multivariate methods.

## Verification

The Python reference uses dense projection matrices for D-centering and
explicit dense U-centered matrices, independently of the Fortran packed
triangle/two-pass implementation. It uses long-double internal arithmetic
and the same specified RNG sequence to check every resampling draw.

```text
python tools/generate_mdd_reference.py
python tools/verify_mdd_gfortran.py --all --regressions --jobs 4
bash tools/verify_dist_dependence_gfortran.sh
fpm run --example mdd_example
```

GNU Fortran 14.2.0 verification:

- 157 independent reference datasets, 6,680 numerical/metadata/validation
  checks; maximum scaled discrepancy 2.7964e-14 in the checked build.
- Optimized standalone build `-O3 -march=native`: all 6,680 checks passed;
  maximum scaled discrepancy 2.9046e-14.
- Integrated checked build (`-std=f2018 -Werror=implicit-interface -fcheck=all`):
  247 library units and 685 test/example source files compile, reusing
  verified objects for identical unchanged sources.
- Twelve previous runtime suites passed: distance dependence, Dominguez–Lobato,
  serial dependence, extended variance ratios, Chow–Denning, multiple breaks,
  long memory, ARFIMA, stability, breakvar, block jackknife and Diebold–Mariano.
- Restored the original distance-dependence reference fixture (previously
  omitted in reduced archives), and updated its standalone verification script
  to link the new module; it passes 4,989 checks, including 300 numeric and
  26 permutation cases. Strict count-callback compilation also passes.
- The integrated example uses both public umbrellas and detects nonlinear
  mean dependence (wild-bootstrap p-value 0.003 with 999 draws).
- FPM was not installed. Existing unrelated compiler/linker warnings remain;
  no build failures occurred. Numerical checks are not a statistical size
  or power study of the inference procedures.

## Suggested next development

Implement the martingale difference divergence matrix for multivariate
responses (Lee and Shao), including eigendecomposition, dimension-reduction
utilities and MDD-based variable screening. This extends the scalar-response
algorithm in this version. Another useful direction is a fast univariate
MDD estimator based on sorting and prefix sums.
