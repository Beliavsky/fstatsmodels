# Continuation 0.335.0 — Volatility martingale difference divergence matrix

This snapshot extends v0.334.0 with `vmddm_fit` and `vmddm_results`.
It is an independent statistical extension of statsmodels, not a direct
translation of an existing Python API. Existing APIs are unchanged.

## Reference and definition

Lee, C. E. and Shao, X. (2020). Volatility Martingale Difference Divergence
Matrix and Its Application to Dimension Reduction for Multivariate Volatility.
*Journal of Business & Economic Statistics*, 38(1), 80–92.
https://doi.org/10.1080/07350015.2018.1458621
See also Lee's 2017 dissertation, Definition 3.2.1:
https://www.ideals.illinois.edu/items/103489/bitstreams/328897/data.pdf

Given a response vector Y, conditioning vector X and zero conditional mean,
write Sigma = E(YY^T). The population VMDDM is

    V = -E[(YY^T-Sigma)(Y'Y'^T-Sigma)^T ||X-X'||],

where the primed pair is an independent copy. It measures second-moment
matrix dependence. When the conditional mean is zero, these second moments
are conditional covariances. In particular, for a vector a, a^T V a is the
sum of scalar squared MDDs of the entries of (YY^T)a given X. Thus a null
space direction satisfies (E[YY^T|X]-Sigma)a=0, which implies constant
conditional variance of a^T Y. The converse need not hold if the conditional
cross-covariances of that projection vary. A changing cross-covariance can
produce positive eigenvalues even when all coordinate variances are constant.

The sample estimator implemented here is the exactly centered-outer-product
V-statistic. For aligned observations (x_i,y_i), define r_i=y_i if
`center=.false.` or r_i=y_i-mean(y) otherwise, and

    S = sum_i r_i r_i^T / n
    B_i = r_i r_i^T - S
    V_n = -sum_{i,j} ||x_i-x_j|| B_i B_j^T / n^2.

All distances are Euclidean in the supplied units. Centering the outer
products by their own sample mean (also in known-zero-mean mode) ensures
that sum_i B_i=0 mathematically, even for a finite sample with nonzero
sample mean. This is a deliberate finite-sample convention: do not subtract
the sample covariance of y from raw uncentered outer products. With
`center=.true.` both the outer products and S use sample-centered responses.
S always uses divisor n, not n-1. The estimator is positive semidefinite
in exact arithmetic and is not bias-corrected. A scalar response yields
ordinary squared MDD of r_i^2 given X.

If the conditional mean itself varies with X, the result concerns conditional
second moments, not necessarily conditional variances. Removing only a
constant sample mean does not estimate or remove a varying conditional mean.
Supply residuals from a suitable conditional-mean model if the scientific
goal is conditional covariance dependence. There are no significance tests
or statistical rank confidence intervals in this snapshot.

## API

```fortran
use statsmodels, only : vmddm_fit, vmddm_results, mdd_success
! The same names are available through statsmodels_tsa and
! statsmodels_dist_dependence, or statsmodels_martingale_difference.
type(vmddm_results) :: fit
fit = vmddm_fit(x, y, n_components=2, center=.true.)
if (fit%status == mdd_success) then
    print *, fit%matrix
    print *, fit%eigenvalues
    print *, fit%second_moment
    print *, fit%loadings
    print *, fit%scores
end if
```

Both arguments support rank-one vectors and rank-two matrices, independently.
Observations occupy rows. At least two aligned observations, positive
column dimensions and finite data are required. Options:

- `n_components`: number of response directions to retain, 0 through m;
  default is the numerical rank. This is not a statistical rank estimate.
- `center`: default false, appropriate for already demeaned/zero-mean
  responses. True subtracts the sample mean before making outer products.
- `rtol`: relative numerical rank threshold in [0,1), default
  `64*epsilon(1.0_dp)*m`.

The result extends `mddm_results`. Inherited `matrix` and `eigenvalues`
are in original units; eigenvalues are sorted descending, and eigenvectors
are orthonormal with deterministic sign normalization. Tiny negative
numerical eigenvalues are clipped by the shared Jacobi eigensolver interface.
`loadings` contains the first `n_components` eigenvectors; `scores` contains
the actual r responses projected onto those directions in original units.
For repeated eigenvalues, the individual basis vectors are not unique.
`rank` is numerical, `nobs`, `ndim`, `nresponse`, `used_sort` describe the
sample and algorithm, and `centered` reports the response convention.

`second_moment` is S in original units. `scaled_second_moment` and
`second_moment_exponent` retain it in power-of-two scaled form. Similarly,
`scale(scaled_matrix,scale_exponent)` and
`scale(scaled_eigenvalues,scale_exponent)` recover the original units when
representable. `units_overflow` indicates that an original-unit output
could not be represented and has been set to NaN; raw underflow to zero
is possible without setting this flag. The scaled matrices and eigenvectors
remain useful when the original units overflow/underflow. The VMDDM scales
by |c|*d^4 when X is multiplied by c and the responses by d. The distance
geometry is not invariant to separate rescaling of individual predictor
columns. There is no automatic standardization or whitening.

## Algorithms and numerical safeguards

The same common power-of-two scaling is used within all predictor columns,
and within all response columns. The conditioning geometry is translated
before scaling; a known-zero-mean response is scaled but not translated.
For sample-centered responses, translation before centering preserves
small differences around large offsets. Differences between outer products
are computed via the product-difference identity, relative to the first
outer product, before subtracting their mean. This helps retain variation
around almost constant nonzero second moments. The centered outer products
are again power-of-two scaled before accumulation. Original-unit scaling
is deferred until after eigendecomposition.

For a scalar conditioning variable, sort the n observations by x, and
let C_i=(B_(1)+...+B_(i))/n be a cumulative matrix in sorted order.
Then V_n is exactly

    2 sum_{i=1}^{n-1} (x_(i+1)-x_(i)) C_i C_i^T.

This follows from writing |x_i-x_j| as the sum of intervening adjacent
spacings and using sum_i B_i=0. The implementation uses short prefixes
and suffixes to reduce cancellation and skips tied thresholds. The cost
is O(n log n+n*m^3), where m is the response dimension, with
O(n*m^2+n*p) memory for p predictor columns.

For multivariate X, pairwise distance contributions are factored by
accumulating C_i=sum_{j>i} d_ij B_j/n before multiplying by B_i/n and
adding the transpose. This avoids a matrix multiplication at each pair.
Time is O(n^2*(p+m^2)+n*m^3), and memory is O(n*m^2+n*p), not O(n^2).
A compensated matrix sum reduces cancellation. If the entire accumulated
matrix is below a conservative roundoff estimate of the summed pair
contributions, it is treated as numerical zero. Extremely weak signals
near the resolution of the pairwise calculation cannot be reliably resolved.
A materially negative eigenvalue or eigensolver failure returns
`mdd_eigen_failure`. Loss of relative-scale information beyond binary64
precision remains possible.

Resource guards: response dimension <=128, estimated working element count
n*(p+m*m+m) <=10 million, and estimated pair/matrix operation count <=200
million. Exceeding a limit returns `mdd_budget`; invalid input returns
`mdd_invalid`. These guards depend on sample size and dimensions, not on
machine timing. Scalar conditioning remains practical for long samples.

## Verification

```sh
python tools/generate_vmddm_reference.py
python tools/verify_vmddm_gfortran.py --all --regressions --jobs 4
fpm run --example vmddm_example
```

The independent NumPy reference constructs the dense distance matrix and
contracts the separately centered outer-product columns, using long-double
arithmetic when available. The fixture includes 165 datasets. Tests cover
all four input rank combinations, constant and tied observations, covariance-only
signals, exact empirical nulls, rank-one responses, large offsets, near-constant
second moments, extreme scale exponents, orthogonal equivariance, scalar MDD
reduction, numerical rank, score and eigensystem reconstruction, invalid input
and resource limits. The closed-form scalar and rank-one response examples
with 100,000 observations pass. The checked and optimized builds both pass
3,215 checks, with maximum scaled discrepancy 1.98260e-12. The integrated
example verifies all three public module exports; it returns the matrix
0.5*I_2 for an example with constant marginal variances and changing covariance.

The integrated checked GNU Fortran 14.2 build compiled all 247 library
units and 695 test/example sources, reusing unchanged compiled units from
v0.334.0. All 17 selected earlier runtime regression suites passed. The
optimized VMDDM suite used `-O3 -march=native`. FPM was unavailable; the
preexisting unrelated GNU linker executable-stack warnings remain.

## Next development

Implement cumulative lagged VMDDM and principal volatility component
analysis (PVCA), with optional joint-lag conditioning and automatic numerical
or eigenvalue-ratio component selection. A conditional-uncorrelated-component
criterion based on the vectorized second-moment MDDM is a distinct extension.
Formal significance tests and bootstrap-based rank inference remain separate
future work.
