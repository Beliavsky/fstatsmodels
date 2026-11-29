# v0.322.0 — Nonparametric blocked-design rank tests

This release independently extends the rank-testing and multiple-comparison
capabilities of the statsmodels Fortran port with Friedman, Iman–Davenport,
Kendall W, Quade and Skillings–Mack tests. These are not claimed to be direct
translations of upstream statsmodels estimators. The existing SciFort beta,
gamma, normal and Student-t tails, Cholesky factorization and statsmodels
multiple-testing corrections are reused.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : friedman_test, iman_davenport, kendall_w, quade_test, &
    skillings_mack, blocked_rank_results, blocked_rank_posthoc, &
    blocked_posthoc_results, blocked_rank_success
! x(nblocks,ntreatments): rows are independent blocks, columns are treatments.
type(blocked_rank_results) :: fit
type(blocked_posthoc_results) :: pair
fit=friedman_test(x)
if (fit%status/=blocked_rank_success) error stop 'Check data'
! Incomplete blocks: x may contain IEEE quiet NaNs.
fit=skillings_mack(x)
pair=blocked_rank_posthoc(x,method='sign',p_adjust='holm')
```

Complete-block tests require at least two rows and two treatment columns,
with finite observations in every cell. The Skillings–Mack and paired sign
procedures omit NaN cells; infinities are invalid. Blocks must be mutually
independent and treatments exchangeable under the omnibus null, conditional
on the observed pattern of missing cells. No imputation is performed.

## Algorithms

For a complete design with b blocks and k treatments, let r_ij be the
within-block midrank minus (k+1)/2 and let S=sum(r_ij**2). With B equal to
sum of squared column rank totals divided by b, Kendall W=B/S and the
Friedman statistic is b(k-1)W. The tie factor is S/[b k(k²-1)/12]. The
upper-tail reference is chi-square(k-1). `friedman_test` also reports the
Iman–Davenport F statistic (b-1)B/(S-B) with degrees of freedom k-1 and
(b-1)(k-1). `iman_davenport` returns this statistic and its p-value in the
primary result fields. `kendall_w` returns W as a scalar (NaN on invalid
or degenerate inputs).

Quade weights each centered within-block midrank by the midrank of the
range of observations in that block. The F statistic is (b-1)B/(S-B)
using the weighted rank scores in place of r_ij and the same F degrees of
freedom. Both complete-block F statistics use a direct calculation of the
residual sum of squares to avoid cancellation near perfect concordance.
A nonzero numerator with zero residual sum of squares is reported as +Inf
with p=0 under the limiting F approximation. This is not an exact p-value.
Ranges are scaled by a common factor of two if a difference could overflow.
In extreme mixed-scale data this could merge distinct subnormal ranges.
Midranks are computed by stable mergesort.

For Skillings–Mack, within a block of m observed treatments, scale the
centered midranks by sqrt(12/(m+1)). Under permutation of the observed rank
scores, their covariance has diagonal v=sum(score²)/m and off-diagonal
-v/(m-1). The overall score vector A and covariance C sum the block
contributions. With `tie_adjust=.false.`, use the conventional untied
covariance (diagonal m-1, off-diagonal -1), even if the data are tied.
The default `tie_adjust=.true.` excludes blocks of fewer than two observed
treatments or zero score variance; it agrees with tie-corrected Friedman
on complete blocks. Both variants calibrate A^T C^+ A by a chi-square
approximation. The covariance is a graph Laplacian. Each informative
connected component has one zero direction, so a reference vertex is
removed per component, and the grounded principal submatrix is diagonally
scaled and factored by Cholesky. The resulting quadratic form equals the
pseudoinverse quadratic form without explicitly computing an inverse.
Isolated treatments and disconnected components are retained and diagnosed;
no between-component effects are identifiable. Degrees of freedom equal
k minus the number of components (including isolated treatments).

`blocked_rank_results` contains status, method, message, total block and
treatment counts, informative block count (Skillings–Mack), degrees of
freedom (`df`, `df1`, `df2`), primary statistic and p-value, complete-block
F statistic/p-value, tie factor, total and within score SS, concordance
(Friedman), mean ranks (complete-block tests), score sums, counts, and
Skillings–Mack score covariance and component labels. The `df` integer is
k-1 for complete-block tests and the covariance rank for Skillings–Mack.
`score_sums` are centered scores (Quade weighted; Skillings–Mack scaled).
Fields not relevant to a method are left at their defaults or unallocated.

## Post-hoc inference

`blocked_rank_posthoc(x,method,p_adjust,alpha)` defaults to the paired
sign test with Holm adjustment and alpha 0.05. `method='sign'` counts
positive, negative and zero differences without subtracting potentially
extreme measurements. Only observed pairs are used; equal values are
excluded from the binomial trial count. The exact two-sided conditional
binomial p-value is obtained from the incomplete beta function, avoiding
factorials and explicit summation. The statistic is (positive-negative)/2.
The null is equal probabilities of positive and negative differences among
nonzero observed pairs, assuming independence across blocks. It does not
require symmetric distributions of differences. All-tied or unobserved
pairs are flagged untestable and retained in the correction with p=1.

On complete designs, `method='friedman'` compares differences of mean
ranks with tie-adjusted normal calibration. `method='quade'` uses the
weighted score difference and the pooled within-score mean square with
Student-t calibration. A zero Quade residual variance yields a limiting
infinite statistic for nonzero differences, or an untestable pair for a
zero difference. These normal/t comparisons are approximate under the
complete-design model, not exact pairwise permutation tests. When other
treatments differ, these pooled null-based approximations need not have
strong familywise control. The default paired sign test with Holm or
Bonferroni is appropriate for controlling FWER for its marginal sign
nulls under the stated assumptions. `p_adjust='none'` bypasses correction;
other names are forwarded to `multipletests` (whose usual assumptions apply).
The method returns one entry for each i<j, signed in the direction j-i,
including the observed pair count, sign counts, raw and adjusted p-values,
testable and rejection flags. The tests are computed regardless of any
omnibus decision. No compact labels are inferred for untestable pairs.

## Status and limitations

`blocked_rank_success=0`, `blocked_rank_invalid=1`,
`blocked_rank_degenerate=2`, `blocked_rank_budget=3`,
`blocked_rank_numerical=4`. Inspect `message` for diagnosis. Omnibus
inference is asymptotic; exact/permutation-calibrated omnibus probabilities
are not provided. Small samples or sparse designs may require permutation
calibration externally. Missingness that depends on outcomes can invalidate
the null calibration. No observation weights or covariates are supported.
Skillings–Mack is limited to 512 treatments and uses dense covariance
storage, O(k²), with O(k³) factorization. Pairwise inference is limited to
256 treatments and uses O(b k²) counting. Complete tests use O(b k)
rank-score storage. No new external numerical library is required.

## Verification

Run `python tools/generate_blocked_rank_reference.py` (NumPy, SciPy,
statsmodels), then `python tools/verify_blocked_rank_gfortran.py --all
--regressions --jobs 4`. The new test passed 103 complete designs, 356
Skillings–Mack cases (both covariance conventions), 384 post-hoc tests and
5,245 pairs, totaling 80,678 numerical and decision checks. Independent
references use SciPy ranks, Friedman, F/chi-square/normal/t/binomial tails,
53 explicitly enumerated permutation covariance matrices, a dense
pseudoinverse quadratic form and statsmodels sign tests and p-value
adjustments. The maximum scaled error was 1.332e-12, maximum relative
positive probability discrepancy 5.652e-13, and smallest positive reference
probability 1.867e-301. Additional tests include perfect concordance,
all-tied blocks, missing columns, disconnected designs, invalid input,
underflow and 50,000 blocks. GNU Fortran 14.2, -std=f2018, -fcheck=all,
-Werror=implicit-interface. FPM was unavailable in the verification environment. All 243 library source
units and 669 test/example source files compiled or reused successfully. Five
prior runtime regression suites passed (rank multiple comparisons, multiple
testing, rank comparison, subset multiple comparisons and factorial
contrasts). The linker issued a pre-existing executable-stack warning.

## Suggested next development

Extend the existing `lpol_fiar` and `lpol_fima` lag-polynomial functions
from statsmodels.tsa.arima_process and sandbox.tsa.try_fi to practical
ARFIMA long-memory modeling: fractional filtering, exact ARFIMA(0,d,0)
autocovariances and spectra, efficient FFT convolution, and Whittle
likelihood estimation of the fractional integration parameter.
