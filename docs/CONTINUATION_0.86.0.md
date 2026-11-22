# Statsmodels → Fortran continuation v0.86.0

Date: 2026-11-15. Previous release: [`CONTINUATION_0.85.0.md`](CONTINUATION_0.85.0.md).

## New family: `statsmodels.stats.multitest`

This release adds `src/multitest.f90`, an **independent Fortran 2008**
implementation of multiple-testing corrections. It supplies the three principal
Python entry points through the public `statsmodels` umbrella module in both
FPM package variants:

| Procedure | Purpose |
|---|---|
| `multipletests(pvalues, alpha, method, maxiter, is_sorted, returnsorted)` | Familywise error rate and false discovery rate correction |
| `fdrcorrection(pvalues, alpha, method, is_sorted)` | Benjamini–Hochberg (`'indep'`) or Benjamini–Yekutieli (`'negcorr'`) |
| `fdrcorrection_twostage(pvalues, alpha, method, maxiter, is_sorted)` | Two-stage or iterated BH (`'bh'`) / BKY (`'bky'`) FDR correction |

All arguments are optional except `pvalues`, a one-dimensional array of
`real(real64)` p-values. `alpha` defaults to `0.05`, `maxiter` to `1`,
`is_sorted` and `returnsorted` to `.false.`, and the `multipletests` method
to `'hs'` (Holm–Šidák), matching statsmodels 0.14.6. With `maxiter=-1`,
the two-stage methods iterate up to `n` times. With `maxiter=0`, only the
initial BH/BKY stage is used.

### Supported correction methods

| `method` | Algorithm / applicability |
|---|---|
| `'bonferroni'` (`'b'`, `'bonf'`) | Bonferroni, single-step FWER |
| `'sidak'` (`'s'`) | Šidák, single-step FWER |
| `'holm-sidak'` (`'hs'`) | Sequentially rejective Holm–Šidák FWER |
| `'holm'` (`'h'`) | Holm–Bonferroni step-down FWER |
| `'simes-hochberg'` (`'sh'`) | Hochberg step-up FWER, under suitable dependence assumptions |
| `'hommel'` (`'ho'`) | Hommel closed Simes-based FWER |
| `'fdr_bh'` (`'fdr_i'`, `'fdr_p'`, `'fdri'`, `'fdrp'`) | Benjamini–Hochberg FDR |
| `'fdr_by'` (`'fdr_n'`, `'fdr_c'`, `'fdrn'`, `'fdrcorr'`) | Benjamini–Yekutieli FDR, with harmonic factor |
| `'fdr_tsbh'` (`'fdr_2sbh'`) | Two-stage / iterated BH FDR |
| `'fdr_tsbky'` (`'fdr_2sbky'`, `'fdr_twostage'`) | Two-stage / iterated BKY FDR |
| `'fdr_gbs'` | Gavrilov–Benjamini–Sarkar experimental FDR method |

Algorithm choice is consequential: BH, Hochberg, and two-stage procedures
need their stated assumptions on dependence among hypotheses. BY is the
more conservative option for arbitrary dependence. For small family sizes
FWER controls the probability of *any* false discovery; FDR controls the
expected proportion of false discoveries among rejections.

### Result type

All procedures return `type(multitest_results)`:

- `status=0` and `message='OK'` on success; nonzero `status` for invalid input.
- `reject(:)` — logical rejection decisions.
- `pvalues_corrected(:)` — adjusted p-values, clipped to `[0,1]`.
- `alpha_sidak`, `alpha_bonferroni` — single-step critical values.
- `ntests`, `alpha`, and `method`.
- `m0` and `alpha_stages(:)` — additional diagnostics for two-stage methods;
  `m0=-1` and no stages for other corrections.

By default, outputs retain **the original p-value order**, even though
calculations sort internally. `is_sorted=.true.` requires sorted input;
`returnsorted=.true.` requests sorted output. Sorting is an O(n log n)
**stable mergesort**; Hommel requires O(n²) work. A sorted input that is not
actually nondecreasing is rejected rather than silently processed.

All inputs must be finite and between 0 and 1, the input must be nonempty,
and `alpha` must lie strictly between 0 and 1. Unlike the Python reference,
invalid numerical inputs return nonzero status rather than being propagated
as NaNs. The implementation uses double precision, evaluates the Šidák
formula stably for tiny p-values, and handles p-values exactly 0 or 1.

**Compatibility boundary:** In statsmodels 0.14.6, fully iterated two-stage
FDR can report a `+Infinity` stage threshold if all hypotheses become
rejected at an intermediate stage. The matching Fortran implementation
preserves this corner-case behavior, including the resulting corrected
p-values. `alpha_stages(:)` may consequently contain infinity. The two-stage
adjusted p-values depend on the chosen `alpha` and cannot be reused at another
alpha level without refitting.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : multipletests, multitest_results
implicit none
type(multitest_results) :: fit
real(real64) :: pvalues(5)
pvalues = [0.003_real64,0.15_real64,0.02_real64,0.008_real64,0.7_real64]
fit = multipletests(pvalues, alpha=0.05_real64, method='fdr_bh')
if (fit%status /= 0) error stop 'FDR failed'
print *,fit%pvalues_corrected
print *,fit%reject
end
```

A complete runnable example is at `example/multitest_example.f90`.
The new standalone module has no added BLAS, LAPACK, SciFort or external
package dependencies and requires no modifications to older estimators.

## Verification

```bash
bash tools/verify_multitest_gfortran.sh
```

This builds the new module and its test program from scratch with
`gfortran -std=f2008 -O2 -fcheck=all`, then compiles and runs a public
namespace example. The reference data are precomputed and checked into
`test/fixtures/multitest_reference.txt`; they require no Python installation
at Fortran test time. Recreate the fixtures with:

```bash
python tools/generate_multitest_fixtures.py
```

Reference generation is pinned to Python statsmodels **0.14.6**. The fixture
covers 1,044 independently generated method, input size, significance-level,
iteration, sorting and edge-case configurations, including direct calls to
`fdrcorrection` and `fdrcorrection_twostage`. Separate Fortran tests reject
invalid p-values, alpha, method aliases, and incorrectly declared sorted
input. The maximum absolute discrepancy in the new reference comparisons
was approximately **1.11e-14** in the original GNU Fortran run. Both package
variants run the same numerical test suite.

The standalone tests and example verify the new code in isolation. The full
`fpm test` suite and a clean, complete whole-library build have not yet been
verified because FPM was unavailable in the development environment.

## Next statistical family

Implement `statsmodels.stats.power`: one- and two-sample t-test power,
normal approximation power, F-test/ANOVA power, and sample-size calculations
via noncentral distributions. This introduces **new algorithms** rather than
further optimizing existing modules.

## References

- statsmodels 0.14.6 `multipletests`:
  https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.multitest.multipletests.html
- `fdrcorrection` and `fdrcorrection_twostage`:
  https://www.statsmodels.org/v0.14.6/_modules/statsmodels/stats/multitest.html
