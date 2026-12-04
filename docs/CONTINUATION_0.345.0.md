# v0.345.0 — Upstream one-way ANOVA inference and power simulation

## Scope

This release returns to translating algorithms actually present in Python
statsmodels. The numerical reference is statsmodels 0.14.6, with its documented
`statsmodels.stats.oneway` APIs; the same functions are also documented in
statsmodels 0.15.0. The Fortran algorithms reuse `statsmodels_oneway` and
`statsmodels_power`, without additional external dependencies. All new public
interfaces are exported through `statsmodels`.

- `confint_noncentrality(f_stat,df,alpha,status)` returns a length-two vector of
  noncentral-F confidence limits. `df` is a two-element real array, alpha
  defaults to 0.05, and status is an optional output. A bracketed bisection
  inverts the CDF as a function of noncentrality. Endpoints are constrained
  to be nonnegative: if the central F CDF is at or below the target, the
  corresponding bound is zero. This reproduces the boundary convention of
  SciPy's nonnegative inversion rather than returning negative values. For
  very small F both endpoints can be zero; this boundary result is not a
  proof that the true effect is exactly zero. Supported alpha >= 1e-8, df <=
  1e7, F <= 1e100, and noncentrality <= 1e6. Status 1 denotes invalid input,
  status 2 an unsuccessful inversion or an out-of-range numerical result;
  do not use outputs with nonzero status.
- `confint_effectsize_oneway(f_stat,df,alpha,nobs)` returns
  `oneway_effectsize_ci_results`, containing `ci_nc`, `f2`, `eta2`,
  `ci_omega2`, `ci_f`, `ci_eta`, and `ci_f_corrected`, all two-element arrays.
  The default total sample size is df(1)+df(2)+1. The transformations match
  upstream; omega-squared endpoints may be negative. The method assumes
  a noncentral F model; it does not guarantee exact inference for a general
  heteroskedastic/approximate-F statistic.
- `convert_effectsize_fsqu(f2,eta2)` returns `oneway_effectsize_results` with
  both squared effect sizes; provide exactly one nonnegative finite input
  (eta2 must be strictly below 1). `f2_to_wellek`, `wellek_to_f2` and
  `fstat_to_wellek` implement the published conversions; the last returns
  **squared** Wellek effect size. Conversion functions are elemental.
- `simulate_power_equivalence_oneway(means,nobs,equiv_margin,vars,k_mc,trim_frac,
  options_var,margin_type,seed,alpha)` performs independent normal simulations
  and evaluates the same ANOVA-equivalence procedure as upstream. Only the
  first three arguments are required. `vars` defaults to ones, `k_mc` to
  1000, trim fraction to 0, methods to `unequal`, `equal`, `bf`, margin type
  to `f2`, seed to 12345, and alpha to 0.05. `nobs` is an integer vector.
  It supports 2–256 groups (upstream 0.14.6 simulation is limited to four),
  original rather than trimmed group sizes in the equivalence margin as in
  the upstream simulator, and a common draw across requested methods. The
  local Park–Miller/Box–Muller generator does not modify global RNG state.
  `oneway_power_simulation_results` returns `pvalue(draw,method)`,
  `f_stat(draw,method)` (squared Wellek effect, not raw F), `reject`,
  `other(draw,3*method)` (critical F, critical effect size and power at zero
  in triplets), `power`, `mcse`, `methods`, `failed_draw` and `status`.
  The latter power summaries, local seed, arbitrary group counts and optional
  alpha are practical API enhancements, not distinct upstream algorithms.
  A failed draw invalidates the results; it is not silently discarded.
  Limits include 1e6 total observations, 1e5 draws, 1e8 total simulated
  observations, and null noncentrality <= 1e6. Large valid simulations may
  be slow because each draw requires noncentral-F probabilities and quantiles.

## Verification

`python tools/generate_oneway_inference_reference.py` generates 180 confidence
interval cases using SciPy's noncentral-F CDF and Brent inversion, also checking
upstream CDFLIB inversion (which can differ slightly). It generates 18 normal
simulation scenarios with 126 draws, 378 method evaluations, 2–6 groups,
unequal group sizes and variances, both margin types and multiple trimming and
alpha choices, using Python statsmodels' `anova_oneway` and
`equivalence_oneway_generic` on the same generated data.

`bash tools/verify_oneway_inference_gfortran.sh` passed with GNU Fortran 14.2:
5,922 numerical checks in each of the checked and optimized builds; maximum
scaled discrepancies 9.31e-14 and 1.17e-13 respectively. The test additionally
checks invalid arguments. The full public umbrella was recompiled with the
new one-way module and the previous build's 245 unchanged library objects;
all unchanged source files were byte-compared against the cached source.
The integrated example linked and ran. This release did not rerun the entire
previous test suite; FPM was unavailable, and a pre-existing executable-stack
linker warning remains in an unchanged module.

## Documentation and priorities

The README now labels the recent extensions separately. See
`IMPLEMENTED_EXTENSIONS.md`, `PROPOSED_EXTENSIONS.md`, and
`UPSTREAM_TRANSLATION_GAPS.md`. Prioritize missing upstream algorithms and
check newer Python versions before returning to independent extensions.
