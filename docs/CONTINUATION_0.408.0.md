# v0.408.0 — GLM term-wise Wald tests

## API

All three ordinary GLM result types (seven families) and generalized
constrained GLM results expose `wald_test_terms`. It constructs a sequence
of joint linear Wald tests without refitting. The result is a
`glm_wald_term_results` object with `status`, `message`, `distribution` and
an allocatable `rows(:)` array. Each `glm_wald_term_row` contains a `name`
and a `test` of type `glm_wald_results` (statistic, pvalue, df_num,
df_denom, n_restrictions, distribution, status and message).

```fortran
terms = fit%wald_test_terms( &
    [character(len=12)::'intercept','treatment','treatment','control'], &
    skip_single=.true., combine_terms=['treatment'])
```

There is one label per fitted coefficient, including an inserted intercept.
Equal case-sensitive labels (ignoring trailing blanks) denote one term,
even for noncontiguous columns. Terms appear in first-occurrence order.
Without `term_names`, each coefficient is a singleton named x1, x2, etc.
No formula parser or implicit categorical encoding is provided.

`skip_single` omits singleton base terms only. `combine_terms` appends
joint tests of all columns belonging to terms whose labels contain each
case-sensitive substring, including singleton terms otherwise skipped.
Combined tests are listed in supplied order, and may overlap with each
other or duplicate an existing term, matching upstream behavior. An empty
or unmatched substring is an input error rather than an empty hypothesis.

`extra_constraints` is an optional array of `glm_wald_constraint`, each
containing an allocatable character `name`, real matrix `r`, and optional
allocatable real vector `q`. All extra tests are appended in input order;
unallocated q means zero. A nonzero q is a convenience extension of upstream's
term-table interface, reusing the existing Wald engine.

`use_f` defaults to the fitted `use_t`; `df_resid_inference` is used for F
inference, falling back to residual df for older results. The standalone
`glm_wald_test_terms(params,cov,term_names,skip_single,combine_terms,`\
`extra_constraints,use_f,df,basis)` defaults to chi-square, with optional
projected covariance in the columns of `basis`. The same engine handles
constrained results in the free coefficient space.

Malformed metadata, invalid covariance dimensions or invalid F df cause
nonzero table status. Individual untestable hypotheses are retained with
nonzero row test status and NaN statistic/pvalue, without suppressing other
valid tests. An empty successful table is allowed when skipping all terms.
As in v0.407.0, effective numerator df is the restriction covariance rank;
`n_restrictions` retains the original restriction count (upstream's table
reports the latter). No multiplicity or selection adjustment is implied.

## Verification

`tools/generate_glm_wald_terms_reference.py` uses statsmodels 0.14.6 and
Patsy term metadata on the existing 102 deterministic family/link datasets
(34 combinations). Each of 714 ordinary configurations checks grouped
terms, skipped singleton terms, two overlapping substring combinations,
extra restrictions, and singleton regressors without formula metadata.
34 equivalent reduced-model constrained fits provide additional references.
`test/test_glm_wald_terms.f90` passed 2,244 reference tables comprising
8,908 valid rows and 26,724 numerical comparisons (statistic, p-value,
reference df), with maximum scaled error 1.8012595406212714e-7.
Additional checks cover noncontiguous columns, duplicated labels and tests,
fully fixed coefficient space, nonzero extra targets, redundant and inconsistent
restrictions, fractional df, explicit reference distribution override,
empty tables, malformed metadata, and unfitted results.

All 255 library source units compiled with GNU Fortran 14.2 using
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
All 56 previous targeted regression programs and 36 examples passed, as
well as the new test and example. Run
`python tools/verify_glm_wald_terms_gfortran.py` to reproduce the targeted
build and tests. The existing executable-stack linker warning remains.
FPM, optimized builds, Windows and the complete historical runtime suite
were not tested. The historical QIF fixture is still absent.

## Next work

Student-t inference for selected-model refits, followed by generalized
constrained prediction aggregation and other remaining upstream inference
options. Formula parsing is outside the numerical translation scope.
