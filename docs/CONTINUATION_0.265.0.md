# v0.265.0: Mancl–DeRouen bias-reduced GEE covariance

Adds the covariance estimator corresponding to `GEE.fit(cov_type="bias_reduced")`
in statsmodels 0.14.6, following Mancl and DeRouen (2001), "A covariance
estimator for GEE with improved small-sample properties", Biometrics 57,
126–134, doi:10.1111/j.0006-341X.2001.00126.x.

## Interface

```fortran
use statsmodels, only: gee_fit, gee_results
! x includes an intercept if desired.
fit = gee_fit(y,x,groups,family="poisson",cov_struct="exchangeable", &
    cov_type="bias_reduced")
if (fit%status /= 0) error stop fit%message
if (.not. fit%bias_reduced_available) error stop "Covariance unavailable"
print *, fit%params, fit%bse, fit%cov_robust_bc
```

The trailing optional character argument `cov_type` is accepted by `gee_fit`
(independence and exchangeable), `gee_ar1_fit`, `gee_nested_fit`,
`gee_unstructured_fit` and `gee_stationary_fit`. It accepts `robust` (the
unchanged default), `naive`, and `bias_reduced`. The three previously supported
families (Gaussian identity, Bernoulli-logit and Poisson-log), association
estimation, offsets, model-specific safeguards and prediction are unchanged.
No change is made to the coefficients or fitted association parameters by
selecting covariance. `bse`, `zvalues`, and `pvalues` refer to the selected
covariance. `cov_robust` and `cov_naive` retain their original meaning and
remain accessible even when another covariance type is selected.

New inherited `gee_results` fields:

- `cov_type`: selected covariance type.
- `cov_robust_bc`: Mancl–DeRouen covariance, allocated only for
  `cov_type="bias_reduced"` after a usable coefficient fit.
- `bias_reduced_available`: whether all cluster correction systems were
  numerically usable and at least two independent clusters were observed.
- `bias_reduced_failed_clusters`: count of unusable deletion systems.

The same fields are inherited by nested, unstructured and stationary results.
If a cluster deletion makes the information matrix numerically singular,
`cov_robust_bc`, `bse`, `zvalues`, and `pvalues` are set to quiet NaNs, while
`params`, the ordinary covariance matrices, and the fit convergence status
are retained. Always check both `status` and `bias_reduced_available`.
For zero standard errors the selected naive and bias-reduced z and p
statistics are undefined (quiet NaNs). The legacy default robust behavior
is retained. The covariance selector is not accepted by SCAD or categorical
GEE in this checkpoint.

## Algebra and implementation

Write `V_g` for the working covariance (without the common dispersion factor),
`D_g` for the derivative of the marginal mean with respect to the coefficient
vector, and `r_g` for the response residual. Then

```
B_g = D_g^T V_g^{-1} D_g
s_g = D_g^T V_g^{-1} r_g
B = sum_g B_g
H_g = D_g B^{-1} D_g^T V_g^{-1}
```

The Mancl–DeRouen covariance uses the adjusted residual
`(I-H_g)^{-1} r_g`. Multiplying by `D_g^T V_g^{-1}` on the left yields the
adjusted score `(I-B_g B^{-1})^{-1} s_g`. Applying the outer sandwich bread
`B^{-1}` gives the coefficient-space influence

```
u_g = (B - B_g)^{-1} s_g
cov_robust_bc = sum_g u_g u_g^T
```

This is algebraically identical to the observation-space correction and
independent of the common dispersion. It avoids an additional dense
cluster-size square matrix and needs only coefficient-size work arrays,
with O(p^3) correction work per cluster. The existing structured precision
operators compute the cluster information and scores in a second pass at
the final fitted means and correlations. This additional pass is skipped
for `robust` and `naive`. No cluster-by-coefficient-by-coefficient array is
stored. Existing solver storage requirements still apply (in particular the
unstructured model uses dense working matrices for each observed schedule).

The deletion information is symmetrized and scaled by the square roots of the
full information diagonal, and Cholesky-factorized. Nonpositive pivots and
Cholesky diagonals at or below 1e-6 (scaled pivots at or below 1e-12) indicate
unusable deletion systems. This conservative tolerance avoids returning
exploding estimates for nearly unidentified models. No pseudoinverse or
silent fallback to ordinary sandwich inference is used. The correction is
computed at the fitted coefficients, not by actually refitting GEE after
each cluster is deleted. It is not a cluster jackknife, and it does not
change the normal reference distribution to a small-sample t distribution.

## Verification

`tools/generate_gee_bias_reduced_reference.py` produces 205 datasets using
24 complete statsmodels independence/exchangeable fits and the 181 earlier
AR(1), nested, unstructured and stationary independent reference fits. Every
reference covariance is computed via dense observation-space leverage
solves, and cross-checked against statsmodels' own covariance calculation
at the same independently fitted coefficients and fixed working correlation
matrices. The latter avoids conflating differences in earlier association
estimation policies with covariance calculations. The generator additionally
checks the coefficient-space identity directly. The Fortran test validates
coefficients, naive and ordinary robust covariance, bias-reduced covariance,
standard errors, z and p values, and selector invariance. Analytical tests
cover singleton-cluster HC3 equivalence, two 30,000-observation clusters,
single-cluster failure and full-rank fits made singular by deleting a cluster.

See `docs/BUILD_VERIFICATION_0.265.0.md` for executed build/test results.

```text
fpm build
fpm test --target test_gee_bias_reduced
fpm run --example gee_bias_reduced_example
```

Alternatively, use `python tools/verify_gee_bias_reduced_gfortran.py --all
--regressions --jobs 4` from the project root (GNU Fortran required).

## Limitations and next steps

Observation weights, categorical and regularized GEE corrections, alternative
finite-cluster reference distributions and additional leverage corrections
are not included. All existing family and working-correlation limits still
apply. Native Windows FPM verification is outstanding.

A possible next algorithm is the GEE quasi-likelihood information criterion
(QIC/QICu), corresponding to `GEE.qic` and `GEEResults.qic` in statsmodels,
for comparing marginal mean and working-dependence specifications.
