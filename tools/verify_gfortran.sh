#!/usr/bin/env bash
# Build/test the package directly with GNU Fortran when fpm is unavailable.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/.gfortran-build"
mkdir -p "$OUT"
cd "$OUT"
# Override optimization by setting GFORTRAN_OPT=-O0, -O1, -O2, or -O3.
OPT_FLAG="${GFORTRAN_OPT:--O1}"
flag=("$OPT_FLAG" -g -fcheck=all -ffree-line-length-none -J. -I.)
link=()
for mod in kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t linalg_svd; do
    gfortran "${flag[@]}" -c "$ROOT/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
for mod in statsmodels_regression statsmodels_tsa statsmodels_arima statsmodels_arima_mle statsmodels_sarimax statsmodels_diagnostic statsmodels_count_margins statsmodels_binary_margins statsmodels_glm statsmodels_discrete statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle statsmodels_count_compare statsmodels_ordered statsmodels_robust statsmodels_quantile statsmodels_nonparametric statsmodels_kernel statsmodels_conditional_kde statsmodels_sarimax_state statsmodels_var statsmodels_vecm statsmodels; do
    gfortran "${flag[@]}" -c "$ROOT/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for name in test_regression test_discrete test_zero_inflated test_count_joint_margins test_count_sandwich test_count_cluster test_count_restricted test_count_bootstrap_ci test_count_parametric test_count_parametric_ci test_count_adaptive_reps test_count_confidence_sequences test_count_simultaneous_mc test_count_simultaneous_models test_hurdle test_hurdle_zero_nb test_ordered test_rlm test_quantile test_nonparametric test_kernel_multivariate test_kernel_bandwidth_cv test_kernel_mixed test_conditional_kde test_tsa test_diagnostics test_glm test_stationarity test_adf_autolag test_arima test_arima_mle test_arima_diffuse test_sarimax test_sarimax_extra test_sarimax_diffuse test_sarimax_order test_sarimax_state test_var test_vecm test_vecm_inference test_vecm_seasonal test_vecm_diagnostics test_vecm_bootstrap_lr test_vecm_lr_null_bootstrap test_vecm_restrictions test_vecm_joint_weak_bootstrap test_vecm_joint_bootstrap test_vecm_alpha_lr test_vecm_joint_linear test_vecm_joint_linear_bootstrap test_vecm_multistart test_vecm_beta_multistart test_vecm_condition test_vecm_qr_stability test_vecm_cholesky_stability test_vecm_restriction_qr test_vecm_projection_stability; do
    gfortran "${flag[@]}" "$ROOT/test/$name.f90" ./*.o -o "$name"
    "./$name"
done
gfortran "${flag[@]}" "$ROOT/example/demo.f90" ./*.o -o demo
./demo
gfortran "${flag[@]}" "$ROOT/example/diagnostics_glm.f90" ./*.o -o diagnostics_glm
./diagnostics_glm

gfortran "${flag[@]}" "$ROOT/example/arima_stationarity.f90" ./*.o -o arima_stationarity
./arima_stationarity

gfortran "${flag[@]}" "$ROOT/example/arma_exact.f90" ./*.o -o arma_exact
./arma_exact

gfortran "${flag[@]}" "$ROOT/example/arima_diffuse.f90" ./*.o "${link[@]}" -o arima_diffuse
./arima_diffuse

gfortran "${flag[@]}" "$ROOT/example/sarimax_seasonal.f90" ./*.o "${link[@]}" -o sarimax_seasonal
./sarimax_seasonal

gfortran "${flag[@]}" "$ROOT/example/sarimax_diffuse_order.f90" ./*.o "${link[@]}" -o sarimax_diffuse_order
./sarimax_diffuse_order

gfortran "${flag[@]}" "$ROOT/example/sarimax_smoothing.f90" ./*.o "${link[@]}" -o sarimax_smoothing
./sarimax_smoothing

gfortran "${flag[@]}" "$ROOT/example/var_multivariate.f90" ./*.o "${link[@]}" -o var_multivariate
./var_multivariate

gfortran "${flag[@]}" "$ROOT/example/vecm_cointegration.f90" ./*.o "${link[@]}" -o vecm_cointegration
./vecm_cointegration

gfortran "${flag[@]}" "$ROOT/example/vecm_inference.f90" ./*.o "${link[@]}" -o vecm_inference
./vecm_inference

# v0.13.0 seasonal VECM example
gfortran "${flag[@]}" "$ROOT/example/vecm_seasonal_selection.f90" ./*.o "${link[@]}" -o vecm_seasonal_selection
./vecm_seasonal_selection

# v0.14.0 VECM residual diagnostic example
gfortran "${flag[@]}" "$ROOT/example/vecm_residual_inference.f90" ./*.o "${link[@]}" -o vecm_residual_inference
./vecm_residual_inference

# v0.15.0 cointegration LR and bootstrap IRF example
gfortran "${flag[@]}" "$ROOT/example/vecm_lr_bootstrap.f90" ./*.o "${link[@]}" -o vecm_lr_bootstrap
./vecm_lr_bootstrap

# v0.16.0 example: restricted-null likelihood-ratio bootstrap.
gfortran "${flag[@]}" "$ROOT/example/vecm_lr_null_bootstrap.f90" ./*.o -o vecm_lr_null_bootstrap
./vecm_lr_null_bootstrap

# v0.17.0 cointegration likelihood-ratio inference.
gfortran "${flag[@]}" "$ROOT/example/vecm_restrictions.f90" ./*.o "${link[@]}" -o vecm_restrictions
./vecm_restrictions

# v0.18.0 joint alpha/beta LR and null-residual weak-exogeneity bootstrap.
gfortran "${flag[@]}" "$ROOT/example/vecm_joint_weak_bootstrap.f90" ./*.o -o vecm_joint_weak_bootstrap
./vecm_joint_weak_bootstrap

# v0.19.0 null-constrained joint alpha/beta LR bootstrap.
gfortran "${flag[@]}" "$ROOT/example/vecm_joint_bootstrap.f90" ./*.o -o vecm_joint_bootstrap
./vecm_joint_bootstrap

# v0.20.0 general alpha likelihood-ratio and restricted bootstrap example
gfortran "${flag[@]}" "$ROOT/example/vecm_alpha_lr.f90" ./*.o "${link[@]}" -o vecm_alpha_lr
./vecm_alpha_lr

# v0.21.0 coupled linear adjustment/cointegration LR example.
gfortran "${flag[@]}" "$ROOT/example/vecm_joint_linear.f90" ./*.o "${link[@]}" -o vecm_joint_linear
./vecm_joint_linear

# v0.22.0 fully coupled VECM restricted-null bootstrap.
gfortran "${flag[@]}" "$ROOT/example/vecm_joint_linear_bootstrap.f90" ./*.o -o vecm_joint_linear_bootstrap
./vecm_joint_linear_bootstrap

# v0.23.0: multi-start optimizer and diagnostics.
gfortran "${flag[@]}" "$ROOT/example/vecm_multistart.f90" ./*.o "${link[@]}" -o vecm_multistart
./vecm_multistart

# v0.24.0: legacy beta-only and adjustment-space multi-start LR tests.
gfortran "${flag[@]}" "$ROOT/example/vecm_beta_multistart.f90" ./*.o "${link[@]}" -o vecm_beta_multistart
./vecm_beta_multistart

# v0.25.0 covariance condition diagnostics example.
gfortran "${flag[@]}" "$ROOT/example/vecm_condition.f90" ./*.o "${link[@]}" -o vecm_condition
./vecm_condition

# v0.26.0: robust VECM QR least squares and covariance factors.
gfortran "${flag[@]}" "$ROOT/example/vecm_qr_stability.f90" ./*.o "${link[@]}" -o vecm_qr_stability
./vecm_qr_stability

# v0.27.0: scale-free Cholesky whitening and solve-based Wald inference.
gfortran "${flag[@]}" "$ROOT/example/vecm_cholesky_stability.f90" ./*.o "${link[@]}" -o vecm_cholesky_stability
./vecm_cholesky_stability

# v0.28.0: QR restriction diagnostics and affine-constrained solves.
gfortran "${flag[@]}" "$ROOT/example/vecm_restriction_qr.f90" ./*.o "${link[@]}" -o vecm_restriction_qr
./vecm_restriction_qr

# v0.29.0: scale-stable VECM residual projections and subspace tests.
gfortran "${flag[@]}" "$ROOT/example/vecm_projection_stability.f90" ./*.o "${link[@]}" -o vecm_projection_stability
./vecm_projection_stability

# v0.30: robust regression (RLM)
gfortran "${flag[@]}" "$ROOT/example/robust_regression.f90" ./*.o "${link[@]}" -o robust_regression
./robust_regression

# v0.31.0: quantile regression
gfortran "${flag[@]}" "$ROOT/example/quantile_regression.f90" ./*.o "${link[@]}" -o quantile_regression
./quantile_regression

# v0.32.0: nonparametric LOWESS and kernel density estimation
gfortran "${flag[@]}" "$ROOT/example/lowess_kde.f90" ./*.o "${link[@]}" -o lowess_kde
./lowess_kde

# v0.33.0: KernelReg and multivariate Gaussian KDE
gfortran "${flag[@]}" "$ROOT/example/kernel_regression_multivariate.f90" ./*.o "${link[@]}" -o kernel_regression_multivariate
./kernel_regression_multivariate

# v0.34.0: kernel regression and multivariate KDE cross-validation
gfortran "${flag[@]}" "$ROOT/example/kernel_bandwidth_cv.f90" ./*.o -o kernel_bandwidth_cv
./kernel_bandwidth_cv

# v0.35.0: mixed continuous/categorical kernel regression and KDE.
gfortran "${flag[@]}" "$ROOT/example/mixed_kernels.f90" ./*.o "${link[@]}" -o mixed_kernels
./mixed_kernels

# v0.36.0: conditional kernel density for mixed response/conditioning variables.
gfortran "${flag[@]}" "$ROOT/example/conditional_kde.f90" ./*.o "${link[@]}" -o conditional_kde
./conditional_kde

# v0.37.0: discrete Probit and NB2 models.
gfortran "${flag[@]}" "$ROOT/example/discrete_models.f90" ./*.o -o discrete_models
./discrete_models

# v0.38.0 — Ordered Logit and Ordered Probit.
gfortran "${flag[@]}" "$ROOT/example/ordered_regression.f90" ./*.o -o ordered_regression
./ordered_regression

# v0.39.0 — Zero-inflated Poisson and NB2 regression.
gfortran "${flag[@]}" "$ROOT/example/zero_inflated_models.f90" ./*.o "${link[@]}" -o zero_inflated_models
./zero_inflated_models

# v0.41.0: censored-Poisson hurdle with truncated Poisson/NB2 main component.
gfortran "${flag[@]}" "$ROOT/example/hurdle_models.f90" ./*.o "${link[@]}" -o hurdle_models
./hurdle_models

# v0.42.0: censored-NB2 zero hurdle and delta-method marginal effects.
gfortran "${flag[@]}" "$ROOT/example/hurdle_nb_zero.f90" ./*.o "${link[@]}" -o hurdle_nb_zero
./hurdle_nb_zero

# v0.44.0: sandwich covariance and robust partial/joint marginal inference.
gfortran "${flag[@]}" "$ROOT/example/count_robust_inference.f90" ./*.o "${link[@]}" -o count_robust_inference
./count_robust_inference

# v0.45.0: cluster-robust count regression and t-based marginal inference.
gfortran "${flag[@]}" "$ROOT/example/count_cluster_inference.f90" ./*.o "${link[@]}" -o count_cluster_inference
./count_cluster_inference

# v0.46.0: crossed two-way clusters plus one-way wild-score multiplier example.
gfortran "${flag[@]}" "$ROOT/example/count_twoway_wild.f90" ./*.o "${link[@]}" -o count_twoway_wild
./count_twoway_wild

# v0.47.0: restricted-null wild-weighted score bootstrap with nonlinear refits.
gfortran "${flag[@]}" "$ROOT/example/count_restricted_wild.f90" ./*.o "${link[@]}" -o count_restricted_wild
./count_restricted_wild

# v0.48.0: studentized nonlinear weighted refits and grid-inverted null tests.
gfortran "${flag[@]}" "$ROOT/example/count_bootstrap_confidence.f90" ./*.o "${link[@]}" -o count_bootstrap_confidence
./count_bootstrap_confidence

# v0.49.0: adaptive confidence sets and synthetic-count null LR bootstrap.
gfortran "${flag[@]}" "$ROOT/example/count_parametric_adaptive.f90" ./*.o "${link[@]}" -o count_parametric_adaptive
./count_parametric_adaptive

# v0.50.0: synthetic-response likelihood-ratio confidence-set inversion.
gfortran "${flag[@]}" "$ROOT/example/count_parametric_lr_ci.f90" ./*.o "${link[@]}" -o count_parametric_lr_ci
./count_parametric_lr_ci

# v0.51.0: cached sequential simulations at uncertain parametric LR nulls.
gfortran "${flag[@]}" "$ROOT/example/count_parametric_adaptive_reps.f90" ./*.o "${link[@]}" -o count_parametric_adaptive_reps
./count_parametric_adaptive_reps

# v0.52.0: anytime-valid beta-binomial mixture confidence sequences.
gfortran "${flag[@]}" "$ROOT/example/count_parametric_confidence_sequences.f90" ./*.o "${link[@]}" -o count_parametric_confidence_sequences
./count_parametric_confidence_sequences
