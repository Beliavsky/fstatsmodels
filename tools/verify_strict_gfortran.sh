#!/usr/bin/env bash
# Strict Fortran 2008 build with optimization; tests and examples run with checks.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/.build_check"
mkdir -p "$OUT"
cd "$OUT"
flags=(-O3 -std=f2008 -pedantic -fcheck=all -ffree-line-length-none -J. -I.)
for mod in kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t linalg_svd; do
    gfortran "${flags[@]}" -c "$ROOT/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
for mod in statsmodels_regression statsmodels_tsa statsmodels_arima statsmodels_arima_mle statsmodels_sarimax statsmodels_diagnostic statsmodels_glm statsmodels_discrete statsmodels_count_margins statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle statsmodels_count_compare statsmodels_ordered statsmodels_robust statsmodels_quantile statsmodels_nonparametric statsmodels_kernel statsmodels_conditional_kde statsmodels_sarimax_state statsmodels_var statsmodels_vecm statsmodels; do
    gfortran "${flags[@]}" -c "$ROOT/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for source in "$ROOT"/test/*.f90 "$ROOT"/example/*.f90; do
    name="$(basename "${source%.f90}")"
    gfortran "${flags[@]}" "$source" ./*.o -o "$name"
    "./$name"
done
