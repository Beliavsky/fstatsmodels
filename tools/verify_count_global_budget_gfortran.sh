#!/usr/bin/env bash
# Focused source-build test of v0.55 count-model bootstrap additions.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-global-budget-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
export GFORTRAN_ERROR_BACKTRACE=1
flags=(-std=f2008 -O1 -fcheck=all -ffree-line-length-none -J. -I.)
strict=(-std=f2008 -O3 -fcheck=all -ffree-line-length-none -J. -I.)
vendors=(kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t)
extra=()
if [[ "$root" == *portable ]]; then
    vendors+=(linalg_svd)
else
    extra=(-llapack -lblas)
fi
for mod in "${vendors[@]}"; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
if [[ "$root" != *portable ]]; then
    gfortran -O1 -ffree-line-length-none -w -J. -I. -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
fi
for mod in statsmodels_regression statsmodels_glm statsmodels_discrete \
           statsmodels_count_margins; do
    gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for mod in statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle; do
    gfortran "${strict[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
tests=(test_count_global_budget test_count_confidence_sequences test_count_adaptive_reps 
       test_count_simultaneous_mc test_count_certified_refinement test_count_parametric_ci)
# The larger ZINB/NB2 hurdle grids involve many costly nonlinear refits.
# Use EXTENDED_COUNT_TESTS=1 to run them here as well; they also run under fpm test.
if [[ "${EXTENDED_COUNT_TESTS:-0}" == 1 ]]; then
    tests+=(test_count_simultaneous_models test_count_certified_models)
fi
for name in "${tests[@]}"; do
    gfortran "${strict[@]}" "$root/test/$name.f90" ./*.o "${extra[@]}" -o "$name"
    ./"$name"
    printf 'PASS %s\n' "$name"
done
gfortran "${strict[@]}" "$root/example/count_parametric_global_budget.f90" ./*.o "${extra[@]}" -o count_parametric_global_budget
./count_parametric_global_budget
printf 'All focused v0.55 GNU Fortran checks passed for %s\n' "$root"
