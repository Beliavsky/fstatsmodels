#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-wildcheck-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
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
    gfortran -O1 -w -ffree-line-length-none -J. -I. -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
fi
for mod in statsmodels_regression statsmodels_glm statsmodels_discrete statsmodels_count_margins; do
    gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for mod in statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle; do
    gfortran "${strict[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
gfortran "${strict[@]}" "$root/test/test_count_wild_checkpoint.f90" ./*.o "${extra[@]}" -o test_count_wild_checkpoint
for mode in score_init score_resume torn failures_init failures_resume student_init student_resume zinb_init zinb_resume ci_init ci_resume hurdle_init hurdle_resume; do
    ./test_count_wild_checkpoint "$mode"
done
gfortran "${strict[@]}" "$root/test/test_count_bootstrap_ci.f90" ./*.o "${extra[@]}" -o test_count_bootstrap_ci
./test_count_bootstrap_ci
gfortran "${strict[@]}" "$root/example/count_wild_checkpoint.f90" ./*.o "${extra[@]}" -o count_wild_checkpoint
./count_wild_checkpoint init
./count_wild_checkpoint resume
if [[ "${RUN_SIX_MODELS:-0}" == "1" ]]; then
    gfortran "${strict[@]}" "$root/test/test_count_restricted.f90" ./*.o "${extra[@]}" -o test_count_restricted
    ./test_count_restricted
fi
printf 'Wild-restricted checkpoint verification PASS (%s)\n' "$root"
