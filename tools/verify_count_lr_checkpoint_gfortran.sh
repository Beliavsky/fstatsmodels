#!/usr/bin/env bash
# GNU Fortran v0.56 checkpointed parametric-LR regression test, both FPM variants.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-checkpoint-XXXXXXXX")"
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
gfortran "${strict[@]}" "$root/test/test_count_lr_checkpoint.f90" ./*.o "${extra[@]}" -o test_count_lr_checkpoint
./test_count_lr_checkpoint initialize
./test_count_lr_checkpoint resume
./test_count_lr_checkpoint torn
./test_count_lr_checkpoint initialize_h
./test_count_lr_checkpoint resume_h
gfortran "${strict[@]}" "$root/example/count_lr_checkpoint.f90" ./*.o "${extra[@]}" -o count_lr_checkpoint
./count_lr_checkpoint init
./count_lr_checkpoint resume
printf 'v0.56 standalone checkpoint tests passed for %s\n' "$root"
