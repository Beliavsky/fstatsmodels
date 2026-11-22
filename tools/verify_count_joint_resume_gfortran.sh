#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-joint-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
base=(-std=f2008 -O1 -fcheck=all -ffree-line-length-none -J. -I.)
strict=(-std=f2008 -O3 -fcheck=all -ffree-line-length-none -J. -I.)
vendors=(kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t)
extra=()
if [[ "$root" == *portable ]]; then
    vendors+=(linalg_svd)
else
    extra=(-llapack -lblas)
fi
for mod in "${vendors[@]}"; do
    gfortran "${base[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
if [[ "$root" != *portable ]]; then
    gfortran -O0 -w -ffree-line-length-none -J. -I. -c \
        "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
fi
for mod in statsmodels_regression statsmodels_glm statsmodels_discrete statsmodels_count_margins; do
    gfortran "${base[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for mod in statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle; do
    gfortran "${strict[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
gfortran "${strict[@]}" "$root/test/test_count_joint_resume.f90" ./*.o "${extra[@]}" \
    -o test_count_joint_resume
./test_count_joint_resume single
./test_count_joint_resume init
./test_count_joint_resume resume
# The latest checkpoint generation is .1 after 39 draws; recover prior 30-draw slot .0.
printf 'corrupted checkpoint' > joint_test.1
./test_count_joint_resume recover
./test_count_joint_resume region-init
./test_count_joint_resume region-resume
gfortran "${strict[@]}" "$root/example/count_joint_studentized_checkpoint.f90" ./*.o "${extra[@]}" \
    -o count_joint_studentized_checkpoint
./count_joint_studentized_checkpoint init
./count_joint_studentized_checkpoint resume
if [[ "${RUN_OLD_RESTRICTED:-0}" == "1" ]]; then
    gfortran "${strict[@]}" "$root/test/test_count_restricted.f90" ./*.o "${extra[@]}" \
        -o test_count_restricted
    ./test_count_restricted
fi
printf 'Joint studentized/checkpoint verification PASS (%s)\n' "$root"
