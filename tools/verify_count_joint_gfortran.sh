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
gfortran "${strict[@]}" "$root/test/test_count_joint.f90" ./*.o "${extra[@]}" -o test_count_joint
./test_count_joint
gfortran "${strict[@]}" "$root/example/count_joint_restrictions.f90" ./*.o "${extra[@]}" \
    -o count_joint_restrictions
./count_joint_restrictions
if [[ "${RUN_OLD_RESTRICTED:-0}" == "1" ]]; then
    gfortran "${strict[@]}" "$root/test/test_count_restricted.f90" ./*.o "${extra[@]}" \
        -o test_count_restricted
    ./test_count_restricted
fi
printf 'Joint count-regression verification PASS (%s)\n' "$root"
