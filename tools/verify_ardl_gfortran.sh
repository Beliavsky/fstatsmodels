#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# ARDL/UECM regression, forecasting, order selection and PSS references.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-ardl-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O0 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
for mod in kinds constants math linalg linalg_svd log_gamma normal incomplete_gamma incomplete_beta student_t; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
numpy_objects=()
if [[ -f "$root/src/vendor/numpy_fortran.f90" ]]; then
    gfortran -std=f2018 -O0 -w -ffree-line-length-none -J. -I. \
        -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
    numpy_objects+=(numpy_fortran.o)
fi
for mod in statsmodels_regression statsmodels_pss_tables statsmodels_ardl; do
    gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
objects=(statsmodels_ardl.o statsmodels_pss_tables.o statsmodels_regression.o \
    "${numpy_objects[@]}" student_t.o incomplete_beta.o incomplete_gamma.o \
    normal.o log_gamma.o linalg_svd.o linalg.o math.o constants.o kinds.o)
link_libs=()
if [[ "${#numpy_objects[@]}" -gt 0 ]]; then
    link_libs=(-llapack -lblas)
fi
for test in test_ardl test_ardl_selection; do
    gfortran "${flags[@]}" "$root/test/$test.f90" "${objects[@]}" \
        "${link_libs[@]}" -o "$test"
    (cd "$root" && "$work/$test")
done
grep -q 'use statsmodels_ardl, only' "$root/src/statsmodels.f90"
grep -q 'public :: ardl_fit, uecm_fit, ardl_select_order' "$root/src/statsmodels.f90"
echo "ARDL / UECM / PSS regression and public exports PASSED ($root)"
