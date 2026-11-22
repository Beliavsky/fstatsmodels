#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Direct statsmodels 0.14.6 numerical fixtures + existing GEE regression tests.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-gee-scad-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O0 -g -fcheck=all -fbacktrace -ffree-line-length-none -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/gee.f90" -o statsmodels_gee.o
gfortran "${flags[@]}" "$root/test/test_gee_regularized.f90" statsmodels_gee.o -o test_gee_regularized
./test_gee_regularized "$root/test/fixtures/gee_scad_statsmodels_reference.dat"
gfortran "${flags[@]}" "$root/test/test_gee.f90" statsmodels_gee.o -o test_gee
./test_gee
grep -q 'gee_fit_regularized' "$root/src/statsmodels.f90"
grep -q 'gee_regularized_results' "$root/src/statsmodels.f90"
echo "SCAD-penalized GEE + unregularized GEE regression tests passed ($root)"
