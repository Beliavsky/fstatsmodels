#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-categorical-gee-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O0 -fcheck=all -fbacktrace -ffree-line-length-none -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/categorical_gee.f90" -o statsmodels_categorical_gee.o
gfortran "${flags[@]}" "$root/test/test_categorical_gee.f90" statsmodels_categorical_gee.o -o test_categorical_gee
./test_categorical_gee "$root/test/fixtures/categorical_gee_statsmodels_reference.dat"
grep -q 'use statsmodels_categorical_gee, only' "$root/src/statsmodels.f90"
echo "Categorical GEE numerical reference and umbrella exports passed ($root)"
