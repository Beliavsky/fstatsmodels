#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Tukey HSD direct statsmodels and Games-Howell independent SciPy references.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-multicomp-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O2 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/multicomp.f90" -o statsmodels_multicomp.o
for name in tukey_hsd games_howell; do
    gfortran "${flags[@]}" "$root/test/test_${name}.f90" statsmodels_multicomp.o -o "test_${name}"
    (cd "$root" && "$work/test_${name}")
done
grep -q 'use statsmodels_multicomp, only' "$root/src/statsmodels.f90"
grep -q 'public :: tukey_hsd_results' "$root/src/statsmodels.f90"
echo "Tukey HSD and Games-Howell numeric and umbrella checks passed: $root"
