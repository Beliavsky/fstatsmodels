#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Focused new-algorithm suite; compiles without the project's older backends.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-duration-gee-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -J. -I.)
gamma_objs=()
for f in kinds constants math log_gamma normal incomplete_gamma; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$f.f90" -o "scifort_$f.o"
    gamma_objs+=("scifort_$f.o")
done
gfortran "${flags[@]}" -c "$root/src/duration.f90" -o statsmodels_duration.o
gfortran "${flags[@]}" -c "$root/src/gee.f90" -o statsmodels_gee.o
for t in duration cumincidence gee; do
    gfortran "${flags[@]}" "$root/test/test_${t}.f90" statsmodels_duration.o "${gamma_objs[@]}" statsmodels_gee.o -o "test_${t}"
    "./test_${t}"
done
# A light re-export wrapper validates examples without recompiling the
# large unrelated ARIMA/VECM dependency tree.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_duration, only : survfunc_right, survfunc_results, survdiff, survdiff_results, &
        phreg_fit, phreg_results, cumincidence_right, cumincidence_results
    use statsmodels_gee, only : gee_fit, gee_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
for example in survival_duration competing_risks gee_correlated; do
    gfortran "${flags[@]}" "$root/example/${example}.f90" statsmodels_duration.o "${gamma_objs[@]}" statsmodels_gee.o statsmodels.o -o "$example"
    "./$example"
done
printf 'Competing-risks/GEE/Cox/KM tests PASSED (%s)\n' "$root"
