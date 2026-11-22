#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-gof-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/gof_tables.f90" -o tables.o
gfortran "${flags[@]}" -c "$root/src/gof.f90" -o gof.o
gfortran "${flags[@]}" "$root/test/test_gof.f90" gof.o tables.o -o test_gof
(cd "$root" && "$work/test_gof")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_gof, only : gof_test_results, lilliefors, kstest_fit, &
        kstest_normal, kstest_exponential, normal_ad, anderson_statistic_normal
    implicit none
    private
    public :: gof_test_results, lilliefors, kstest_fit
    public :: kstest_normal, kstest_exponential, normal_ad, anderson_statistic_normal
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/gof.f90" umbrella.o gof.o tables.o -o example_gof
"$work/example_gof"
grep -q 'use statsmodels_gof, only' "$root/src/statsmodels.f90"
grep -q 'public :: kstest_normal' "$root/src/statsmodels.f90"
echo "ALL goodness-of-fit reference, validation, and example tests PASSED ($root)"
