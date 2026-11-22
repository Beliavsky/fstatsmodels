#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Independent, clean GNU Fortran build and numerical reference validation.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-power-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/power.f90" -o statsmodels_power.o
gfortran "${flags[@]}" "$root/test/test_power.f90" statsmodels_power.o -o test_power
(cd "$root" && "$work/test_power")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_power, only : power_result, ttest_power, ttest_ind_power, &
        normal_power, normal_ind_power, ftest_power, ftest_anova_power, &
        gof_chisquare_power, tt_solve_power, tt_ind_solve_power, &
        zt_ind_solve_power, ftest_anova_solve_power, ftest_solve_df2, gof_chisquare_solve_power
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/power_example.f90" statsmodels.o statsmodels_power.o -o example_power
"$work/example_power"
printf 'POWER verification PASSED (%s)\n' "$root"
