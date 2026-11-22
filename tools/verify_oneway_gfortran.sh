#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean targeted Fortran 2008 build and Python-statsmodels reference regression.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-oneway-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/power.f90" -o statsmodels_power.o
gfortran "${flags[@]}" -c "$root/src/oneway.f90" -o statsmodels_oneway.o
gfortran "${flags[@]}" "$root/test/test_oneway.f90" statsmodels_oneway.o statsmodels_power.o -o test_oneway
(cd "$root" && "$work/test_oneway")
# Minimal umbrella for independent targeted compilation.  The source tree's
# full public umbrella also contains the same exports, checked separately.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_oneway, only : oneway_anova_results, oneway_equivalence_results, &
        anova_generic, anova_oneway, anova_oneway_matrix, effectsize_oneway, &
        equivalence_oneway, equivalence_oneway_generic, power_equivalence_oneway, &
        test_scale_oneway, equivalence_scale_oneway
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/oneway_example.f90" \
    statsmodels.o statsmodels_oneway.o statsmodels_power.o -o oneway_example
"$work/oneway_example"
printf 'ONEWAY verification PASSED (%s)\n' "$root"
