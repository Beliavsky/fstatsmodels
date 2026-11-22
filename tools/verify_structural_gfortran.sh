#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone GNU Fortran structural-model checks; no FPM/BLAS required.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-structural-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/structural.f90" -o structural.o
gfortran "${flags[@]}" "$root/test/test_structural.f90" structural.o -o test_structural
(cd "$root" && "$work/test_structural")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_structural, only : unobserved_components_fit, &
        unobserved_components_results, uc_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/structural_forecast.f90" \
    statsmodels.o structural.o -o structural_example
(cd "$root" && "$work/structural_example")
printf 'Structural UCM numerical reference verification PASSED (%s)\n' "$root"
