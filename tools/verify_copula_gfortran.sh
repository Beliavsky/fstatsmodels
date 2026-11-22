#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone Fortran-2008 build and numerical reference tests (no FPM required).
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-copula-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/copula.f90" -o copula.o
gfortran "${flags[@]}" "$root/test/test_copula.f90" copula.o -o test_copula
(cd "$root" && "$work/test_copula")
# A public-module stub checks the example interface without requiring a full
# recompile of the pre-existing large library. Real umbrella integration is
# checked separately where the older library .mod/.o files are available.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_copula, only : copula_model, copula_fit_results, gaussian_copula, &
        student_t_copula, clayton_copula, frank_copula, gumbel_copula, &
        copula_fit_tau, copula_fit_mle
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/copula_dependence.f90" statsmodels.o copula.o -o copula_example
(cd "$root" && "$work/copula_example")
printf 'Copula verification PASSED: %s\n' "$root"
