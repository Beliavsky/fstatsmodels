#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone GNU Fortran 2008 verification of VARMAX reference and MLE suites.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-varmax-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/varmax.f90" -o varmax.o
gfortran "${flags[@]}" "$root/test/test_varmax.f90" varmax.o -o test_varmax
(cd "$root" && "$work/test_varmax")
gfortran "${flags[@]}" "$root/test/test_varmax_ml.f90" varmax.o -o test_varmax_ml
(cd "$root" && "$work/test_varmax_ml")
# Minimal umbrella validates the new public exports without the old BLAS code.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_varmax, only : varmax_fit, varmax_results, varmax_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/varmax_forecast.f90" statsmodels.o varmax.o -o example
(cd "$root" && "$work/example")
printf 'VARMAX verification PASSED (%s)\n' "$root"
