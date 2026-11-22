#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone GNU Fortran 2008 verification for multivariate dynamic factors.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-dynamic-factor-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/dynamic_factor.f90" -o dynamic_factor.o
gfortran "${flags[@]}" "$root/test/test_dynamic_factor.f90" dynamic_factor.o -o test_dynamic_factor
(cd "$root" && "$work/test_dynamic_factor")
gfortran "${flags[@]}" "$root/test/test_dynamic_factor_ml.f90" dynamic_factor.o -o test_dynamic_factor_ml
(cd "$root" && "$work/test_dynamic_factor_ml")
# Verify public-API usage with the same exports as the full umbrella module;
# the pre-existing umbrella has many unrelated BLAS/NumPy dependencies.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_dynamic_factor, only : dynamic_factor_fit, &
        dynamic_factor_results, dynamic_factor_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/dynamic_factor_forecast.f90" \
    statsmodels.o dynamic_factor.o -o dynamic_factor_example
(cd "$root" && "$work/dynamic_factor_example")
printf 'Dynamic factor verification PASSED (%s)\n' "$root"
