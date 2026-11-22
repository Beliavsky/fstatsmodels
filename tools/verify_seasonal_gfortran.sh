#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-seasonal-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/seasonal.f90" -o statsmodels_seasonal.o
gfortran "${flags[@]}" "$root/test/test_seasonal.f90" statsmodels_seasonal.o -o test_seasonal
(cd "$root" && "$work/test_seasonal")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_seasonal, only : seasonal_decompose, stl_fit, stl_decompose, &
        seasonal_decomposition_results, seasonal_decomposition_results_2d
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/tsa_seasonal.f90" statsmodels.o statsmodels_seasonal.o -o tsa_seasonal_example
"$work/tsa_seasonal_example"
echo "Seasonal decomposition and STL PASSED: $root"
