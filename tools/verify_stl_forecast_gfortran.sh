#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-stlf-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/seasonal.f90" -o statsmodels_seasonal.o
gfortran "${flags[@]}" -c "$root/src/exponential_smoothing.f90" -o statsmodels_exponential_smoothing.o
gfortran "${flags[@]}" -c "$root/src/stl_forecast.f90" -o statsmodels_stl_forecast.o
gfortran "${flags[@]}" "$root/test/test_stl_forecast.f90" \
  statsmodels_stl_forecast.o statsmodels_exponential_smoothing.o statsmodels_seasonal.o -o test_stl_forecast
(cd "$root" && "$work/test_stl_forecast")
# Validate the public names and a runnable example in isolation.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_stl_forecast, only : stl_forecast_fit, stl_forecast_results, stl_forecast_components
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/tsa_stl_forecast.f90" statsmodels.o \
  statsmodels_stl_forecast.o statsmodels_exponential_smoothing.o statsmodels_seasonal.o -o stlf_example
"$work/stlf_example"
grep -q 'use statsmodels_stl_forecast, only' "$root/src/statsmodels.f90"
grep -q 'public :: stl_forecast_fit' "$root/src/statsmodels.f90"
echo "STLForecast reference suite PASSED ($root)"
