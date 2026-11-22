#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Verify the independent statsmodels 0.14.6 fixtures without Python or FPM.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-smoothing-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/exponential_smoothing.f90" -o smoothing.o
gfortran "${flags[@]}" "$root/test/test_exponential_smoothing.f90" smoothing.o -o test_smoothing
(cd "$root" && "$work/test_smoothing")
# Compile the documented umbrella API in isolation, independent of the
# unrelated old modules, and run the example with the public interface.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_exponential_smoothing, only: holt_winters_fit, holt_winters_results, &
        ets_fit, ets_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/exponential_smoothing_forecast.f90" \
    statsmodels.o smoothing.o -o smoothing_example
(cd "$root" && "$work/smoothing_example")
printf 'Holt-Winters / ETS numerical reference verification PASSED (%s)\n' "$root"
