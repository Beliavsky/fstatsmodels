#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Independent Python statsmodels 0.14.6 statespace reference checks (no Python/FPM needed).
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-ss-es-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/ss_exponential_smoothing.f90" -o ss_es.o
gfortran "${flags[@]}" "$root/test/test_ss_exponential_smoothing.f90" ss_es.o -o test_ss_es
(cd "$root" && "$work/test_ss_es")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_ss_exponential_smoothing, only : ss_exponential_smoothing_fit, &
        ss_exponential_smoothing_results, ss_es_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/ss_exponential_smoothing_forecast.f90" \
    statsmodels.o ss_es.o -o ss_es_example
(cd "$root" && "$work/ss_es_example")
printf 'State-space exponential smoothing numerical reference verification PASSED (%s)\n' "$root"
