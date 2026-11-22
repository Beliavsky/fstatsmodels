#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone Markov regression / autoregression reference comparisons.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-markov-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/markov_switching.f90" -o markov.o
gfortran "${flags[@]}" "$root/test/test_markov_switching.f90" markov.o -o test_markov
(cd "$root" && "$work/test_markov")
gfortran "${flags[@]}" "$root/test/test_markov_ml.f90" markov.o -o test_markov_ml
(cd "$root" && "$work/test_markov_ml")
# A minimal umbrella-module stub checks the intended public API and example.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_markov_switching, only: markov_regression_fit, &
        markov_autoregression_fit, markov_switching_results, markov_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/markov_switching_forecast.f90" \
    umbrella.o markov.o -o markov_switching_forecast
(cd "$root" && "$work/markov_switching_forecast")
printf 'Markov switching numerical references PASSED (%s)\n' "$root"
