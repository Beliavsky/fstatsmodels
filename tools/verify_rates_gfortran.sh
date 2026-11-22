#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Numerically validate the independent statsmodels.stats.rates Fortran module.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-rates-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/rates.f90" -o statsmodels_rates.o
gfortran "${flags[@]}" "$root/test/test_rates.f90" statsmodels_rates.o -o test_rates
(cd "$root" && "$work/test_rates")
# Public-interface smoke test, without requiring the older large library.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_rates, only : poisson_rate_test_result, poisson_rate_interval_result, &
        test_poisson, confint_poisson, test_poisson_2indep, &
        confint_poisson_2indep, tost_poisson_2indep
    implicit none
end module
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/rates_example.f90" statsmodels.o statsmodels_rates.o -o example_rates
(cd "$root" && "$work/example_rates")
printf 'RATES verification PASSED (%s)\n' "$root"
