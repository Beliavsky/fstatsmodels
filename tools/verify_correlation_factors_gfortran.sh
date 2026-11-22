#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-factor-correlation-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/correlation_tools.f90" "$root/src/correlation_factors.f90"
gfortran "${flags[@]}" "$root/test/test_correlation_factors.f90" correlation_factors.o correlation_tools.o -o test_factor
(cd "$root" && "$work/test_factor")
cat >statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_correlation_factors, only : corr_nearest_factor, cov_nearest_factor_homog, &
        factored_psd_matrix, factor_fit_results
    implicit none
    public
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/correlation_factor_approximation.f90" \
    statsmodels.o correlation_factors.o correlation_tools.o -o example_factor
"$work/example_factor"
grep -q 'use statsmodels_correlation_factors, only' "$root/src/statsmodels.f90"
grep -q 'public :: corr_nearest_factor, cov_nearest_factor_homog' "$root/src/statsmodels.f90"
echo "Correlation-factor reference suite PASSED ($root)"
