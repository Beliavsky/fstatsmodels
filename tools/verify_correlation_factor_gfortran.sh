#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Strict standalone module tests and public umbrella API smoke test.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-corr-factor-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/correlation_tools.f90" -o statsmodels_correlation_tools.o
gfortran "${flags[@]}" "$root/test/test_correlation_factor.f90" statsmodels_correlation_tools.o -o test_correlation_factor
(cd "$root" && "$work/test_correlation_factor")
# Run the older correlation-repair tests as a regression check.
gfortran "${flags[@]}" "$root/test/test_correlation_tools.f90" statsmodels_correlation_tools.o -o test_correlation_tools
(cd "$root" && "$work/test_correlation_tools")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_correlation_tools, only : corr_nearest_factor, cov_nearest_factor_homog, &
        factored_psd_matrix, factor_correlation_results
    implicit none
    private
    public :: corr_nearest_factor, cov_nearest_factor_homog
    public :: factored_psd_matrix, factor_correlation_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/correlation_factor.f90" \
    statsmodels.o statsmodels_correlation_tools.o -o example_correlation_factor
"$work/example_correlation_factor"
grep -q 'use statsmodels_correlation_tools, only' "$root/src/statsmodels.f90"
grep -q 'public :: corr_nearest_factor, cov_nearest_factor_homog' "$root/src/statsmodels.f90"
grep -q 'public :: factored_psd_matrix, factor_correlation_results' "$root/src/statsmodels.f90"
printf 'All factor-covariance tests PASSED (%s)\n' "$root"
