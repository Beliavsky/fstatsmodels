#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-correlation-tools-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/correlation_tools.f90" -o statsmodels_correlation_tools.o
gfortran "${flags[@]}" "$root/test/test_correlation_tools.f90" statsmodels_correlation_tools.o -o test_correlation_tools
(cd "$root" && "$work/test_correlation_tools")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_correlation_tools, only : corr_clipped, corr_nearest, &
        cov_nearest, corr_thresholded, cov_ridge_regularize, correlation_dense, &
        correlation_repair_results, thresholded_correlation_results
    implicit none
    private
    public :: corr_clipped, corr_nearest, cov_nearest, corr_thresholded, &
        cov_ridge_regularize, correlation_dense, correlation_repair_results, &
        thresholded_correlation_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/correlation_psd_repair.f90" \
    statsmodels.o statsmodels_correlation_tools.o -o example_correlation
"$work/example_correlation"
grep -q 'use statsmodels_correlation_tools, only' "$root/src/statsmodels.f90"
grep -q 'public :: corr_clipped, corr_nearest' "$root/src/statsmodels.f90"
echo "Correlation-tools reference suite PASSED ($root)"
