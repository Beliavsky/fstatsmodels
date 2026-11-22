#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone statsmodels.factor reference test (no BLAS, Python, or FPM required).
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-factor-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/factor.f90" -o factor.o
gfortran "${flags[@]}" "$root/test/test_factor.f90" factor.o -o test_factor
(cd "$root" && "$work/test_factor")
# Compile a small umbrella module to confirm the new public API names.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_factor, only: factor_fit, factor_fit_corr, factor_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/factor_analysis.f90" statsmodels.o factor.o -o factor_analysis
(cd "$root" && "$work/factor_analysis")
printf 'Factor PA/ML/rotation/scoring verification PASSED (%s)\n' "$root"
