#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-mice-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/mice.f90" -o statsmodels_mice.o
gfortran "${flags[@]}" "$root/test/test_mice.f90" statsmodels_mice.o -o test_mice
(cd "$root" && "$work/test_mice")
# Verify that public symbols can be imported by an FPM-style umbrella module.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_mice, only : mice_data, mice_ols_results, mice_pooled_results, &
        mice_initialize, mice_ols, mice_pool, mice_fit
    implicit none
    private
    public :: mice_data, mice_ols_results, mice_pooled_results
    public :: mice_initialize, mice_ols, mice_pool, mice_fit
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/imputation_mice.f90" statsmodels.o statsmodels_mice.o -o example_mice
"$work/example_mice"
grep -q 'use statsmodels_mice, only' "$root/src/statsmodels.f90"
grep -q 'public :: mice_initialize' "$root/src/statsmodels.f90"
echo "MICE reference suite PASSED ($root)"
