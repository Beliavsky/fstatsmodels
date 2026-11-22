#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-core-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/core.f90" -o core.o
gfortran "${flags[@]}" "$root/test/test_core.f90" core.o -o test_core
(cd "$root" && "$work/test_core")
# Compile a deliberately minimal umbrella with the same public API.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_core, only : covariance_reduction_model, covariance_reduction_results, &
        covariance_reduction_prepare, covariance_reduction_fit, core_fit
    implicit none
    private
    public :: covariance_reduction_model, covariance_reduction_results
    public :: covariance_reduction_prepare, covariance_reduction_fit, core_fit
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/core.f90" umbrella.o core.o -o example_core
"$work/example_core"
grep -q 'use statsmodels_core, only' "$root/src/statsmodels.f90"
grep -q 'public :: covariance_reduction_model, covariance_reduction_results' "$root/src/statsmodels.f90"
echo "ALL CORE checks PASSED ($root)"
