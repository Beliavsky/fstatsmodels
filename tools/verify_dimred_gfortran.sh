#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-dimred-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/dimred.f90" -o dimred.o
gfortran "${flags[@]}" "$root/test/test_dimred.f90" dimred.o -o test_dimred
(cd "$root" && "$work/test_dimred")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_dimred, only : dimred_results, sir_fit, phd_fit, save_fit, &
        sliced_inverse_regression_fit, principal_hessian_directions_fit, &
        sliced_average_variance_fit
    implicit none
    private
    public :: dimred_results, sir_fit, phd_fit, save_fit
    public :: sliced_inverse_regression_fit, principal_hessian_directions_fit
    public :: sliced_average_variance_fit
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/dimred.f90" umbrella.o dimred.o -o example_dimred
"$work/example_dimred"
grep -q 'use statsmodels_dimred, only' "$root/src/statsmodels.f90"
grep -q 'public :: dimred_results, sir_fit, phd_fit, save_fit' "$root/src/statsmodels.f90"
echo "ALL dimension-reduction checks PASSED ($root)"
