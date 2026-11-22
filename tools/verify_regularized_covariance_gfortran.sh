#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-reg-cov-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/regularized_covariance.f90" -o reg.o
gfortran "${flags[@]}" "$root/test/test_regularized_covariance.f90" reg.o -o test_reg
(cd "$root" && "$work/test_reg")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_regularized_covariance, only : regularized_inv_covariance_fit, &
        regularized_inv_covariance, regularized_inverse_covariance_results
    implicit none
    private
    public :: regularized_inv_covariance_fit, regularized_inv_covariance
    public :: regularized_inverse_covariance_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/regularized_covariance.f90" \
    umbrella.o reg.o -o example_reg
"$work/example_reg"
grep -q 'use statsmodels_regularized_covariance, only' "$root/src/statsmodels.f90"
grep -q 'public :: regularized_inv_covariance_fit' "$root/src/statsmodels.f90"
printf 'All regularized covariance checks PASSED (%s)\n' "$root"
