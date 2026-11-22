#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-dimred-regularized-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/dimred_regularized.f90" -o dimred_regularized.o
gfortran "${flags[@]}" "$root/test/test_dimred_regularized.f90" dimred_regularized.o -o test_dimred_regularized
(cd "$root" && "$work/test_dimred_regularized")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_dimred_regularized, only : regularized_sir_model, &
        regularized_sir_results, regularized_sir_prepare, sir_fit_regularized, &
        sliced_inverse_regression_fit_regularized
    implicit none
    private
    public :: regularized_sir_model, regularized_sir_results
    public :: regularized_sir_prepare, sir_fit_regularized
    public :: sliced_inverse_regression_fit_regularized
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/dimred_regularized.f90" umbrella.o dimred_regularized.o -o example_dimred_regularized
"$work/example_dimred_regularized"
grep -q 'use statsmodels_dimred_regularized, only' "$root/src/statsmodels.f90"
grep -q 'public :: regularized_sir_prepare, sir_fit_regularized' "$root/src/statsmodels.f90"
echo "ALL regularized-SIR tests PASSED ($root)"
