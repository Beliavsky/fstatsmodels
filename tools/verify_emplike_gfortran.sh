#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean standalone GNU Fortran reference tests; no LAPACK/BLAS/SciFort needed.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-emplike-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/emplike.f90" -o statsmodels_emplike.o
gfortran "${flags[@]}" "$root/test/test_emplike.f90" statsmodels_emplike.o -o test_emplike
(cd "$root" && "$work/test_emplike")
# The example is linked through a minimal public exports module.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_emplike, only : empirical_likelihood_result, el_moment_test, &
        el_mean_test, el_variance_test, el_correlation_test, el_regression_test
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/emplike_example.f90" statsmodels.o statsmodels_emplike.o -o example_emplike
(cd "$root" && "$work/example_emplike")
printf 'EMPLIKE verification PASSED (%s)\n' "$root"
