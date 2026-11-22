#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean standalone GNU Fortran regression tests; no BLAS/LAPACK/SciFort needed.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-multitest-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/multitest.f90" -o statsmodels_multitest.o
gfortran "${flags[@]}" "$root/test/test_multitest.f90" statsmodels_multitest.o -o test_multitest
(cd "$root" && "$work/test_multitest")
# Standalone public-interface smoke test. Separate integration check compiles
# the actual full umbrella module against its other existing dependencies.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_multitest, only : multipletests, fdrcorrection, &
        fdrcorrection_twostage, multitest_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/multitest_example.f90" statsmodels.o statsmodels_multitest.o -o example_multitest
(cd "$root" && "$work/example_multitest")
printf 'MULTITEST verification PASSED (%s)\n' "$root"
