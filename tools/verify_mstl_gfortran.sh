#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-mstl-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/seasonal.f90" -o statsmodels_seasonal.o
gfortran "${flags[@]}" -c "$root/src/mstl.f90" -o statsmodels_mstl.o
gfortran "${flags[@]}" "$root/test/test_mstl.f90" statsmodels_mstl.o statsmodels_seasonal.o -o test_mstl
(cd "$root" && "$work/test_mstl")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_seasonal, only : stl_fit, stl_decompose, seasonal_decomposition_results
    use statsmodels_mstl, only : mstl_fit, mstl_decompose, mstl_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/tsa_mstl.f90" statsmodels.o statsmodels_mstl.o statsmodels_seasonal.o -o tsa_mstl_example
"$work/tsa_mstl_example"
# Confirm that the actual full public module, not just the minimal smoke stub,
# exports the symbols; this is not a whole-library linkage test.
grep -q '^    use statsmodels_mstl, only' "$root/src/statsmodels.f90"
grep -q '^    public :: mstl_fit' "$root/src/statsmodels.f90"
echo "MSTL reference tests and example PASSED: $root"
