#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-denton-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/denton.f90" -o statsmodels_denton.o
gfortran "${flags[@]}" "$root/test/test_denton.f90" statsmodels_denton.o -o test_denton
(cd "$root" && "$work/test_denton")
# Verify the new public-use syntax independently from the much larger library.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_denton, only : dentonm, denton_results, denton_results_matrix
    implicit none
    private
    public :: dentonm, denton_results, denton_results_matrix
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/denton_temporal_disaggregation.f90" \
    statsmodels.o statsmodels_denton.o -o example_denton
"$work/example_denton"
# Check that the *actual* umbrella exports the API; the full package build is separate.
grep -q 'use statsmodels_denton, only' "$root/src/statsmodels.f90"
grep -q 'public :: dentonm, denton_results' "$root/src/statsmodels.f90"
echo "Denton reference suite PASSED ($root)"
