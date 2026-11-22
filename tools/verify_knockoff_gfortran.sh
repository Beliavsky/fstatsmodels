#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-knockoff-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/knockoff.f90" -o knockoff.o
gfortran "${flags[@]}" "$root/test/test_knockoff.f90" knockoff.o -o test_knockoff
(cd "$root" && "$work/test_knockoff")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_knockoff, only : regression_fdr_fit, regression_fdr_results
    implicit none
    private
    public :: regression_fdr_fit, regression_fdr_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/knockoff.f90" umbrella.o knockoff.o -o example_knockoff
"$work/example_knockoff"
grep -q 'use statsmodels_knockoff, only' "$root/src/statsmodels.f90"
echo "ALL knockoff statistical references, Gram invariants, and example checks PASSED ($root)"
