#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-gam-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/gam.f90" -o gam.o
gfortran "${flags[@]}" "$root/test/test_gam.f90" gam.o -o test_gam
(cd "$root" && "$work/test_gam")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_gam, only : bsplines, glm_gam_fit, gam_bspline_smoother, gam_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/gam_example.f90" statsmodels.o gam.o -o gam_example
(cd "$root" && "$work/gam_example")
printf 'GAM verification PASSED (%s)\n' "$root"
