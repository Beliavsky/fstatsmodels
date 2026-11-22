#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-mediation-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/mediation.f90" -o mediation.o
gfortran "${flags[@]}" "$root/test/test_mediation.f90" mediation.o -o test_mediation
(cd "$root" && "$work/test_mediation")
# A narrowly scoped umbrella proves the public API syntax independently.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_mediation, only : mediation_fit, mediation_results, mediation_effect_names
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/mediation_example.f90" statsmodels.o mediation.o -o mediation_example
(cd "$root" && "$work/mediation_example")
printf 'MEDIATION verification PASSED (%s)\n' "$root"
