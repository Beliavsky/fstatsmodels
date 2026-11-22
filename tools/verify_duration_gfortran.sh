#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Reproducible strict Fortran 2008 verification of duration algorithms.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-duration-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -J. -I.)
gfortran "${flags[@]}" -c "$root/src/duration.f90" -o statsmodels_duration.o
gfortran "${flags[@]}" "$root/test/test_duration.f90" statsmodels_duration.o -o test_duration
./test_duration
# Check the example through a lightweight export wrapper of the complete module,
# avoiding recompilation of the project's large unrelated model dependency tree.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_duration, only: survfunc_right, survfunc_results, survdiff, survdiff_results, &
        phreg_fit, phreg_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/survival_duration.f90" statsmodels_duration.o statsmodels.o -o survival_duration
./survival_duration
printf 'Duration regression/KM/log-rank verification PASSED (%s)\n' "$root"
