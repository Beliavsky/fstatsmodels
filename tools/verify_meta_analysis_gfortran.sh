#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean standalone compile/tests of meta-analysis, independent of FPM and BLAS.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-meta-analysis-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/meta_analysis.f90" -o meta_analysis.o
gfortran "${flags[@]}" "$root/test/test_meta_analysis.f90" meta_analysis.o -o test_meta_analysis
(cd "$root" && "$work/test_meta_analysis")
# Narrow public facade ensures the same example works via exported API.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_meta_analysis, only : combine_effects, effectsize_smd, &
        effectsize_2proportions, meta_effects, meta_analysis_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/meta_analysis_example.f90" statsmodels.o meta_analysis.o -o meta_analysis_example
(cd "$root" && "$work/meta_analysis_example")
printf 'META_ANALYSIS verification PASSED (%s)\n' "$root"
