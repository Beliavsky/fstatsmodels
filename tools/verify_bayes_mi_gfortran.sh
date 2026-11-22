#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-bayes-mi-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/mice.f90" -o statsmodels_mice.o
gfortran "${flags[@]}" -c "$root/src/bayes_mi.f90" -o statsmodels_bayes_mi.o
gfortran "${flags[@]}" "$root/test/test_bayes_mi.f90" statsmodels_bayes_mi.o statsmodels_mice.o -o test_bayes_mi
(cd "$root" && "$work/test_bayes_mi")
# A minimal FPM-style umbrella verifies the example's public import syntax.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_mice, only : mice_pooled_results
    use statsmodels_bayes_mi, only : bayes_gauss_mi, bayes_gauss_initialize, bayes_gauss_fit, &
        bayes_gauss_conditional_results
    implicit none
    private
    public :: mice_pooled_results
    public :: bayes_gauss_mi, bayes_gauss_initialize, bayes_gauss_fit, bayes_gauss_conditional_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/imputation_bayes_gauss.f90" statsmodels.o statsmodels_bayes_mi.o statsmodels_mice.o -o example_bayes
"$work/example_bayes"
# Confirm exports in the *real* public umbrella (full-library build separate).
grep -q 'use statsmodels_bayes_mi, only' "$root/src/statsmodels.f90"
grep -q 'public :: bayes_gauss_mi' "$root/src/statsmodels.f90"
echo "BayesGaussMI reference suite PASSED ($root)"
