#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone strict Fortran 2008 tests for conditional models and MixedLM.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-conditional-mixedlm-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -J. -I.)
gfortran "${flags[@]}" -c "$root/src/conditional_enet.f90" -o conditional_enet.o
gfortran "${flags[@]}" -c "$root/src/conditional.f90" -o statsmodels_conditional.o
gfortran "${flags[@]}" -c "$root/src/mixedlm.f90" -o statsmodels_mixedlm.o
for t in conditional mixedlm; do
    gfortran "${flags[@]}" "$root/test/test_${t}.f90" statsmodels_conditional.o conditional_enet.o statsmodels_mixedlm.o -o "test_${t}"
    (cd "$root" && "$build/test_${t}")
done
# Verify the public examples compile against re-exports without rebuilding
# large, unrelated ARIMA/VECM dependency modules.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_conditional, only : conditional_logit_fit, conditional_poisson_fit, conditional_results
    use statsmodels_mixedlm, only : mixedlm_fit, mixedlm_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
for example in conditional_grouped mixedlm_random_intercept; do
    gfortran "${flags[@]}" "$root/example/${example}.f90" statsmodels.o \
        statsmodels_conditional.o conditional_enet.o statsmodels_mixedlm.o -o "$example"
    (cd "$root" && "$build/$example")
done
printf 'ConditionalLogit, ConditionalPoisson, random-intercept MixedLM tests PASSED (%s)\n' "$root"
