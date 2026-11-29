#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Strict standalone reference and compatibility tests, without unrelated VAR/VECM compilation.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-mnlogit-slopes-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -J. -I.)
gfortran "${flags[@]}" -c "$root/src/conditional_enet.f90" -o conditional_enet.o
gfortran "${flags[@]}" -c "$root/src/conditional.f90" -o conditional.o
gfortran "${flags[@]}" -c "$root/src/conditional_mnlogit.f90" -o mnlogit.o
gfortran "${flags[@]}" -c "$root/src/mixedlm.f90" -o mixedlm.o
for t in conditional conditional_mnlogit conditional_mnlogit_four mixedlm mixedlm_slopes; do
    gfortran "${flags[@]}" "$root/test/test_${t}.f90" conditional.o conditional_enet.o mnlogit.o mixedlm.o -o "test_${t}"
    (cd "$root" && "$build/test_${t}")
done
# Check the new examples and umbrella exports using lightweight re-export.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_conditional, only: conditional_logit_fit, conditional_poisson_fit, conditional_results
    use statsmodels_conditional_mnlogit, only: conditional_mnlogit_fit, conditional_mnlogit_results
    use statsmodels_mixedlm, only: mixedlm_fit, mixedlm_results, mixedlm_random_slope_fit
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
for example in conditional_grouped conditional_multinomial mixedlm_random_intercept mixedlm_random_slopes; do
    gfortran "${flags[@]}" "$root/example/${example}.f90" statsmodels.o conditional.o conditional_enet.o mnlogit.o mixedlm.o -o "$example"
    (cd "$root" && "$build/$example")
done
printf 'ConditionalLogit/Poisson/MNLogit and random-intercept/slope MixedLM tests PASSED (%s)\n' "$root"
