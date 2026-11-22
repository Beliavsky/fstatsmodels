#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Strict standalone reference tests; no system BLAS or FPM required.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-manova-glmm-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/manova.f90" -o manova.o
gfortran "${flags[@]}" -c "$root/src/bayes_mixed_glm.f90" -o bayes.o
for t in manova bayes_mixed_glm; do
    gfortran "${flags[@]}" "$root/test/test_${t}.f90" manova.o bayes.o -o "test_${t}"
    (cd "$root" && "$build/test_${t}")
done
# Test that both algorithms are accessible through the public umbrella namespace.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_manova, only: manova_fit, manova_mv_test, manova_results
    use statsmodels_bayes_mixed_glm, only: bayes_mixed_glm_map, &
        binomial_bayes_mixed_glm_fit, poisson_bayes_mixed_glm_fit, bayes_mixed_glm_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
for example in manova_multivariate bayesian_mixed_glm; do
    gfortran "${flags[@]}" "$root/example/${example}.f90" statsmodels.o manova.o bayes.o -o "$example"
    (cd "$root" && "$build/$example")
done
printf 'MANOVA + binomial/Poisson Bayesian mixed GLMs PASSED (%s)\n' "$root"
