#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Fresh standalone numerical checks without BLAS, LAPACK or FPM (uses bundled SciFort).
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-proportion-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
vendor=()
for name in kinds constants math log_gamma normal incomplete_gamma incomplete_beta; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$name.f90" -o "$name.o"
    vendor+=("$name.o")
done
gfortran "${flags[@]}" -c "$root/src/multitest.f90" -o statsmodels_multitest.o
vendor+=(statsmodels_multitest.o)
gfortran "${flags[@]}" -c "$root/src/proportion.f90" -o statsmodels_proportion.o
gfortran "${flags[@]}" "$root/test/test_proportion.f90" statsmodels_proportion.o "${vendor[@]}" -o test_proportion
(cd "$root" && "$work/test_proportion")
# Standalone export smoke test. The full umbrella module uses older dependencies.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_proportion, only : proportion_interval_result, proportion_test_result, &
        proportion_confint, proportion_ztest, proportions_ztest, &
        proportions_ztost, proportion_ztost, binom_test, binom_tost, &
        proportion_effectsize, test_proportions_2indep, &
        confint_proportions_2indep, tost_proportions_2indep
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/proportion_example.f90" statsmodels.o statsmodels_proportion.o "${vendor[@]}" -o example_proportion
(cd "$root" && "$work/example_proportion")
printf 'PROPORTION verification PASSED (%s)\n' "$root"
