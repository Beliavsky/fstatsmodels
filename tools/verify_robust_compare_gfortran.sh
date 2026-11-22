#!/usr/bin/env bash
# Strict standalone test with reference fixtures from statsmodels and SciPy.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-robust-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/power.f90" -o statsmodels_power.o
gfortran "${flags[@]}" -c "$root/src/robust_compare.f90" -o statsmodels_robust_compare.o
gfortran "${flags[@]}" "$root/test/test_robust_compare.f90" \
    statsmodels_robust_compare.o statsmodels_power.o -o test_robust_compare
(cd "$root" && "$work/test_robust_compare")
# Isolated public API for standalone builds: the actual umbrella API is updated in the package.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_robust_compare, only : trimmed_mean_results, trimmed_matrix_results, &
        robust_test_results, robust_interval_results, robust_transform_results, &
        trimboth, trim_mean, trimmed_mean_stats, trimmed_mean_matrix, &
        trimmed_mean_test, trimmed_mean_interval, yuen_welch_test, &
        yuen_welch_interval, trimmed_paired_test, scale_transform
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/robust_compare_example.f90" statsmodels.o \
    statsmodels_robust_compare.o statsmodels_power.o -o robust_compare_example
"$work/robust_compare_example"
printf 'ROBUST_COMPARE verification PASSED (%s)\n' "$root"
