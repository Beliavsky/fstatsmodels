#!/usr/bin/env bash
# Independent Python statsmodels reference and strict callback build check.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-distance-dependence-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
for mod in kinds linalg; do
    gfortran "${flags[@]}" -w -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
gfortran "${flags[@]}" -c "$root/src/martingale_difference.f90" -o statsmodels_martingale_difference.o
gfortran "${flags[@]}" -c "$root/src/dist_dependence.f90" -o statsmodels_dist_dependence.o
gfortran "${flags[@]}" "$root/test/test_dist_dependence.f90" statsmodels_dist_dependence.o statsmodels_martingale_difference.o kinds.o linalg.o -o test_dist_dependence
(cd "$root" && "$work/test_dist_dependence")

# A lightweight umbrella validates an actual public API example independently
# of unrelated, older modules. Check the real umbrella has matching exports.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_dist_dependence, only : distance_statistics, distance_covariance, &
        distance_correlation, distance_variance, distance_covariance_test, &
        distance_dependence_results, distance_independence_test_results
    implicit none
    private
    public :: distance_statistics, distance_covariance, distance_correlation
    public :: distance_variance, distance_covariance_test
    public :: distance_dependence_results, distance_independence_test_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/distance_dependence.f90" \
    statsmodels.o statsmodels_dist_dependence.o statsmodels_martingale_difference.o kinds.o linalg.o -o example_distance_dependence
"$work/example_distance_dependence"
grep -q 'use statsmodels_dist_dependence, only' "$root/src/statsmodels.f90"
grep -q 'public :: distance_statistics, distance_covariance' "$root/src/statsmodels.f90"
grep -q 'public :: distance_dependence_results, distance_independence_test_results' "$root/src/statsmodels.f90"

# Specifically reproduce the flag that failed in the user's fpm build.
for mod in kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t; do
    gfortran "${flags[@]}" -w -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
gfortran "${flags[@]}" -c "$root/src/count_restricted.f90" -o statsmodels_count_restricted.o
printf 'Distance-dependence and count-callback strict compilation PASSED (%s)\n' "$root"
