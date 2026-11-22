#!/usr/bin/env bash
# Clean targeted numerical checks for statsmodels.stats.weightstats port.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-weightstats-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/power.f90" -o statsmodels_power.o
gfortran "${flags[@]}" -c "$root/src/weightstats.f90" -o statsmodels_weightstats.o
gfortran "${flags[@]}" "$root/test/test_weightstats.f90" statsmodels_weightstats.o statsmodels_power.o -o test_weightstats
(cd "$root" && "$work/test_weightstats")
# Independent umbrella build for fast verification of the module and example.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_weightstats, only : weighted_stats_result, weighted_test_result, &
        weighted_interval_result, weighted_tost_result, weighted_cov_result, &
        weighted_quantile_result, descrstatsw, descrstatsw_matrix, weighted_quantile, &
        weighted_mean_test, weighted_mean_interval, weighted_mean_tost, &
        weighted_compare, weighted_compare_interval, weighted_compare_tost, weighted_paired_tost
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/weightstats_example.f90" \
    statsmodels.o statsmodels_weightstats.o statsmodels_power.o -o weightstats_example
"$work/weightstats_example"
printf 'WEIGHTSTATS verification PASSED (%s)\n' "$root"
