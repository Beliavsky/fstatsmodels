#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-filters-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/filters.f90" -o statsmodels_filters.o
gfortran "${flags[@]}" "$root/test/test_filters.f90" statsmodels_filters.o -o test_filters
(cd "$root" && "$work/test_filters")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_filters, only : hpfilter, bkfilter, cffilter, &
        filter_results, filter_results_2d
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/tsa_filters.f90" statsmodels.o statsmodels_filters.o -o tsa_filters_example
"$work/tsa_filters_example"
echo "Time-series filters PASSED: $root"
