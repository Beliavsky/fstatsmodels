#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean dependency-free GNU Fortran test of the contingency-table subpackage.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-contingency-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/contingency_tables.f90" -o contingency.o
gfortran "${flags[@]}" "$root/test/test_contingency_tables.f90" contingency.o -o test_contingency_tables
(cd "$root" && "$work/test_contingency_tables")
# The example is compiled against the same public interface used by the
# umbrella statsmodels module (the full umbrella is checked separately).
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_contingency_tables, only : table2x2, stratified_table, &
        mcnemar, cochrans_q, table2x2_results, stratified_table_results, &
        contingency_test_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/contingency_tables_example.f90" statsmodels.o contingency.o -o example_contingency
(cd "$root" && "$work/example_contingency")
printf 'CONTINGENCY_TABLES verification PASSED (%s)\n' "$root"
