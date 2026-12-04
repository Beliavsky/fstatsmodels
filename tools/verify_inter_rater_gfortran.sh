#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-inter-rater-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/inter_rater.f90" -o inter_rater.o
gfortran "${flags[@]}" "$root/test/test_inter_rater.f90" inter_rater.o -o test_inter_rater
(cd "$root" && "$work/test_inter_rater")
gfortran "${flags[@]}" "$root/test/test_krippendorff_alpha.f90" inter_rater.o -o test_krippendorff_alpha
(cd "$root" && "$work/test_krippendorff_alpha")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_inter_rater, only : rater_counts_results, kappa_results, &
        aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa, krippendorff_alpha
    implicit none
    private
    public :: rater_counts_results, kappa_results
    public :: aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa, krippendorff_alpha
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/inter_rater.f90" umbrella.o inter_rater.o -o example_inter_rater
"$work/example_inter_rater"
gfortran "${flags[@]}" "$root/example/krippendorff_alpha.f90" umbrella.o inter_rater.o -o example_krippendorff_alpha
"$work/example_krippendorff_alpha"
grep -q 'use statsmodels_inter_rater, only' "$root/src/statsmodels.f90"
grep -q 'public :: fleiss_kappa, randolph_kappa, cohens_kappa' "$root/src/statsmodels.f90"
echo "ALL inter-rater reference, validation, and example checks PASSED ($root)"
