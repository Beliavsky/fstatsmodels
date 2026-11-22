#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-cancorr-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/cancorr.f90" -o cancorr.o
gfortran "${flags[@]}" "$root/test/test_cancorr.f90" cancorr.o -o test_cancorr
(cd "$root" && "$work/test_cancorr")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_cancorr, only : cancorr_fit, canonical_correlation_fit, &
        canonical_correlation_results, canonical_correlation_test_results
    implicit none
    private
    public :: cancorr_fit, canonical_correlation_fit
    public :: canonical_correlation_results, canonical_correlation_test_results
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o umbrella.o
gfortran "${flags[@]}" "$root/example/cancorr.f90" umbrella.o cancorr.o -o example_cancorr
"$work/example_cancorr"
grep -q 'use statsmodels_cancorr, only' "$root/src/statsmodels.f90"
grep -q 'public :: cancorr_fit, canonical_correlation_fit' "$root/src/statsmodels.f90"
echo "ALL CCA numerical references, invalid cases, and example checks PASSED ($root)"
