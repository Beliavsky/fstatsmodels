#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Independent Fortran 2008 test of statsmodels.sandbox.regression.gmm estimators.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-iv-gmm-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/iv_gmm.f90" -o iv.o
gfortran "${flags[@]}" "$root/test/test_iv_gmm.f90" iv.o -o test_iv_gmm
(cd "$root" && "$work/test_iv_gmm")
# Validate a useful forecasting/inference program using the exported names.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_iv_gmm, only : iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, &
        iv_gmm_results, iv_prediction_callback
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/iv_gmm_example.f90" statsmodels.o iv.o -o iv_example
(cd "$root" && "$work/iv_example")
printf 'IV/GMM verification PASSED (%s)\n' "$root"
