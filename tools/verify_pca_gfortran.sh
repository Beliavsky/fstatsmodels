#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone PCA numerical verification without FPM, BLAS, or Python at test time.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-pca-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/pca.f90" -o statsmodels_pca.o
gfortran "${flags[@]}" "$root/test/test_pca.f90" statsmodels_pca.o -o test_pca
(cd "$root" && "$work/test_pca")
# Test the new umbrella-module interface separately from unrelated algorithms.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_pca, only: pca_fit, pca_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/pca_multivariate.f90" statsmodels.o statsmodels_pca.o -o pca_multivariate
(cd "$root" && "$work/pca_multivariate")
printf 'PCA numerical reference verification PASSED (%s)\n' "$root"
