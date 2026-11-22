#!/usr/bin/env bash
# Compile the real regression and stability modules with independent statsmodels reference cases.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-stability-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O1 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
for mod in kinds constants math linalg linalg_svd log_gamma normal incomplete_gamma incomplete_beta student_t; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
numpy_objects=()
if [[ -f "$root/src/vendor/numpy_fortran.f90" ]]; then
    gfortran -std=f2018 -O0 -w -ffree-line-length-none -J. -I. \
        -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
    numpy_objects+=(numpy_fortran.o)
fi
for mod in statsmodels_regression statsmodels_stability; do
    gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
objects=(statsmodels_stability.o statsmodels_regression.o "${numpy_objects[@]}" \
    student_t.o incomplete_beta.o incomplete_gamma.o normal.o log_gamma.o \
    linalg_svd.o linalg.o math.o constants.o kinds.o)
gfortran "${flags[@]}" "$root/test/test_stability.f90" "${objects[@]}" \
    -llapack -lblas -o test_stability
(cd "$root" && "$work/test_stability")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    use statsmodels_stability, only : cusum_results, hansen_results, &
        breaks_cusumolsresid, breaks_hansen, linear_reset
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/stability_diagnostics.f90" \
    statsmodels.o "${objects[@]}" -llapack -lblas -o stability_example
"$work/stability_example"
echo "STABILITY verification PASSED ($root)"
