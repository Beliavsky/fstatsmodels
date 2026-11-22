#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-unitroot-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O1 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
for mod in kinds constants math linalg linalg_svd log_gamma normal incomplete_gamma incomplete_beta student_t; do
  gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
numpy_objects=()
if [[ -f "$root/src/vendor/numpy_fortran.f90" ]]; then
  gfortran -std=f2018 -O0 -w -ffree-line-length-none -J. -I. -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
  numpy_objects+=(numpy_fortran.o)
fi
for mod in statsmodels_regression statsmodels_tsa statsmodels_unitroot; do
  gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
objects=(statsmodels_unitroot.o statsmodels_tsa.o statsmodels_regression.o "${numpy_objects[@]}" \
  student_t.o incomplete_beta.o incomplete_gamma.o normal.o log_gamma.o linalg_svd.o linalg.o math.o constants.o kinds.o)
gfortran "${flags[@]}" "$root/test/test_unitroot.f90" "${objects[@]}" -llapack -lblas -o test_unitroot
(cd "$root" && "$work/test_unitroot")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_unitroot, only : zivot_andrews, range_unit_root_test, &
        za_results, range_unitroot_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/unitroot_tests.f90" statsmodels.o "${objects[@]}" -llapack -lblas -o unitroot_example
"$work/unitroot_example"
echo "Unit-root verification PASSED ($root)"
