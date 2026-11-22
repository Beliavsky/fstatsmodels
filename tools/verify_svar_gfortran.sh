#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Clean GNU Fortran verification of A/B restricted structural VAR models.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-svar-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O1 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
for mod in kinds constants math linalg linalg_svd log_gamma normal incomplete_gamma incomplete_beta student_t; do
    gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
# The large, pre-existing NumPy translation uses some Fortran 2018 constructs.
if [[ -f "$root/src/vendor/numpy_fortran.f90" ]]; then
    gfortran -std=f2018 -O0 -w -ffree-line-length-none -J. -I. \
        -c "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
    numpy_objects=(numpy_fortran.o)
else
    # The portable package's regression module uses scifort_linalg_svd.
    numpy_objects=()
fi
for mod in statsmodels_regression statsmodels_var statsmodels_svar; do
    gfortran "${flags[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
objects=(statsmodels_svar.o statsmodels_var.o statsmodels_regression.o \
         "${numpy_objects[@]}" student_t.o incomplete_beta.o incomplete_gamma.o normal.o \
         log_gamma.o linalg_svd.o linalg.o math.o constants.o kinds.o)
gfortran "${flags[@]}" "$root/test/test_svar.f90" "${objects[@]}" \
    -llapack -lblas -o test_svar
(cd "$root" && "$work/test_svar")
# A small public-module stub checks usage names without triggering compilation
# of unrelated large application modules. The actual umbrella is checked
# separately by the release integration procedure.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_svar, only : svar_fit, svar_fit_from_var, svar_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/svar_identification.f90" \
    statsmodels.o "${objects[@]}" -llapack -lblas -o svar_example
(cd "$root" && "$work/svar_example")
printf 'SVAR reference verification PASSED (%s)\n' "$root"
