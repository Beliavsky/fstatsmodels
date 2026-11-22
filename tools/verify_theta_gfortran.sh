#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Verifies Theta against statsmodels 0.14.6 fixtures without Python or FPM.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/smf-theta-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O3 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/theta.f90" -o theta.o
gfortran "${flags[@]}" "$root/test/test_theta.f90" theta.o -o test_theta
(cd "$root" && "$work/test_theta")
# Exercise the standalone new-algorithm API with the public umbrella exports.
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_theta, only: theta_fit, theta_results, theta_components
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/theta_forecast.f90" \
    statsmodels.o theta.o -o theta_example
(cd "$root" && "$work/theta_example")
printf 'Theta numerical reference verification PASSED (%s)\n' "$root"
