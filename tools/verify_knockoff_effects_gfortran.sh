#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-knockoff-effects-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/knockoff.f90" -o knockoff.o
gfortran "${flags[@]}" "$root/test/test_knockoff_effects.f90" knockoff.o -o test_knockoff_effects
(cd "$root" && "$work/test_knockoff_effects")
(cd "$root" && bash tools/verify_knockoff_gfortran.sh)
grep -q 'use statsmodels_knockoff, only' "$root/src/statsmodels.f90"
echo 'ALL forward and regularized knockoff regression effects checks PASSED'
