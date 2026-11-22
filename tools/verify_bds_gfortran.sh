#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Test BDS statistics against statsmodels 0.14.6 numeric fixtures.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-bds-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O2 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/bds.f90" -o bds.o
gfortran "${flags[@]}" "$root/test/test_bds.f90" bds.o -o test_bds
(cd "$root" && "$work/test_bds")
grep -q 'use statsmodels_bds, only' "$root/src/statsmodels.f90"
grep -q 'public :: bds_results, bds, bds_test, bds_values' "$root/src/statsmodels.f90"
echo "BDS numerical, diagnostics, and umbrella exports PASSED ($root)"
