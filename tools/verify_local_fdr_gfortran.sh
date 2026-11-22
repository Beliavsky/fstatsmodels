#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Self-contained compiler and reference-fixture regression test.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-localfdr-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
flags=(-std=f2018 -O2 -fcheck=all -ffree-line-length-none -Werror=implicit-interface -J"$work" -I"$work")
gfortran "${flags[@]}" -c "$root/src/local_fdr.f90" -o "$work/statsmodels_local_fdr.o"
gfortran "${flags[@]}" "$root/test/test_local_fdr.f90" "$work/statsmodels_local_fdr.o" -o "$work/test_local_fdr"
"$work/test_local_fdr" "$root/test/fixtures/local_fdr_statsmodels_reference.dat" \
  "$root/test/fixtures/empirical_null_statsmodels_reference.dat"
grep -q 'use statsmodels_local_fdr, only :' "$root/src/statsmodels.f90"
if ! grep -Eq '^version = "[0-9]+\.[0-9]+\.[0-9]+"$' "$root/fpm.toml"; then
    echo 'Package version is not v0.130.0' >&2
    exit 1
fi
echo "Local FDR/empirical-null verification passed for $root"
