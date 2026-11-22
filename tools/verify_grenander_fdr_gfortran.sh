#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-grenander-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
flags=(-std=f2018 -O2 -fcheck=all -ffree-line-length-none -Werror=implicit-interface -J"$work" -I"$work")
gfortran "${flags[@]}" -c "$root/src/local_fdr_grenander.f90" -o "$work/statsmodels_grenander.o"
gfortran "${flags[@]}" "$root/test/test_grenander_fdr.f90" "$work/statsmodels_grenander.o" -o "$work/test_grenander"
"$work/test_grenander" "$root/test/fixtures/grenander_fdr_reference.dat"
grep -q 'use statsmodels_local_fdr_grenander, only :' "$root/src/statsmodels.f90"
grep -Eq '^version = "[0-9]+\.[0-9]+\.[0-9]+"$' "$root/fpm.toml"
echo "Grenander local FDR verification passed for $root"
