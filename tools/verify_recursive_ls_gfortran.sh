#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Reference checks for RecursiveLS, recursive residuals and CUSUM statistics.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-rls-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2018 -O0 -fcheck=all -fbacktrace -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/recursive_ls.f90" -o recursive_ls.o
gfortran "${flags[@]}" "$root/test/test_recursive_ls.f90" recursive_ls.o -o test_recursive_ls
(cd "$root" && "$work/test_recursive_ls")
grep -q 'use statsmodels_recursive_ls, only' "$root/src/statsmodels.f90"
grep -q 'public :: recursive_ls_results' "$root/src/statsmodels.f90"
echo "RecursiveLS statsmodels references and umbrella exports passed ($root)"
