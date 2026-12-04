#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
for opt in '-O0 -fcheck=all -fbacktrace' '-O3 -march=native'; do
    # Intentional word splitting for compiler option list.
    gfortran -std=f2008 $opt -Werror=implicit-interface -c "$root/src/power.f90" "$root/src/oneway.f90"
    gfortran -std=f2008 $opt -Werror=implicit-interface "$root/test/test_oneway_inference.f90" oneway.o power.o -o verify
    (cd "$root" && "$work/verify")
done
