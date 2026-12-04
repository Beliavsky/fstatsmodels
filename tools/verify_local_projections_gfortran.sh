#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
for mode in checked optimized; do
    flags=(-std=f2008 -Werror=implicit-interface -I. -J.)
    if [[ "$mode" == checked ]]; then
        flags+=(-O0 -fcheck=all,no-array-temps -fbacktrace)
    else
        flags+=(-O3 -march=native)
    fi
    objects=()
    for name in kinds constants math normal linalg linalg_svd; do
        gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$name.f90" -o "$name.o"
        objects+=("$name.o")
    done
    gfortran "${flags[@]}" -c "$root/src/local_projections.f90" -o local_projections.o
    objects+=(local_projections.o)
    gfortran "${flags[@]}" "$root/test/test_local_projections.f90" "${objects[@]}" -o verify
    echo "$mode"
    (cd "$root" && "$work/verify")
done
