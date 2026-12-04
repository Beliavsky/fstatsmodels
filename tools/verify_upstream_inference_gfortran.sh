#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
for opt in '-O0 -fcheck=all,no-array-temps -fbacktrace' '-O3 -march=native'; do
    flags=(-std=f2008 -Werror=implicit-interface -I. -J.)
    objects=()
    for name in kinds constants math log_gamma normal incomplete_gamma incomplete_beta; do
        gfortran "${flags[@]}" $opt -c "$root/src/vendor/scifort/$name.f90" -o "$name.o"
        objects+=("$name.o")
    done
    for name in power multitest gof_tables gof rates proportion weightstats; do
        gfortran "${flags[@]}" $opt -c "$root/src/$name.f90" -o "$name.o"
        objects+=("$name.o")
    done
    gfortran "${flags[@]}" $opt "$root/test/test_upstream_inference.f90" "${objects[@]}" -o verify
    (cd "$root" && "$work/verify")
    if [[ "$opt" == '-O0 '* ]]; then
        for name in rates proportion gof weightstats; do
            gfortran "${flags[@]}" $opt "$root/test/test_$name.f90" "${objects[@]}" -o "test_$name"
            (cd "$root" && "$work/test_$name")
        done
    fi
done
