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
    for name in kinds constants math normal log_gamma incomplete_gamma linalg linalg_svd; do
        gfortran "${flags[@]}" -c "$root/src/vendor/scifort/$name.f90" -o "$name.o"
        objects+=("$name.o")
    done
    for name in robust_scale correlation_tools empirical_histogram robust_covariance resistant_linear_model; do
        gfortran "${flags[@]}" -c "$root/src/$name.f90" -o "$name.o"
        objects+=("$name.o")
    done
    gfortran "${flags[@]}" "$root/test/test_rlm_det_s.f90" "${objects[@]}" -o verify
    echo "$mode"
    (cd "$root" && "$work/verify")
done
