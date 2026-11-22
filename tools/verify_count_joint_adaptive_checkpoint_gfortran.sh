#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Verify adaptive multivariate joint scheduler restarts across separate processes.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build="$(mktemp -d "${TMPDIR:-/tmp}/smf-joint-region-restart-XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
cd "$build"
base=(-std=f2008 -O1 -fcheck=all -ffree-line-length-none -J. -I.)
strict=(-std=f2008 -O3 -fcheck=all -ffree-line-length-none -J. -I.)
vendors=(kinds constants math linalg log_gamma normal incomplete_gamma incomplete_beta student_t)
extra=()
if [[ "$root" == *portable ]]; then
    vendors+=(linalg_svd)
else
    extra=(-llapack -lblas)
fi
for mod in "${vendors[@]}"; do
    gfortran "${base[@]}" -c "$root/src/vendor/scifort/$mod.f90" -o "$mod.o"
done
if [[ "$root" != *portable ]]; then
    gfortran -O0 -w -ffree-line-length-none -J. -I. -c \
        "$root/src/vendor/numpy_fortran.f90" -o numpy_fortran.o
fi
for mod in statsmodels_regression statsmodels_glm statsmodels_discrete statsmodels_count_margins; do
    gfortran "${base[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
for mod in statsmodels_count_restricted statsmodels_zero_inflated statsmodels_hurdle; do
    gfortran "${strict[@]}" -c "$root/src/${mod#statsmodels_}.f90" -o "$mod.o"
done
gfortran "${strict[@]}" "$root/test/test_count_joint_adaptive_checkpoint.f90" ./*.o "${extra[@]}" \
    -o test_count_joint_adaptive_checkpoint
./test_count_joint_adaptive_checkpoint init
./test_count_joint_adaptive_checkpoint invalid
./test_count_joint_adaptive_checkpoint resume
./test_count_joint_adaptive_checkpoint same
./test_count_joint_adaptive_checkpoint init
./test_count_joint_adaptive_checkpoint damage
./test_count_joint_adaptive_checkpoint recover
# Simulated interruption during a later pilot must leave earlier pilots recoverable.
if ./test_count_joint_adaptive_checkpoint partial > partial.log 2>&1; then
    cat partial.log
    echo 'Unexpected success: interruption simulation did not stop' >&2
    exit 1
fi
if ! grep -q 'Intentional interruption after first saved null' partial.log; then
    cat partial.log
    echo 'Partial run did not fail at the intended stage' >&2
    exit 1
fi
./test_count_joint_adaptive_checkpoint partial_resume
./test_count_joint_adaptive_checkpoint student_init
./test_count_joint_adaptive_checkpoint student_resume
gfortran "${strict[@]}" "$root/example/count_joint_adaptive_checkpoint.f90" ./*.o "${extra[@]}" \
    -o count_joint_adaptive_checkpoint
./count_joint_adaptive_checkpoint init
./count_joint_adaptive_checkpoint resume
gfortran "${strict[@]}" "$root/test/test_count_joint_hurdle_adaptive_checkpoint.f90" ./*.o "${extra[@]}" \
    -o test_count_joint_hurdle_adaptive_checkpoint
./test_count_joint_hurdle_adaptive_checkpoint init
./test_count_joint_hurdle_adaptive_checkpoint resume
printf 'Adaptive joint scheduler durable restart PASS (%s)\n' "$root"
