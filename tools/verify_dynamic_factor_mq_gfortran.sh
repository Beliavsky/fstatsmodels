#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Standalone GNU Fortran verification of DynamicFactorMQ vs statsmodels fixtures.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/sm-dfmq-XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cd "$work"
flags=(-std=f2008 -O2 -fcheck=all -fbacktrace -Wall -Wextra -Werror=implicit-interface -J. -I.)
gfortran "${flags[@]}" -c "$root/src/dynamic_factor_mq.f90" -o dynamic_factor_mq.o
gfortran "${flags[@]}" "$root/test/test_dynamic_factor_mq.f90" dynamic_factor_mq.o -o test_dynamic_factor_mq
(cd "$root" && "$work/test_dynamic_factor_mq")
gfortran "${flags[@]}" "$root/test/test_dynamic_factor_mq_em.f90" dynamic_factor_mq.o -o test_dynamic_factor_mq_em
(cd "$root" && "$work/test_dynamic_factor_mq_em")
cat > statsmodels.f90 <<'F90'
module statsmodels
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_fit, &
        dynamic_factor_mq_results, dynamic_factor_mq_forecast_results
    implicit none
end module statsmodels
F90
gfortran "${flags[@]}" -c statsmodels.f90 -o statsmodels.o
gfortran "${flags[@]}" "$root/example/dynamic_factor_mq_forecast.f90" \
    statsmodels.o dynamic_factor_mq.o -o dynamic_factor_mq_example
(cd "$root" && "$work/dynamic_factor_mq_example")
printf 'DynamicFactorMQ verification PASSED (%s)\n' "$root"
