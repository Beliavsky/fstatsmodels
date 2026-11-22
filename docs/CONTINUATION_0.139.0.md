# Statsmodels-to-Fortran continuation — v0.139.0

**Date:** 2026-11-17. **Base:** v0.138.0. This update retains both independent FPM package variants and all existing numerical algorithms, reference fixtures, and earlier documentation.

## New algorithm: medcouple robust skewness

Added `src/stattools.f90`, an independent Fortran implementation of `statsmodels.stats.stattools.medcouple`. It computes the medcouple statistic as the median of the Hubert–Vandervieren kernel evaluated between all observations at or below and at or above the sample median. **Zero/zero median ties** use the same anti-diagonal ordering as the exact legacy Python statsmodels algorithm, rather than dropping ties. The implementation sorts the observations in `O(n log n)` and calculates the kernel in `O(n²)` time and memory, using in-place three-way quickselect for the kernel median. The exact-statistic implementation is distinct from the faster approximate `use_fast=True` algorithm in newer versions of statsmodels (not translated here).

The scalar/2D generic `medcouple` is exported from `statsmodels_stattools`, `statsmodels_nonparametric`, and `statsmodels`. For 1D input it returns one `real(real64)` statistic; for a 2D input it returns a rank-one allocatable `real(real64)` array. This is a native Fortran API: `axis=1` (the default) processes each column, and `axis=2` processes each row. Python's corresponding axis values are 0 and 1, respectively. An optional `integer, intent(out)` `status` is available in both forms.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : medcouple
integer, parameter :: dp=real64
real(dp) :: data(9)
integer :: status
data=[0.0_dp,1.0_dp,1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,6.0_dp,12.0_dp]
print *, medcouple(data,status)
if (status/=0) error stop 'medcouple failed'
```

The complete runnable example is `example/medcouple_example.f90`.

### Input diagnostics and resource limits

`status=0` means success, `1` means fewer than three observations, `2` means nonfinite data, and `3` means either an invalid matrix axis or exceeding the kernel memory cap. For any failure the scalar result (or corresponding array entry) is an IEEE quiet NaN; an invalid matrix axis returns an empty result. Matrix results use aggregate status (the first failing slice). Data with constant values return medcouple 0. Missing values and NaNs are **not silently omitted**.

To avoid accidental allocation of hundreds of megabytes or more, kernel size is restricted to **20,000,000 pairs** (~160 MB for the kernel itself; scratch storage requires more). Samples exceeding this bound return status 3. Sorted-data shifts are normalized only when their magnitude risks floating-point overflow. Small samples (n<3) are rejected, following the newer fast statsmodels API's stated undefined behavior rather than older legacy behavior.

## Reference verification

The script `tools/generate_medcouple_reference.py` generates `test/fixtures/medcouple_reference.dat` from **Python statsmodels 0.14.6** (the available installed version). For Python statsmodels with an explicit `use_fast` option it selects `use_fast=False`, preserving the same **exact kernel median** reference semantics. Dataset construction includes 1,005 deterministic tests across n=3..2,000: Gaussian, lognormal, heavy-tailed, integer-valued, quantized, highly tied, monotone and reverse-ordered samples, plus reflection and affine transformations. `test/test_medcouple.f90` compares numerical results and checks 2D axes, constant data, invalid input, and resource limits.

```bash
python3 tools/generate_medcouple_reference.py   # optional: requires NumPy and statsmodels
python3 tools/verify_medcouple_gfortran.py        # direct module, strict flags
python3 tools/verify_full_medcouple_gfortran.py   # full source tree and umbrella linkage
fpm build --flag "-Werror=implicit-interface"
```

Previous suites remain in the package, e.g. `python3 tools/verify_runs_gfortran.py`, `bash tools/verify_rank_samplesize_gfortran.sh`, and `bash tools/verify_rank_compare_gfortran.sh`.

## References and future additions

- Python statsmodels stable medcouple API: https://www.statsmodels.org/stable/generated/statsmodels.stats.stattools.medcouple.html
- Python statsmodels exact and fast source: https://www.statsmodels.org/stable/_modules/statsmodels/stats/stattools.html
- Brys, Hubert, and Struyf (2004), *A robust measure of skewness*, JCGS 13(4), 996–1017.

**Recommended next new algorithms:** `statsmodels.stats.stattools.robust_skewness` and `robust_kurtosis`, which compute robust alternatives to ordinary third- and fourth-moment statistics. Do not prioritize infrastructure refinements of already implemented estimators.
