# Build verification for 0.244.0

The proportional chi-square implementation passed the following checks in
Linux using GNU Fortran 14.2.0, Python statsmodels 0.14.6, SciPy 1.17.0,
and NumPy 2.3.5.

- 180 omnibus reference cases and 280 pairwise testing families; all passed.
- 30,340 numerical and validation checks, including a 44,850-comparison
  family, structural zeros, extreme trial totals, tiny differences,
  one-sided alternatives, and all eleven multiple-testing corrections.
- 175 omnibus cases and 134 pairwise families also agree directly with
  statsmodels. Other cases use independent exact rational Pearson statistics,
  SciPy tail probabilities, and statsmodels multiple-testing adjustments.
- Maximum scaled error: 1.387779e-14; maximum relative probability error
  (with a denominator floor of 1e-280): 3.394275e-12.
- Both the focused optimized, runtime-checked build and clean integrated
  runtime-checked build passed. The new proportion module was compiled
  with `-O3 -Wall -Wextra -Werror -Wno-compare-reals -Werror=implicit-interface
  -fcheck=all -ffpe-trap=invalid,zero,overflow` in the focused build.
- All 186 library compilation units and 513 test/example sources compiled
  with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. The new test and example executed through
  the public umbrella module.
- All 26 selected earlier runtime suites passed (proportion, binomial power,
  multiple testing, count specification, Poisson diagnostics and intervals,
  rate and rate-equivalence inference, empirical likelihood, survival
  analysis, regression influence, ARMAX GLS and feasible GLS).
- The standalone proportion verification script passed all 1,768 reference
  cases and the older example after addition of the multitest dependency.

The preexisting executable-stack linker warning from count_restricted.o
remains. FPM was not installed; native Windows/FPM execution and the full
historical runtime suite were not tested. The new routines use independent
binomial counts and asymptotic inference, with no Yates correction,
clustering or survey weighting. See CONTINUATION_0.244.0.md for details.

## Reproduction

```sh
python tools/generate_proportion_chisquare_reference.py
python tools/verify_proportion_chisquare_gfortran.py --all --regressions --jobs 4
bash tools/verify_proportion_gfortran.sh
```
