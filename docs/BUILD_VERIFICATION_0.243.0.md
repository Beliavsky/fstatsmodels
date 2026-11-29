# Build verification — v0.243.0

Environment: GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6,
SciPy 1.17.0 and NumPy for reference generation. No new external Fortran
dependencies. FPM was not installed in this environment.

- 1,524 exact rejection-region, 449 exact TOST power and 962 normal-TOST
  power reference cases: all 2,935 passed. Independent SciPy binomial-tail
  inversion and probability calculations provide references for all
  cases. Direct statsmodels comparison (with inactive one-sided sentinels
  normalized and corrected intermediate z values excluded) agrees for
  1,389, 216 and 793 cases respectively, or 2,398 total. Upstream exact
  boundary conventions, empty-region negative probabilities and
  cancellation in rare-event probabilities account for differences.
- Both the focused optimized build and the integrated runtime-checked
  build passed 19,255 numerical and validation checks. Maximum scaled
  error: 4.15917e-14; maximum relative probability error (denominator
  floored at 1e-280): 5.95826e-12. The focused module used
  `-std=f2018 -O3 -Wall -Wextra -Werror -Wno-compare-reals -fcheck=all
  -ffpe-trap=invalid,zero,overflow` with previously compiled bundled
  distribution modules. Test coverage includes n=100,000,000, alpha as
  small as 1e-300, exact ties, degenerate alternatives, tiny tails,
  asymmetric continuity corrections, defaults and invalid inputs.
- Clean dependency-ordered library build using `-std=f2018 -O0
  -fcheck=all -fbacktrace -Werror=implicit-interface
  -ffree-line-length-none`: all 186 library units and all 511 test and
  example sources compiled. The new test and example ran through the
  umbrella `statsmodels` public API.
- The previous standalone proportion verifier was updated for the bundled
  SciFort tail dependencies and passed all 1,768 older reference cases
  and the existing proportion example.
- All 24 selected earlier runtime regression suites passed, including
  count specification, Poisson diagnostics and intervals, rate and rate
  equivalence inference, empirical likelihood, survival analysis,
  regression influence, ARMAX GLS, and feasible GLS.

Native Windows/FPM execution and the entire historical runtime suite
were not tested. The preexisting executable-stack linker warning from
`count_restricted.o` remains. The new scalar interfaces are limited to
100 million Bernoulli trials and alpha >= 1e-300; see the continuation
notes for conventions and approximation limits.

## Reproduce

```sh
python tools/generate_binomial_power_reference.py
python tools/verify_binomial_power_gfortran.py --all --regressions --jobs 4
bash tools/verify_proportion_gfortran.sh
```

For FPM:

```sh
fpm build
fpm test --target test_binomial_power
fpm run --example binomial_power_example
```
