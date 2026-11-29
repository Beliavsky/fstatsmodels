# Build verification — fstatsmodels v0.238.0

November 25, 2026. GNU Fortran 14.2.0 on Linux; statsmodels 0.14.6.

- All 64 LR cases, four confidence interval cases and 8,118 scalar
  comparisons passed in both optimized and full-library checked builds.
  Maximum scaled discrepancy: 2.4386e-8. The independent reference
  generator optimizes the censored log likelihood directly in primal
  probability and nuisance-coefficient coordinates, with SLSQP and
  KKT refinement. Interval limits invert these independent profiles.
- All 32 independently generated fitted models match statsmodels.
  Of 64 LR comparisons, 42 match the upstream optimizer within 2e-5
  scaled tolerance (maximum discrepancy among the matches 2.154e-7).
  The other comparisons are not claimed to agree with upstream; all 64
  Fortran cases passed the independent reference checks.
- Coverage includes full and partial coefficient restrictions, one to
  three columns, models with and without an intercept, ties, terminal
  censoring, observation-order and scale invariance, ordinary EL
  equivalence without censoring, exact fits, invalid and singular
  designs, infeasible exact-regression null, and a 5,000-row fit and
  constrained test. A deliberately inadequate EM iteration cap is
  reported as nonconvergence. CI bounds and probability moment and
  normalization constraints are tested.
- Focused module, test and example passed `-std=f2018 -O3 -Wall -Wextra
  -Werror -ffpe-trap=invalid,zero,overflow -fcheck=all`. Focused tests
  import the implementation module; the full build uses the facade.
- All 185 library source units and 501 test/example sources compiled
  from a clean directory using `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- Sixteen earlier runtime suites passed: empirical likelihood ANOVA,
  CI, shape and ordinary EL; survival inference; Cox diagnostics;
  survdiff; regularized Cox; duration; cumulative incidence; kernel
  survival and cumulative incidence; MLE and GLM influence; ARMAX GLS;
  and feasible GLS.
- FPM is not installed in the verification environment. Native Windows
  FPM execution and the complete historical runtime suite were not
  verified. Existing executable-stack linker warnings from
  `count_restricted.o` and `emplike.o` remain. Multistart nuisance
  profiling and bracketed confidence intervals do not guarantee global
  optima or coverage in nonregular samples; terminal event conversion
  is an explicit model assumption.
