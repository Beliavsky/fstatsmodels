# Build verification: v0.254.0

GNU Fortran 14.2.0 on Linux, November 26, 2026. Python statsmodels 0.14.6.

- Clean dependency-ordered build of all 189 library source units with
  `-std=f2018 -fcheck=all -fbacktrace -Werror=implicit-interface`.
- All 533 test and example sources compiled. The new integrated test and
  example executed successfully through the public statsmodels umbrella.
- All 336 reference cases passed, with 210,913 numerical checks. The maximum
  scaled reference error was 5.800915303666443e-14 using identical parameters
  and covariance; the maximum scaled independently fitted effect error was
  3.739679141009922e-9.
- Eight independently fitted models; 344 probability comparisons with
  statsmodels OrderedModel; independent SciPy complex-step Jacobians.
  Stress checks include remote normal tails at standardized predictor
  magnitude 10,000, nearly coincident logistic thresholds, zero-sum
  probability effects, absent covariance and invalid inputs.
- Optimized module test passed all 336 reference cases and 210,913 checks;
  maximum scaled reference error 5.79813974610488e-14, independently fitted
  effect error 3.320762276270983e-9.
- Five earlier runtime suites passed: ordered, binary_marginal_effects,
  mnlogit_marginal_effects, glm, and discrete.

Native Windows FPM execution and the complete historical runtime suite were
not performed. The existing GNU Fortran executable-stack callback warning
remains. The ordered model fitter still uses its existing finite-difference
observed information; the new marginal-effect Jacobians are analytic.
