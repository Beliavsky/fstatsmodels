# v0.199.0: Regression on order statistics (ROS) for left-censored data

## Added algorithms

`src/ros.f90` translates the numerical algorithms in
`statsmodels.imputation.ros` (statsmodels 0.14.6):

- `cohn_numbers(observations, censorship)` calculates unique detection limits,
  detected counts in each interval, counts below each limit, censored counts at
  each limit, and estimated probabilities of exceeding the limits.
- `impute_ros(observations, censorship, min_uncensored, max_fraction_censored,
  substitution_fraction, transform)` performs Helsel's regression on order
  statistics (ROS) with multiple detection limits.
- `impute_ros_values(...)` is an array-valued convenience interface.

The routines are exported by both `statsmodels_ros` and the umbrella
`statsmodels` module. Both FPM variants include them.

## Algorithm

With sufficient detected observations, Cohn exceedance probabilities determine
plotting positions for detected and censored observations. The censored plotting
positions are sorted, and standard normal quantiles are computed. Ordinary
least squares fits `log(detected value)` on the detected observations' normal
scores; the fitted line predicts the censored observations, with exponentiation
for the default log transformation. `transform='identity'` fits on the original
scale instead. No external linear algebra library is needed.

With no censored observations, input values pass through unchanged. When there
are too few detected observations or the censored proportion exceeds the
specified threshold, censored measurements are replaced with a fraction of
(their) detection limit. Defaults match statsmodels:
`min_uncensored=2`, `max_fraction_censored=0.8`,
`substitution_fraction=0.5`, and `transform='log'`.

### Result types and ordering

`ros_imputation_results` contains `%final(:)`, `%observations(:)`,
`%censorship(:)`, `%original_index(:)`, `%plot_pos(:)`, `%zprelim(:)`,
`%estimated(:)`, `%slope`, `%intercept`, `%nobs`, `%n_used`, `%n_dropped`,
`%method`, `%status`, and `%message`.

**Important compatibility convention:** in the ROS branch, the returned values
are ordered with censored observations first (in increasing detection limit),
then detected observations (in increasing value). Censored observations whose
limit exceeds the maximum detected value are dropped. `%original_index(:)`
allows mapping surviving rows to the original input. For no-censoring and
substitution branches, the original input order is preserved. This is the
behavior of `statsmodels.imputation.ros.impute_ros(as_array=True)`.

`ros_cohn_results` contains `%lower_dl(:)`, `%upper_dl(:)`,
`%nuncen_above(:)`, `%nobs_below(:)`, `%ncen_equal(:)`,
`%prob_exceedance(:)`, `%n_limits`, `%status`, and `%message`. The last row is a
terminal sentinel with exceedance probability zero. All array indices are
1-based in Fortran.

## Reference verification

`tools/generate_ros_reference.py` creates
`test/fixtures/ros_reference.dat` from Python statsmodels 0.14.6. The fixture
has 420 seeded data sets: 319 ROS regression cases, 60 fallback substitution
cases, and 41 uncensored pass-through cases. It includes multiple detection
limits, repeated observations, occasional censored values above the maximum
observed detection, two transformations, and varied sample sizes.

`test/test_ros.f90` compares final imputed values, normal scores, plotting
positions, Cohn counts and exceedance probabilities against those fixtures.
Both versions pass 78,948 comparisons, with a maximum scaled discrepancy of
2.22e-15. Additional checks exercise invalid inputs.

From either FPM package directory run:

```bash
python tools/verify_ros_gfortran.py --all
```

The verifier compiles library modules in dependency order and runs the ROS
reference test, new example, and retained regression/imputation/time-series
suites. An optional `--cache` argument accepts a previous build directory to
reuse unchanged objects.

## Limitations

- Inputs are numerical one-dimensional arrays, not Pandas DataFrames.
- `transform` currently supports `'log'` and `'identity'`, not arbitrary Python
  user-supplied transform functions.
- Log-scale regression requires positive detected observations.
- Cohn/ROS plotting positions use straightforward loops appropriate for
  moderate data sets; there is no specialized large-data sorting algorithm.
- Native Windows `fpm build` has not been run here; GNU Fortran 14.2.0 was
  used with implicit-interface and bounds checking.

## Suggested next distinct algorithm family

Consider `statsmodels.regression.process_regression.ProcessMLE`, maximum
likelihood with structured within-group covariance for longitudinal data.
