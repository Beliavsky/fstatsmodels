# v0.316.0 — Finite-mixture and panel latent-class logit

This is an independent extension of the existing alternative-specific
conditional and nested-logit routines, not a translation of an existing
statsmodels finite-mixture estimator. Public interfaces are available
through `statsmodels` and `statsmodels_latent_class_logit`.

## Data and model

Use `x(n,j,p)` for n choice occasions, j alternatives and p explanatory
variables, and `y(n)` for the one-based index of each chosen alternative.
The optional logical mask `available(n,j)` excludes alternatives from
individual choice sets. Each occasion must have at least one available
alternative and the chosen alternative must be available. All design
entries must be finite, even when the alternative is unavailable.

The optional integer vector `groups(n)` assigns choice occasions to
independent individuals. Arbitrary signed integer labels, nonconsecutive
occasions and unequal numbers of choices per individual are supported.
Without groups, each choice occasion is a distinct individual.

With class c, coefficient vector beta_c and available set A_i, define

```
P(i,j,c) = exp(x(i,j,:) beta_c) / sum_{l in A_i} exp(x(i,l,:) beta_c)
L(g,c)   = product_{i in g} P(i,y(i),c)
L(g)     = sum_c w(c) L(g,c)
r(g,c)   = w(c) L(g,c) / L(g)
```

The same class is shared by all occasions in group g, with conditional
independence given that class. The objective for unregularized fitting is
`sum_g log(L(g))`. The implementation evaluates these expressions in log
space and differences the design relative to the first available
alternative before forming utilities. Unavailable alternatives have
probability zero and log probability minus infinity. All coefficients
are alternative-specific design coefficients (including any encoded
alternative-specific intercepts). Do not include regressors that have
identical values for every available alternative within every choice set;
use an identified design and suitable reference coding.

## Public interfaces

```fortran
fit = latent_class_logit_fit(x, y, 2, groups=person, available=mask, &
                             n_init=5, seed=42, maxiter=500)
pred = fit%predict(new_x, available=new_mask)
ev = fit%evaluate(x, y, groups=person, available=mask)
sel = latent_class_logit_select(x, y, [1,2,3], groups=person, &
                                available=mask, criterion='bic')
```

`fit%params(p,k)` and `fit%class_weights(k)` hold the class-specific
coefficients and population proportions. `fit%posterior(g,k)` contains
the probabilities of class membership given each individual's observed
choices, and `fit%labels(g)` the most probable class (one-based; ties
choose the first). Group labels appear in their first-occurrence order;
`fit%group_labels(g)` and `fit%group_index(n)` give the mapping. Additional
fields include `group_loglike`, `loglike`, `objective`, `aic`, `bic`,
`nobs`, `ngroups`, `nparams`, `iterations`, `converged`, `status`,
`loglike_history`, `objective_history`, `best_start`, `successful_starts`,
`incomplete_msteps`, `start_status`, `start_loglike` and `start_objective`.
The histories include the initial objective and all accepted EM updates.

`latent_class_logit_predict(x,params,class_weights[,available])` returns
`latent_logit_prediction` with `probabilities(n,j)`,
`log_probabilities(n,j)`, `class_probabilities(n,j,k)` and
`class_log_probabilities(n,j,k)`. The mixture is a population prediction
when the input weights are the population proportions. Given an observed
person's history, predict their next choice by supplying the posterior
weights computed from that history instead:

```fortran
individual = latent_class_logit_predict(new_x, fit%params, &
                                         fit%posterior(g,:), available=new_mask)
```

Do not use the posterior based on the choices being predicted for an
out-of-sample performance evaluation. Prediction and fixed-parameter
likelihood evaluation accept nonnegative class weights with at least one
positive entry; weights are normalized internally. For a sequence of new
choices by one person, the product of marginal mixture probabilities is
not the shared-class joint probability; use `latent_class_logit_evaluate`
with the corresponding group labels and appropriate prior class weights.
That function returns `latent_logit_evaluation`, with total log likelihood,
individual likelihood contributions, posterior probabilities, group map
and a population-weighted prediction object.

## Estimation and diagnostics

The E-step computes r(g,c) by log-sum-exp. The M-step updates class weights
as the average posterior probability across individuals, not occasions,
and fits a weighted alternative-specific logit for each class using the
posterior of the associated individual as each occasion's weight. Each
weighted logit uses an analytic score and information matrix, scaled
Cholesky solve, gradient fallback, and damped Newton line search. The
weighted objective uses compensated summation and a rounding-aware
acceptance test. EM is allowed to make incomplete M-step updates when
these still improve the outer objective. A start is discarded if a class
loses all posterior mass or a numerical failure occurs.

The optional `ridge` (default zero) penalizes the sum of squared
coefficients in internally scaled coordinates. The scale for each
predictor is its maximum absolute difference from the first available
alternative within each choice set (one for an identically zero column).
If `s` is this vector, the penalized objective is
`loglike - ridge/2 * sum((s * beta_c)**2 over all c)`. Returned coefficients
are in original input units. The penalized objective, not necessarily the
raw likelihood, is nondecreasing apart from rounding. For positive ridge,
AIC and BIC are deliberately left NaN.

By default five starts perturb the pooled fit in scaled coordinates,
using a private deterministic RNG. `seed` changes this RNG without
altering the Fortran intrinsic RNG state. Alternatively supply both
`params_init(p,k)` and strictly positive `weights_init(k)` and use a
single start. Class labels are not sorted; label switching is expected.
`maxiter=0` returns the starting fit with budget status. `tol` controls
the relative outer objective change (default 1e-8), `mstep_tol` the
scaled weighted-score criterion (default 1e-9), and `mstep_maxiter` the
inner iteration budget (default 60). Convergence requires a small outer
objective change and successful inner convergence on that iteration.
The best numerically valid start is the one with the largest objective,
which may have exhausted its budget; always inspect `status` and
`start_status`. A convergence flag is not a guarantee of identification
or a global maximum.

The nominal parameter count is k*p+k-1. For unregularized models,
`AIC=-2*loglike+2*nparams` and `BIC=-2*loglike+log(ngroups)*nparams`;
the BIC sample size is the number of independent individuals. The
selection function fits the supplied positive class counts and ranks
converged candidate fits by AIC or BIC (default BIC), returning the
selected count, best fit, candidate criteria and statuses. AIC/BIC are
heuristic for mixtures because the regular-model assumptions can fail
when classes coincide or weights approach zero. No standard errors,
observed mixture information, covariate-dependent membership, sampling
weights, correlated errors within a class, or continuous random
coefficients are implemented. Separation and weak identification may
require regularization, multiple starts or a different model.

Status codes: `latent_logit_success=0`, `latent_logit_budget=1`,
`latent_logit_invalid=2`, `latent_logit_numerical=3`. Invalid result
objects may contain unallocated arrays. There is no external BLAS/LAPACK
dependency. Dense prediction output has O(n*j*k) storage.

## Verification

Run `python tools/generate_latent_class_logit_reference.py` to regenerate
the fixture using NumPy, SciPy and statsmodels. The independent reference
uses vectorized log probabilities and SciPy optimization for the weighted
logit M steps. The test suite includes 36 fixed-parameter cases, 24
fixed-iteration EM cases, a converged two-class likelihood fit, and four
one-class comparisons with statsmodels ConditionalLogit. It additionally
checks AIC/BIC selection, seeded starts, probability normalization, class
label permutation, group order, rare/zero weights, extreme utility
differences, invalid inputs, and RNG state isolation.

`python tools/verify_latent_class_logit_gfortran.py --all --regressions`
compiles the library, runs the new test and example, compiles all test and
example sources and runs selected earlier suites. The reduced-size ZIP
retains the new reference fixture; older omitted fixtures are documented
in `OMITTED_PREVIOUS_FIXTURES.txt`.

The new test performed 114,304 numerical checks. Maximum scaled errors
were 1.025957e-12 (evaluation), 1.283055e-10 (fixed-step EM), and
3.693724e-8 (converged fit), scaled by max(1,abs(reference)).

All 237 library units and 657 test/example sources compiled or were
reused, and all five selected earlier runtime suites passed (conditional
logit/Poisson, conditional multinomial logit, multinomial logit, nested
logit and Gaussian mixture). GNU Fortran 14.2 was used with runtime
checking; FPM was unavailable. The previously omitted
`mnlogit_reference.dat` was temporarily restored from an older archive
for regression verification and is not included in this reduced ZIP.
The linker reported pre-existing executable-stack warnings.

## Recommended next development

A continuous-random-coefficient mixed logit estimator, with simulated
maximum likelihood, reproducible common simulation draws, shared panel
random coefficients, and predicted choice probabilities, would extend
this discrete approximation to continuous preference heterogeneity.
