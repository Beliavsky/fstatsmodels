# v0.315.0 — Two-level nested logit

Independent implementation of random-utility-consistent two-level nested
multinomial logit, motivated by the experimental `RU2NMNL` tree walker in
`statsmodels.sandbox.regression.runmnl` (statsmodels 0.14.6). That class
constructs symbolic probability expressions but does not implement a
numerical likelihood or estimator. The new Fortran routines implement the
standard nested-logit probability formulas, rather than copying the
unfinished Python source. All routines are exported by `statsmodels` and
are also available in `statsmodels_nested_logit`. Existing conditional
multinomial logit and multinomial logit estimators are unchanged.

## Model and data layout

For choice set i, the deterministic utility of alternative j is
`V(i,j) = dot_product(x(i,j,:), beta)`. The alternatives are partitioned into
mutually exclusive, exhaustive nests. With scale (inclusive-value)
parameter `tau(h)` in (0,1], define

```
L(i,h) = log(sum(exp(V(i,j)/tau(h)), j available in nest h))
W(i,h) = tau(h)*L(i,h)
Q(i,j) = exp(V(i,j)/tau(h)-L(i,h))
P(i,h) = exp(W(i,h))/sum(exp(W(i,k)), k active)
P(i,j) = Q(i,j)*P(i,h)
```

Nests with no available alternatives in a choice set are excluded. An
unavailable alternative has zero probability and negative-infinite log
probability. At least one alternative must be available for every row;
the observed choice must be available. All utilities are shifted by a
common observation-specific constant and conditional logits are shifted
within their nests before exponentiation. This avoids overflow and
retains finite log probabilities even when ordinary probabilities
underflow. Inputs must be finite, including unused design entries.

`x(n,j,p)` contains n choice sets, j alternatives and p coefficients in
that order. `y(n)` contains one-based chosen alternative indices.
`nest(j)` contains one-based nest indices with no gaps; the same nest
membership applies to every choice set. `available(n,j)` is an optional
logical mask. Without it all alternatives are available. `beta(p)` is the
coefficient vector and `tau(g)` has one entry per nest. Generic and
alternative-specific coefficients, alternative-specific intercepts and
nest-specific covariates can all be encoded through the design array
(e.g. an intercept column that is one for a single alternative and zero
elsewhere). A common intercept or a predictor with identical values for
all alternatives in every choice set is unidentified; omit these
columns and use reference coding for intercepts. The user is responsible
for a substantively identified design and sufficiently informative data.

## Prediction and likelihood

```fortran
pred = nested_logit_predict(x, nest, beta, tau, available=available, &
                            marginal_effects=.true.)
call nested_logit_evaluate(x, y, nest, beta, tau, ll, score, status, &
                           available=available, score_obs=score_obs)
```

The result `%probabilities(n,j)` and `%log_probabilities(n,j)` store
ordinary and log probabilities. With `marginal_effects=.true.`,
`%utility_derivatives(n,j,j)` contains dP(i,j)/dV(i,l), in positions
(i,j,l). Unavailable alternatives have zero derivatives; rows of the
Jacobian sum to zero (adding a common utility constant has no effect)
and columns sum to zero (the probabilities sum to one). To obtain the
partial derivative with respect to the k-th regressor of alternative l,
multiply this utility derivative by `beta(k)`. For a perturbation that
changes multiple utilities, apply the chain rule and sum the relevant
utility derivatives. Derivatives are continuous marginal effects, not
finite discrete changes; for discrete regressors compare two predictions.
The optional Jacobian requires O(n*j*j) storage.

`nested_logit_evaluate` returns the SUM of log chosen probabilities,
not the negative likelihood. `score(p+g)` and optional
`score_obs(n,p+g)` are analytic gradients in natural parameter order
`[beta, tau]`, including derivatives for tau values that may be fixed
for estimation. They are computed from within-nest weighted predictor
means and conditional entropy, without subtracting nearly equal CDFs.
The scale derivatives at tau=1 refer to the smooth likelihood formula,
not a one-sided constrained score. The routine returns a status rather
than stopping on invalid input.

## Fitting and inference

```fortran
fit = nested_logit_fit(x, y, nest, available=available)
fit = nested_logit_fit(x, y, nest, tau_start=[0.7_dp,1.0_dp], &
                       estimate_tau=[.true.,.false.], &
                       start_params=beta0, min_tau=0.05_dp, &
                       maxiter=500, tol=1.0e-8_dp)
pred = fit%predict(new_x, available=new_available, marginal_effects=.true.)
```

The optimizer is projected inverse-BFGS with Armijo backtracking and
an explicit projected-gradient convergence criterion applied to the
average negative log likelihood. Estimated scales are constrained to
`[min_tau,1]` (default lower bound 0.05), and fixed scales may be any
finite value in (0,1]. By default estimate scales of nonsingleton nests
when there is more than one nest; start those scales at max(0.8,min_tau)
and fixed scales at one. The user can fix additional scales through
`estimate_tau`, and can provide starts for all coefficients and scales.
Singleton scales and scales of a one-nest model must be fixed because
these parameters are not separately identified. For a fixed-scale model
with all scales equal to one, the probability model reduces to ordinary
multinomial (alternative-specific conditional) logit. Standardizing
predictors and trying several feasible starts is advisable for difficult
models. The local optimizer does not guarantee a global maximum.

The `nested_logit_results` fields include `%params(p)`, `%tau(g)`,
`%nest`, `%fitted`, `%score(p+g)`, `%iterations`, `%converged`, `%status`,
`%message`, `%projected_score_norm` (per choice set), `%estimated_tau(g)`,
`%at_bound(p+g)`, `%nparams` (nominal number of freely estimated
parameters), `%loglike`, `%aic`, `%bic` and `%loglike_history` (including
starting likelihood). Information criteria count all nominally estimated
parameters even at a bound; usual regular-model justification is weaker
there. Prediction on new data requires the same alternative and predictor
ordering; pass a new availability mask when appropriate.

For converged fits, the observed information is computed by centered
finite differences of the analytic score and inverted using a scaled
Cholesky factorization. The covariance matrix and standard errors use
natural parameter order `[beta,tau]`. Fixed and active-bound parameters
are excluded from the inversion and their rows/columns and standard
errors are NaN. `%covariance_mask` identifies reported entries, and
`%covariance_valid` indicates successful inversion of the retained
block. This is conditional covariance when parameters are held at an
active bound, not unrestricted joint inference or a boundary-adjusted
confidence interval. Singular or nonpositive information leaves the
covariance unavailable; numerical score convergence alone does not prove
identification. Inference assumes independent choice sets. No sandwich
or cluster-robust covariance, cross-nested logit, arbitrary-depth trees,
random coefficients, or sample weights are implemented here.

Status values: `nested_logit_success=0`, `nested_logit_budget=1`,
`nested_logit_invalid=2`, `nested_logit_numerical=3`. A nonconverged fit
may retain the last accepted feasible parameters and likelihood; always
inspect status before using them. Invalid inputs may have unallocated
result components. Bounds and numerical limits are floating-point limits,
not exact arithmetic guarantees.

## Verification

The reproducible reference generator `tools/generate_nested_logit_reference.py`
uses NumPy/SciPy, complex-step derivatives of a separately implemented
nested-GEV log probability, SciPy L-BFGS-B, and numerical observed
information. For 18 ordinary-logit limiting cases it also checks
likelihoods and scores directly against statsmodels 0.14.6
`ConditionalLogit`. No direct fit comparison to `RU2NMNL` is possible
because the upstream prototype does not provide a numerical fit.

`test/test_nested_logit.f90` compares 48 fixed-parameter cases and 18
maximum-likelihood cases (three with active bounds), including scores,
probability Jacobians, conditional covariance and prediction. It checks
95,442 scalar quantities in addition to status and structural invariants.
The largest scaled discrepancies in the runtime-checked numerical suite
were 3.052891e-12 for evaluation, 1.582024e-8 for fitted parameters and
probabilities, 8.452182e-16 for fitted log likelihood, and 2.112761e-10
for covariance. Cases include singleton nests, unavailable nests and
alternatives, extreme logits, common utility shifts, zero-information
intercepts, invalid inputs and budget exhaustion.

Run from the project directory:

```
python tools/generate_nested_logit_reference.py
python tools/verify_nested_logit_gfortran.py --all --jobs 4
```

The new fixture is included in the reduced-size archive. The optional
`--regressions` flag runs four earlier runtime suites; older omitted
fixtures (see `OMITTED_PREVIOUS_FIXTURES.txt`) must be restored or
regenerated first. The integrated build compiled all 236 library units and all 655 test/example
sources with GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface
-fcheck=all`. Four earlier runtime suites passed (conditional logit/Poisson,
conditional multinomial logit, multinomial logit, subset comparisons).
The omitted `mnlogit_reference.dat` was temporarily restored for this run,
then removed from the reduced archive. The linker reported a pre-existing
executable-stack warning for `glm_power_enet.o`. FPM builds use the same
sources and manifest; FPM is not available in the verification environment.

## Suggested continuation

Implement finite mixture logit / latent-class discrete choice models,
using the existing nested or ordinary logit probability evaluators and
EM-based class responsibilities. This would allow unobserved differences
in preferences across decision makers, with repeated choice sets sharing
a latent class if panel identifiers are supplied.
