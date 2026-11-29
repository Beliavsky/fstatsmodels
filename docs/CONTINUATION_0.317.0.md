# Continuation 0.317.0: Continuous random-coefficient mixed logit

This release extends the nested and latent-class logit models with simulated
maximum likelihood for alternative-specific continuous random coefficients.
It is an independent implementation, not a translation of an upstream
statsmodels mixed-logit estimator.

## Model and interfaces

Import `mixed_logit_draws`, `mixed_logit_nparams`, `mixed_logit_evaluate`,
`mixed_logit_fit`, `mixed_logit_predict` and the corresponding result types
from `statsmodels`. The design `x(n,j,k)` contains k covariates for j
alternatives in n choice situations. `y(n)` contains one-based indices of
selected alternatives. Optional `available(n,j)` masks unavailable alternatives.
Optional integer `groups(n)` defines independent people with repeated choices;
identifiers need not be consecutive or sorted. If omitted, every row is its
own independent choice situation. Available and chosen alternatives must be
valid; all design entries must be finite, including unused alternatives.

Let `random_index(r)` specify the distinct one-based indices of coefficients
that vary randomly. For each integration draw z of length r, the underlying
normal coefficients are `mu(random_index) + L*z`, where L is lower triangular.
Other coefficients are fixed at mu. Optional `distribution(r)` codes are:

- 0: normal (default);
- 1: positive lognormal, exp(latent normal coefficient);
- -1: negative lognormal, -exp(latent normal coefficient).

The parameter vector contains the k means (fixed coefficients for indices
outside `random_index`), followed by the lower triangle of L in row order.
Diagonal entries are stored as their natural logarithms; off-diagonal entries
are untransformed. With `diagonal=.true.`, only the r log diagonal entries
are stored. For example, two random coefficients with a full factor use
`[mu1, mu2, log(L11), L21, log(L22)]`. `mixed_logit_nparams(k,r,diagonal)`
returns the required vector length. `random_index` can be empty for ordinary
logit. The fitted `factor` is the Cholesky factor of the **latent normal**
covariance, not the covariance of lognormal-transformed coefficients.

For each choice situation i and draw h, conditional probabilities are softmax
of the available alternatives' utilities. For a person g with multiple
observations, the simulated likelihood contribution is the mean, over draws,
of the product of the conditional probabilities of that person's observed
choices. Integration is performed after multiplying within-person probabilities
(not separately per choice). The log likelihood and its analytic score use
streaming log-sum-exp accumulation. Group-level scores and posterior weights
are returned in first-occurrence group order; `group_index` maps each row to
its group. `posterior=.false.` omits allocation of the group-by-draw weights
for likelihood-only calls.

`mixed_logit_draws(r,ndraws,seed,skip,antithetic)` generates standard normal
Halton integration draws of shape (r,ndraws) with optional deterministic
Cranley-Patterson shifts. Default skip is 31, seed 0 is unshifted, and antithetic
pairing is enabled by default (requiring an even draw count). The same seed
reproduces the same draws without affecting Fortran's global random-number
state. Arbitrary user-supplied standard-normal draw matrices are supported.
The common draw grid is used for all people. The generator supports up to
128 random coefficients and at most 100 million draw entries.

`fit = mixed_logit_fit(x,y,random_index,params_init,draws,distribution,groups,available,diagonal,free,maxiter,tol,ndraws,seed)`
maximizes the simulated log likelihood with inverse BFGS and a backtracking
Armijo line search. `params_init` is required. Optional `free` fixes selected
parameters; if all are fixed the fit simply evaluates the likelihood. Default
integration uses 256 antithetic Halton draws, default maxiter is 250, and tol
is 1e-7 on the maximum absolute free score per independent group. Draws are
held fixed across all evaluations. Fit results include parameters, the latent
normal factor, likelihood history, posterior weights, convergence status, AIC
and BIC (BIC uses the number of independent groups). Status constants are
`mixed_logit_success` (0), `mixed_logit_budget` (1), `mixed_logit_invalid` (2)
and `mixed_logit_numerical` (3). Check status before using allocated results.

`mixed_logit_predict` or `fit%predict(xnew,available,draw_weights,effects)`
computes unconditional choice probabilities and stable log probabilities. An
optional `draw_weights(nnew,ndraws)` allows posterior-weighted prediction for
known individuals using the same draw matrix. Weights are normalized per
row. For example, use the posterior from past choices and repeat the person's
posterior row for all their future choice sets. `own_effects(i,j,k)` is the
integrated derivative of alternative j's probability with respect to its own
covariate k, holding other alternatives and the supplied draw weights fixed.
It equals the weighted mean of P_j*(1-P_j)*beta_k. `effects=.false.` omits
this array. Unavailable alternatives have zero probabilities and effects and
negative-infinite log probabilities. Cross-alternative derivatives are not
currently returned.

## Limitations

Optimization is local with a user-supplied starting vector; variance
components may approach the boundary, and identification is not guaranteed.
No parameter standard errors, integration-error estimates, adaptive draw
selection or automatic multistart search are included. Check sensitivity
by refitting with more draws and different shifts. Simulation uses shared
common draws rather than individual-specific scrambled sequences. Posterior
weights are conditional on the finite integration grid. The fit is limited
to 2,048 parameters because it uses a dense inverse-Hessian approximation.
The group-by-draw posterior is limited to 100 million entries. No new external
numerical libraries are required.

## Verification

Regenerate the fixture with `python tools/generate_mixed_logit_reference.py`.
The independent vectorized NumPy/SciPy reference uses scrambled Halton draws,
logsumexp and SciPy BFGS optimization. It checks gradients against central
finite differences and includes four ordinary-logit comparisons with
statsmodels 0.14.6 ConditionalLogit. The Fortran suite includes 24 evaluation
cases and five likelihood fits (including estimation of all five parameters
for a full two-coefficient covariance factor), arbitrary group labels,
unsorted panels, availability restrictions, extreme utilities, signed
lognormal coefficients, posterior prediction, own marginal effects, fixed
parameters, draw/observation-order invariance, reproducibility and invalid
inputs. A total of 9,500 scalar numerical comparisons passed. Maximum scaled
errors (scaled by max(1,abs(reference))) were 1.767586e-12 for evaluation and
9.278484e-10 for the fit tests. The new example estimates a random quality
coefficient and a fixed price coefficient using 600 simulated choice sets
for 100 people, and compares population and posterior-weighted predictions.

`python tools/verify_mixed_logit_gfortran.py --all --regressions` compiles the
library, runs the new tests and example, compiles the test/example sources,
and runs selected earlier regression suites. All 238 library units and 659
test/example sources compiled or were reused, with six earlier runtime suites
passing (conditional logit/Poisson, conditional multinomial logit, multinomial
logit, nested logit, latent-class logit and Gaussian mixture). Verification
used GNU Fortran 14.2 with runtime checks; FPM was unavailable. The previously
omitted `mnlogit_reference.dat` was temporarily restored from an older archive
for regression testing and is not included in the reduced-size ZIP. The
linker reported a pre-existing executable-stack warning.

## Recommended next development

Translate `KernelSmoother` and `PolySmoother` from
`statsmodels.sandbox.nonparametric.smoothers`, extending the existing kernel
regression implementation with pointwise variance estimates, confidence
intervals, weighted polynomial smoothing and custom kernels. A generalized
local-polynomial estimator with stable scaled polynomial bases would be a
useful extension beyond the existing local-constant and local-linear fits.
