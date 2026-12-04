# v0.371.0 — weighted positive-response GLMs (upstream translation)

This release translates the frequency and analytic variance weight semantics of
`statsmodels.genmod.generalized_linear_model.GLM`:
https://www.statsmodels.org/v0.14.6/examples/notebooks/generated/glm_weights.html
It is not a supplementary extension.

## API

The final optional real(dp) vectors `freq_weights` and `var_weights` are
available independently on `glm_gamma`, `glm_inverse_gaussian`,
`glm_gamma_log`, `glm_inverse_gaussian_log`, and `glm_tweedie_log`. All
existing positional arguments are retained. Each omitted weight vector is
interpreted as ones. A supplied frequency must be nonnegative; a supplied
variance weight must be positive. Both must be finite. Fractional frequencies
are supported. Rows with zero frequency are excluded from weighted least
squares, but still need valid responses, designs, offsets and fitted means.
The original physical row count remains `nobs`; `nobs_effective` is the sum
of frequency weights. For fractional weights, **`df_resid` is now real(dp)**,
not integer. Existing callers that pass this component to an integer-only
procedure must explicitly convert it, when the degrees of freedom are integral.
The internal unweighted Tweedie power estimator does so. Positive residual df
and more positive-frequency rows than design columns are required.

```fortran
fit = glm_gamma(y,x,link='log',add_intercept=.true., &
    freq_weights=freq,var_weights=precision)
print *, fit%params,fit%scale,fit%df_resid
```

`freq_weights` and `var_weights` are retained in the result when supplied.
`fitted_variance` is `scale*mu**var_power/var_weights`; ordinary response
residuals remain unweighted. `fit%variance(x, var_weights=precision)` gives
new observation variances with supplied precision; without that keyword it
continues to predict unit-precision variance. Weighted averaging of marginal
effects is not implemented (the existing margins routine uses its unweighted
reference design, but the fitted coefficient covariance reflects the weights).

## Algorithm

For frequency `f`, precision `v`, variance power `p`, mean `mu` and link
`g`, IRLS information weights are `f*v/(mu**p*g'(mu)**2)`. The criterion is
weighted deviance, with each unit deviance multiplied by `f*v`. Dispersion
is `sum(f*v*(y-mu)**2/mu**p)/(sum(f)-k)` for a full-rank k-column design.
Coefficient covariance is dispersion times inverse Fisher information.
Gamma density uses shape `v/scale` and mean `mu`; inverse Gaussian density
uses dispersion `scale/v`. Log likelihood is the frequency-weighted sum of
these densities. BIC uses the effective frequency count. Tweedie remains a
quasi-likelihood fit, with NaN for exact likelihood and information criteria.
The normalized non-log-link engine transforms density likelihood by
`-sum(f)*log(response_scale)`. A weighted log-link convergence check uses the
full scoring increment instead of an absolute unscaled score threshold, so
small uniform precision weights do not cause premature convergence.

The existing positive-domain and full-rank restrictions remain. Individual
nonzero weights are bounded between exp(-80) and exp(80); nonrepresentable
results, ill-conditioned designs or insufficient positive-frequency rows
can still cause fitting failure. Zero precision weights are not accepted.
This release does not add robust covariance, weighted regularization,
weighted marginal-effect aggregation, or weights in other GLM family fitters.

## Verification

`python tools/verify_glm_power_weights_gfortran.py` performs a clean checked
build, runs eleven test programs and the example. Add `--optimized` to build
with optimization. `python tools/generate_glm_power_weights_reference.py`
regenerates the reference fixture using Python statsmodels 0.14.6 and NumPy.
The checked and optimized affected-module builds passed 128 direct Python
reference datasets, 64 integer-frequency row-replication comparisons and
127,064 numerical checks (maximum scaled discrepancy 1.779e-9 in each build).
Tests cover all eight family/link combinations, independent and combined
weights, fractional and zero frequencies, offsets, exposures, supplied and
automatic starts, dispersion, likelihood, covariance and prediction variance.
Two 100,000-row weighted datasets also pass uniform precision rescaling by
1e-20. All ten earlier GLM test programs passed in both builds. GNU Fortran
14.2 was used, reusing unchanged compilation units; FPM was unavailable.
The complete historical runtime suite was not rerun. The preexisting linker
warning for conditional.o remains unchanged.
