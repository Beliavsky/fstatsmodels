# v0.373.0 — weighted regularization for positive-response GLMs

Upstream translation of frequency and variance weighting in
`statsmodels.genmod.generalized_linear_model.GLM.fit_regularized`, with
reference to installed statsmodels 0.14.6. No supplementary statistical
extension is introduced.

## API

`glm_power_fit_regularized` accepts two new optional trailing arguments,
`freq_weights` and `var_weights`, each an observation-length real(dp) vector.
Omitted weights are one. All previous positional arguments remain unchanged.
Gamma supports log, inverse (inverse_power) and identity; inverse Gaussian
also supports inverse_squared; Tweedie supports log with variance power
strictly between one and two. Offset and log-link exposure remain supported.

```fortran
fit = glm_power_fit_regularized(y,x,'gamma',link='log', &
    add_intercept=.true.,alpha_vector=[0.0_dp,0.04_dp,0.08_dp], &
    l1_wt=0.8_dp,freq_weights=freq,var_weights=prec,refit=.true.)
```

Weights must be finite, frequencies nonnegative with at least one positive
entry, variance weights strictly positive; numerical bounds are shared with
ordinary power GLMs. Zero-frequency observations contribute zero to the
objective, gradient and information, but all rows must satisfy the model's
response and predictor domain. Underdetermined penalized designs remain
allowed. The fitted result stores supplied weights and the effective sample
size. Fractional effective residual df are supported. Refit covariance is
conditional on selection and the requested fixed dispersion, as in the
existing Fortran API; it is not adjusted for variable selection. Pearson
scale is a separate diagnostic and is undefined for nonpositive residual df.
Unweighted callers retain the existing default penalty, dispersion, and
selection convention (zero coefficients with no L1 penalty are retained).

## Criterion and weighted inference

For frequency weights f, variance weights v, variance power p, and fixed
scale phi, minimize

    sum(f_i * v_i * unit_deviance(y_i,mu_i))/(2*n*phi)
      + sum(alpha_j*(l1_wt*abs(beta_j)+(1-l1_wt)*beta_j**2/2)).

The denominator n is the **physical** row count, not the sum of frequencies,
matching upstream regularization. Replicating integer-weighted rows requires
multiplying alpha by n/sum(f) to preserve the penalized solution. Weighted
score and Fisher curvature are evaluated analytically, using the same
positive-domain line search and stable half-deviance as before. Non-log
automatic starts use a weighted scaled regression. Selected refits omit the
penalty and use the inverse selected expected information at fixed scale.

Weighted Pearson chi-square is sum(f*v*(y-mu)**2/mu**p); fitted observation
variance is phi*mu**p/v. Gamma likelihood uses the shape v/phi with stable
saturated constants; inverse Gaussian uses the corresponding precision
normalizer. Frequency-weighted BIC uses log(sum(f)); refit df is sum(f)-m
for m selected coefficients. Tweedie continues to use quasi-likelihood and
reports NaN for exact llf, AIC and BIC. Marginal-effect aggregation remains
unweighted. The implementation preserves existing fixed-scale semantics;
Python's regularized result wrapper ordinarily estimates scale on refit.
The solver does not guarantee a global minimum for nonconvex links.

## Verification

`python tools/generate_glm_power_weighted_regularized_reference.py` generates
96 datasets across all eight family/link combinations. References use
SciPy split-variable optimization polished by roots of the upstream
weighted score and KKT checks, with 72 direct selected-model statsmodels
GLM refits at fixed scale. For positive-weight Gamma/IG cases using unit
scale and an L1 component, all 28 direct statsmodels regularized fits tried
agree within 4e-6. The generator retains physical n in the objective even
when dropping zero-frequency rows from the reference model.

`python tools/verify_glm_power_robust_gfortran.py` builds the entire library
and runs the weighted regularization and prior GLM suites and examples.
GNU Fortran 14.2 checked compilation of all 252 source units passed. The new
suite passed 96 reference datasets with supplied and automatic starts, 80
integer-frequency replication checks (including unit weights), 82,650
numerical comparisons, and maximum element-scaled discrepancy 1.45723e-8.
Additional checks cover zero/fractional frequencies, missing optional weights,
scalar penalties, invalid weights, underdetermined ridge, and nonpositive
residual df. All twelve previous GLM regression programs and the three
GLM examples in the verification script passed. FPM, optimized builds, and the full historical runtime suite
were not tested. Existing executable-stack warning for conditional.o remains.

Next: weighted marginal-effect aggregation and weighted GLM fitting for
other families. Exact Tweedie density, broader links and covariance options
remain separate upstream gaps.
