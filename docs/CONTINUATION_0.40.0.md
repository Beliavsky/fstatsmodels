# v0.40.0 — Zero-inflated count distributions, diagnostics, and IC comparison

This release continues the attached v0.39.0 statsmodels-to-Fortran translation
without modifying existing regression, time-series, or optimizer APIs. Both
alternative FPM packages contain identical new ZIP/ZINB-2 functionality:

- Count probability tables `fit%predict_prob(x, max_count, ...)`;
- Rowwise `fit%pmf(counts,x,...)` and `fit%logpmf(counts,x,...)`;
- Inclusive CDF `fit%cdf(counts,x,...)`;
- Descriptive diagnostics `fit%diagnose(y,uniforms=..., ...)`;
- `compare_count_models(poisson=...,nb2=...,zip=...,zinb=...)` using AIC/BIC
  differences and normalized Akaike/BIC weights.

These names are Fortran APIs added to the port, not literal Python statsmodels
method names. The count distributions are consistent with statsmodels 0.14.6's
`ZeroInflatedPoisson` and `ZeroInflatedNegativeBinomialP(p=2)` using **logit**
inflation.

## Prediction API

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: zero_inflated_negative_binomial_fit, &
    zero_inflated_results

type(zero_inflated_results) :: fit
real(real64), allocatable :: p(:,:),pmf(:),logp(:),cdf(:)
! y is real64, x is the count model design, z includes the inflation intercept.
fit=zero_inflated_negative_binomial_fit(y,x,exog_infl=z)
if (fit%status/=0) error stop 'ZINB fit failed'
p=fit%predict_prob(xnew,10,new_exog_infl=znew)
! p(i,j+1)=Pr(Y_i=j), j=0,...,10; the tail beyond 10 is omitted.
pmf=fit%pmf([0,2,5],xnew,new_exog_infl=znew)
logp=fit%logpmf([0,2,5],xnew,new_exog_infl=znew)
cdf=fit%cdf([0,2,5],xnew,new_exog_infl=znew)
```

`counts` in `pmf`, `logpmf`, and `cdf` must be a *default-integer vector* of
length `size(xnew,1)`; use `int(y)` if the original count observations are
real64 integers. Negative count arguments have PMF 0, log-PMF negative infinity,
and CDF 0. `max_count>=0` is required for the probability table. Table columns
are 1-indexed: column 1 is probability of zero, column 2 is probability of 1.
For small cutoffs the table may sum to substantially **less** than one, since
it does not include the probability of outcomes exceeding `max_count`.

The optional `new_exog_infl`, `offset`, and `exposure` have the same meaning
and shape restrictions as for v0.39.0 predictions. If a nondefault inflation
design was used in fitting, pass its new-data counterpart. Exposure must be
strictly positive. Counts/parameters for each row are paired; `pmf` is not a
Cartesian product between counts and observations.

For Poisson, the underlying log-PMF uses `y*log(mu)-mu-log_gamma(y+1)`. For NB2,
letting `r=1/alpha` and `L=log(1+alpha*mu)`, it uses

`logGamma(y+r)-logGamma(r)-logGamma(y+1) + y*(log(alpha)+log(mu)-L) - r*L`.

The unconditional mixture adds `pi` to the **zero count only**, with weight
`1-pi` for the underlying count PMF. Log arithmetic avoids underflow from
recursing upward from `P(Y=0)`: for example, a Poisson mean of 1000 has a
representable positive probability at count 1000 although its probability
at zero underflows to zero. CDF computation uses SciFort's regularized
incomplete gamma (Poisson) and beta (NB2) functions, rather than truncating
an enumerated probability table:

- `F_Poisson(k;mu)=Q(k+1,mu)`;
- `F_NB2(k;mu,alpha)=I_{1/(1+alpha*mu)}(1/alpha,k+1)`;
- `F_zero_inflated(k)=pi+(1-pi)*F_count(k)`, for `k>=0`.

## Count diagnostics

```fortran
use statsmodels, only: zero_inflated_diagnostics

type(zero_inflated_diagnostics) :: d
! The fit retains in-sample component means, including any training offsets.
d=fit%diagnose(y,uniforms=u)
if (d%status/=0) error stop 'Diagnostics failed'
print *, d%pearson_chi2,d%observed_zero_rate,d%expected_zero_rate
print *, d%quantile_resid
! New-data evaluation: pass xnew and applicable inflation design / offsets:
d=fit%diagnose(ynew,uniforms=unew,new_exog=xnew,new_exog_infl=znew)
```

`diagnose` returns:

| Member | Definition |
|---|---|
| `pearson_resid(i)` | `(y(i)-E[Y_i])/sqrt(Var[Y_i])`, using mixture variance |
| `pearson_chi2` | Sum of squared Pearson residuals |
| `logpmf(i)` | Log predicted probability of observed count `y(i)` |
| `mean_log_score` | Average rowwise log probability, larger is better |
| `prob_zero(i)` | Predicted unconditional zero probability |
| `observed_zero_rate` | Sample fraction with `y=0` |
| `expected_zero_rate` | Average predicted zero probability |
| `zero_count_z` | Observed minus expected zero count divided by `sqrt(sum(p0_i*(1-p0_i)))` |
| `pit_lower/upper(i)` | `[Pr(Y<y_i), Pr(Y<=y_i)]` |
| `quantile_resid(i)` | `Phi^{-1}(pit_lower(i)+uniforms(i)*Pr(Y=y_i))` |

`quantile_resid` is allocated **only if** `uniforms(n)` is supplied. The caller
must supply independent U(0,1) draws strictly between 0 and 1; the library
does not silently advance Fortran's random-number state. This also permits
fully deterministic regression testing. Endpoints are clipped to the nearest
representable interior probabilities when rounding would create 0 or 1. In
sample, `mean_log_score*nobs` equals the fitted log likelihood (up to floating
point error) if `y` and the stored predictions belong to the same training fit.

The zero-count z score is a **descriptive calibration statistic**, **not** an
asymptotically pivotal test statistic after fitting the model: the effect of
parameter estimation is not accounted for, so it must not be assigned an
ordinary standard normal p-value. Pearson chi-square is similarly descriptive
for these mixture estimators.

## Compare fitted count models

```fortran
use statsmodels, only: glm_poisson, negative_binomial_fit, &
    compare_count_models, count_model_comparison_results

type(count_model_comparison_results) :: rank
pois=glm_poisson(y,x)
nb=negative_binomial_fit(y,x)
rank=compare_count_models(poisson=pois,nb2=nb,zip=zip,zinb=zinb)
if (rank%status==0) then
    print *, rank%names
    print *, rank%aic,rank%bic
    print *, rank%delta_aic,rank%akaike_weight
endif
```

The function accepts any **2–4** of the optional named Poisson, NB2, ZIP,
and ZINB2 results. It rejects unsuccessful fits, wrong result-model types,
nonfinite likelihood/IC fields, and unequal sample lengths. It returns
`llf`, `aic`, `bic`, `delta_aic`, `delta_bic`, `akaike_weight`, `bic_weight`,
`nobs`, `nmodels`, `names`, `status`, and `message`.

**Important:** it cannot determine whether the supplied fits used the same
*observed outcomes*, offsets/exposures, likelihood conventions, or observation
weights. The caller must check that the fitted sample and response likelihood
are comparable. AIC/BIC weights are *relative*, not posterior probabilities.
Do not use ordinary chi-square likelihood-ratio p-values to compare ZIP to
Poisson or ZINB to NB2: the zero-inflation boundary is nonregular and the
inflation-component parameters may be unidentified under the null.

On the reproducible v0.39.0 ZINB fixture (n=240; separate ZIP and ZINB
inflation regressors), the example gives:

| Model | AIC | BIC |
|---|---:|---:|
| Poisson | 910.4513 | 920.8932 |
| NB2 | 691.8546 | 705.7771 |
| ZIP | 720.1293 | 737.5325 |
| ZINB2 | 684.1007 | 704.9845 |

These values characterize only the illustrative seeded sample, not a general
ranking of count models.

## Verification and files

New source: `src/count_compare.f90`; extended source:
`src/zero_inflated.f90`; modified umbrella:
`src/statsmodels.f90`; updated `test/test_zero_inflated.f90` and
`example/zero_inflated_models.f90`. `tools/reference_count_distributions.py`
reproduces ZIP/ZINB count-probability values from Python statsmodels 0.14.6
and SciPy for comparison. Python is **not required** to compile or run the
Fortran tests; its outputs are frozen as reference numbers.

The new tests cover probability-table columns, rowwise PMF/log-PMF, CDF,
negative count arguments, PIT identity, log-likelihood identity, randomized
quantile residuals, zero-rate calibration, invalid jitter, new-data diagnostics,
AIC/BIC weight normalization, comparison errors, and a mean-1000 numerical
underflow stress test. Both source trees use GNU Fortran verification scripts
under `tools/verify_gfortran.sh` if FPM is not installed.

Limitations inherited from v0.39.0 remain: logit inflation only; NB2 with
`p=2` only; no probability predictions for noninteger response values; no
cluster-robust covariance or automatic calibrated inference for zero-inflation
selection; no optimization guarantee of a unique global solution. The
comparison function is for descriptive likelihood-based model selection, not
out-of-sample validation. All new Fortran code is independently written; SciPy
and statsmodels are used as numeric specifications and reference implementations.
