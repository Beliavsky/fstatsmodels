! SPDX-License-Identifier: MIT
program glm_robust_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_results, glm_binomial, glm_poisson
    implicit none
    real(dp) :: x(12,1), y(12,2), counts(12), freq(12), exposure(12)
    integer :: firm(12), year(12), i
    type(glm_results) :: fit
    x(:,1)=[(real(i-6,dp)/6.0_dp,i=1,12)]
    y(:,1)=[2.0_dp,3.0_dp,2.0_dp,5.0_dp,6.0_dp,4.0_dp,5.0_dp,7.0_dp,6.0_dp,5.0_dp,8.0_dp,7.0_dp]
    y(:,2)=10.0_dp-y(:,1)
    freq=[1.0_dp,2.0_dp,1.0_dp,0.0_dp,3.0_dp,2.0_dp,1.0_dp,2.0_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp]
    fit=glm_binomial(y,x,add_intercept=.true.,freq_weights=freq,cov_type='HC0')
    if (fit%status/=0) error stop 'grouped binomial HC0 fit failed'
    print *, 'Binomial coefficients:',fit%params
    print *, 'HC0 standard errors:',fit%bse
    counts=[1.0_dp,2.0_dp,1.0_dp,3.0_dp,4.0_dp,6.0_dp,2.0_dp,3.0_dp,4.0_dp,3.0_dp,6.0_dp,5.0_dp]
    exposure=[(1.0_dp+0.1_dp*real(i,dp),i=1,12)]
    firm=[(1+mod(i-1,4),i=1,12)]
    year=[(2020+(i-1)/4,i=1,12)]
    fit=glm_poisson(counts,x,add_intercept=.true.,freq_weights=freq,exposure=exposure, &
        cov_type='HAC',hac_lags=2)
    if (fit%status/=0) error stop 'weighted Poisson HAC fit failed'
    print *, 'HAC standard errors:',fit%bse
    fit=glm_poisson(counts,x,add_intercept=.true.,freq_weights=freq,exposure=exposure, &
        cov_type='cluster',groups=firm,groups2=year)
    if (fit%status/=0) error stop 'weighted Poisson two-way cluster fit failed'
    print *, 'Two-way cluster covariance:',fit%cov_params
end program glm_robust_example
