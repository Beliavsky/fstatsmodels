! SPDX-License-Identifier: MIT
program glm_weighted_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_results, glm_binomial, glm_poisson
    implicit none
    real(dp) :: x(6,1), y(6,2), counts(6), freq(6), precision(6), exposure(6)
    type(glm_results) :: fit
    x(:,1)=[-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp]
    y(:,1)=[2.0_dp,3.0_dp,2.0_dp,5.0_dp,6.0_dp,8.0_dp]
    y(:,2)=[8.0_dp,7.0_dp,5.0_dp,5.0_dp,4.0_dp,2.0_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,0.0_dp,3.0_dp,2.0_dp]
    precision=[1.0_dp,1.5_dp,1.0_dp,0.8_dp,1.0_dp,2.0_dp]
    fit=glm_binomial(y,x,add_intercept=.true.,freq_weights=freq,var_weights=precision)
    if (fit%status/=0) error stop 'grouped binomial fit failed'
    print *, 'Grouped binomial coefficients:',fit%params
    counts=[1.0_dp,2.0_dp,1.0_dp,3.0_dp,4.0_dp,6.0_dp]
    exposure=[1.0_dp,1.2_dp,0.9_dp,1.4_dp,1.5_dp,2.0_dp]
    fit=glm_poisson(counts,x,add_intercept=.true.,freq_weights=freq,exposure=exposure)
    if (fit%status/=0) error stop 'weighted Poisson fit failed'
    print *, 'Poisson coefficients:',fit%params
    print *, 'Poisson means:',fit%predict(x,exposure=exposure)
end program glm_weighted_example
