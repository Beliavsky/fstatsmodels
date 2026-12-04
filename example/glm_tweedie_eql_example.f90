! SPDX-License-Identifier: MIT
program glm_tweedie_eql_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_power_results, glm_tweedie, tweedie_loglike
    implicit none
    real(dp) :: y(8), x(8,1), freq(8)
    type(glm_power_results) :: fit
    y=[1.2_dp,1.0_dp,1.5_dp,1.7_dp,1.3_dp,2.1_dp,1.8_dp,2.2_dp]
    x(:,1)=[-0.6_dp,-0.4_dp,-0.3_dp,-0.1_dp,0.1_dp,0.3_dp,0.5_dp,0.7_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,0.5_dp,2.0_dp,1.0_dp,1.5_dp]
    fit=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,freq_weights=freq,eql=.true.)
    if (fit%status/=0) error stop 'EQL fit failed'
    print *, 'Coefficients:',fit%params
    print *, 'Extended quasi-likelihood:',fit%llf
    print *, 'Exact likelihood at the same fit:', &
        tweedie_loglike(y,fit%fittedvalues,1.5_dp,fit%scale,freq_weights=freq)
    fit=glm_tweedie(y,x,2.5_dp,link='identity',add_intercept=.true.,fixed_scale=0.5_dp)
    if (fit%status/=0) error stop 'Power-variance fit failed'
    print *, 'Variance power 2.5: coefficients, deviance:',fit%params,fit%deviance
end program glm_tweedie_eql_example
