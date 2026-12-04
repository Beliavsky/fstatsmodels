! SPDX-License-Identifier: MIT
program glm_binomial_domain_links_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_binomial
    implicit none
    real(dp) :: x(8,1), y(8,2), freq(8)
    type(glm_results) :: fit
    x(:,1)=[-1.5_dp,-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp]
    y(:,1)=[2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,8.0_dp,7.0_dp,9.0_dp]
    y(:,2)=10.0_dp-y(:,1)
    freq=[1.0_dp,2.0_dp,1.0_dp,2.0_dp,1.0_dp,3.0_dp,1.0_dp,2.0_dp]
    fit=glm_binomial(y,x,add_intercept=.true.,link='identity',freq_weights=freq,cov_type='HC0')
    if (fit%status/=0) error stop fit%message
    print *, 'Identity-link coefficients:',fit%params
    print *, 'Robust standard errors:',fit%bse
    print *, 'Predictions:',fit%predict(x)
end program glm_binomial_domain_links_example
