! SPDX-License-Identifier: MIT
program glm_poisson_links_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson, glm_results, binary_marginal_effects_results
    implicit none
    real(dp) :: x(8,1),y(8),fw(8)
    type(glm_results) :: fit
    type(binary_marginal_effects_results) :: margins
    x(:,1)=[-1.0_dp,-0.8_dp,-0.5_dp,-0.1_dp,0.1_dp,0.5_dp,0.8_dp,1.0_dp]
    y=[2.0_dp,3.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp,4.0_dp,5.0_dp]
    fw=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp]
    fit=glm_poisson(y,x,add_intercept=.true.,link='identity',freq_weights=fw,cov_type='HC0')
    if (fit%status/=0) error stop 'Identity-link fit failed'
    print *, 'Identity coefficients:',fit%params
    print *, 'Robust standard errors:',fit%bse
    fit=glm_poisson(y,x,add_intercept=.true.,link='sqrt')
    if (fit%status/=0) error stop 'Square-root-link fit failed'
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'Margins failed'
    print *, 'Square-root coefficients:',fit%params
    print *, 'Average marginal effects:',margins%margeff
end program glm_poisson_links_example
