! SPDX-License-Identifier: MIT
program glm_discrete_scale_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson, glm_results, glm_negative_binomial, glm_negative_binomial_results
    implicit none
    integer :: i
    real(dp) :: x(12,1), y(12)
    type(glm_results) :: fit
    type(glm_negative_binomial_results) :: nb
    x(:,1)=[(real(i,dp)/12.0_dp,i=1,12)]
    y=[1.0_dp,3.0_dp,2.0_dp,1.0_dp,4.0_dp,2.0_dp,5.0_dp,3.0_dp,6.0_dp,2.0_dp,7.0_dp,4.0_dp]
    fit=glm_poisson(y,x,add_intercept=.true.,scale_type='X2')
    if (fit%status/=0) error stop 'Poisson fit failed'
    print *, 'Poisson coefficients, Pearson scale:',fit%params,fit%scale
    nb=glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true.,fixed_scale=0.7_dp,cov_type='HC0')
    if (nb%status/=0) error stop 'NB fit failed'
    print *, 'NB2 coefficients, fixed scale:',nb%params,nb%scale
    print *, 'NB2 robust standard errors:',nb%bse
end program glm_discrete_scale_example
