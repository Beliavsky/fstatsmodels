! SPDX-License-Identifier: MIT
program glm_links_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_power_results, glm_mean_marginal_effects_results
    implicit none
    real(dp) :: x(8,1), y(8)
    type(glm_power_results) :: fit
    type(glm_mean_marginal_effects_results) :: margins
    integer :: i
    x(:,1)=[(real(i,dp)/8.0_dp,i=1,8)]
    y=[0.8_dp,0.7_dp,0.9_dp,1.1_dp,0.85_dp,0.95_dp,1.2_dp,0.9_dp]
    fit=glm_gamma(y,x,link='inverse',add_intercept=.true.)
    if (fit%status/=0) error stop 'Gamma fit failed'
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'Marginal effects failed'
    print *, 'Gamma inverse coefficients:',fit%params
    print *, 'Average marginal effects:',margins%margeff
    fit=glm_inverse_gaussian(y,x,add_intercept=.true.)
    if (fit%status/=0) error stop 'Inverse Gaussian fit failed'
    print *, 'IG inverse-squared coefficients:',fit%params
end program glm_links_example
