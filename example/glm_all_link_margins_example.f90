! SPDX-License-Identifier: MIT
program glm_all_link_margins_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_binomial, glm_results, glm_negative_binomial, &
        glm_negative_binomial_results, glm_mean_marginal_effects_results
    implicit none
    type(glm_results) :: bin
    type(glm_negative_binomial_results) :: nb
    type(glm_mean_marginal_effects_results) :: margins
    real(dp) :: x(40,2), y(40), eta(40)
    integer :: i
    do i=1,40
        x(i,:)=[real(i,dp)/40.0_dp,real(mod(i,2),dp)]
    end do
    eta=-0.8_dp+0.2_dp*x(:,1)-0.1_dp*x(:,2)
    y=1.0_dp-exp(eta)+0.01_dp*sin(real([(i,i=1,40)],dp))
    bin=glm_binomial(y,x,add_intercept=.true.,link='logc')
    if (bin%status/=0) error stop 'binomial fit failed'
    margins=bin%get_margeff(at='overall',method='dydx',dummy=.true.)
    if (margins%status/=0) error stop 'binomial margins failed'
    print *, 'Log-complement binomial marginal effects:',margins%margeff
    print *, 'Standard errors:',margins%margeff_se
    eta=1.5_dp+0.2_dp*x(:,1)+0.1_dp*x(:,2)
    y=eta**2+0.05_dp*cos(real([(i,i=1,40)],dp))
    nb=glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true.,link='power',link_power=0.5_dp)
    if (nb%status/=0) error stop 'NB2 fit failed'
    margins=nb%get_margeff(at='mean',method='eydx',dummy=.true.)
    if (margins%status/=0) error stop 'NB2 margins failed'
    print *, 'Power-link NB2 semi-elasticities:',margins%margeff
    print *, 'Standard errors:',margins%margeff_se
end program
