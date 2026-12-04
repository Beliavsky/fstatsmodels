program glm_mean_margins_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gamma_log, glm_power_results, &
        glm_mean_marginal_effects, glm_mean_marginal_effects_results
    implicit none
    integer, parameter :: n=80
    real(dp) :: x(n,2),y(n),exposure(n),t
    integer :: i
    type(glm_power_results) :: fit
    type(glm_mean_marginal_effects_results) :: margins
    do i=1,n
        t=real(i,dp)
        x(i,:)=[1.0_dp,t/n]
        exposure(i)=1.0_dp+0.1_dp*cos(t)
        y(i)=exp(0.5_dp+0.8_dp*x(i,2))*exposure(i)*(1.0_dp+0.15_dp*sin(t))
    end do
    fit=glm_gamma_log(y,x,exposure=exposure)
    if (fit%status/=0) error stop trim(fit%message)
    margins=fit%get_margeff()
    if (margins%status/=0) error stop trim(margins%message)
    print '(a,f12.6)', 'Average marginal effect: ',margins%margeff(1)
    print '(a,f12.6)', 'Delta-method SE:         ',margins%margeff_se(1)
    margins=fit%get_margeff(method='eydx')
    if (margins%status/=0) error stop trim(margins%message)
    print '(a,f12.6)', 'Log-mean semi-elasticity:',margins%margeff(1)
    ! Coefficients obtained elsewhere, using Gamma's reciprocal link.
    margins=glm_mean_marginal_effects([2.0_dp,-0.4_dp],x,'inverse')
    if (margins%status/=0) error stop trim(margins%message)
    print '(a,f12.6)', 'Reciprocal-link effect:  ',margins%margeff(1)
end program
