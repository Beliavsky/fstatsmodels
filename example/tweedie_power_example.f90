! SPDX-License-Identifier: MIT
program tweedie_power_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_tweedie_fit_power, tweedie_power_fit_result, &
        estimate_tweedie_power, tweedie_power_result
    implicit none
    integer, parameter :: dp=real64, n=200
    real(dp) :: x(n,1), y(n), mu(n)
    integer :: i
    type(tweedie_power_result) :: est
    type(tweedie_power_fit_result) :: fit
    ! Deterministic positive-response example with log-mean varying by x.
    ! Balanced +/- residuals give conditional mean mu and variance proportional
    ! to mu**1.5, with modest dispersion.
    do i=1,n/2
        x(2*i-1:2*i,1)=-1.5_dp+3.0_dp*real(i-1,dp)/real(n/2-1,dp)
    end do
    mu=exp(0.2_dp+0.7_dp*x(:,1))
    y=mu
    do i=1,n/2
        y(2*i-1)=mu(2*i-1)+0.3_dp*mu(2*i-1)**0.75_dp
        y(2*i)=mu(2*i)-0.3_dp*mu(2*i)**0.75_dp
    end do
    est=estimate_tweedie_power(y,mu,n-2)
    if (est%status/=0) error stop est%message
    print *, 'Fixed-mean estimated power:',est%power
    fit=glm_tweedie_fit_power(y,x,add_intercept=.true.)
    if (fit%status/=0) error stop fit%message
    print *, 'Alternating GLM power:',fit%power
    print *, 'Coefficients:',fit%fit%params
    print *, 'Pearson dispersion:',fit%fit%scale
end program tweedie_power_example
