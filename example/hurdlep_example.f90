! SPDX-License-Identifier: MIT
program hurdle_p_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: hurdle_negative_binomial_p_fit, hurdle_results
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer, parameter :: dp=real64,n=1800
    integer :: i,rng
    real(dp) :: x(n,2),z(n,1),off(n),theta(5)
    real(dp), allocatable :: y(:)
    logical :: valid
    type(hurdle_results) :: fit
    ! NB1 hurdle with distinct designs: the gate must not contain a constant
    ! when both its coefficients and NB1 dispersion are estimated.
    x(:,1)=1.0_dp
    do i=1,n
        x(i,2)=2.0_dp*sin(real(i,dp)*0.71_dp)
    end do
    z(:,1)=x(:,2)
    off=0.0_dp
    theta=[0.8_dp,log(1.7_dp),0.75_dp,0.35_dp,log(1.15_dp)]
    rng=24801
    call count_simulate_model(theta,x,z,off,'hnb1',.true.,rng,y,valid,pzero=1)
    if (.not.valid) error stop 'Simulation failed'
    fit=hurdle_negative_binomial_p_fit(y,x,exog_zero=z,p=1,zero_dist='negbin',pzero=1)
    if (fit%status/=0) error stop fit%message
    print '(a,2i4)', 'Count and zero variance powers: ',fit%p,fit%pzero
    print '(a,*(f12.6))', 'Coefficients: ',fit%params
    print '(a,*(f12.6))', 'Std. errors:  ',fit%bse
    print '(a,f14.6)', 'Log likelihood: ',fit%llf
    print '(a,2f12.6)', 'Observed and predicted mean: ',sum(y)/n,sum(fit%fittedvalues)/n
end program hurdle_p_example
