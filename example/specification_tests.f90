! SPDX-License-Identifier: MIT
program specification_tests
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : regression_results, specification_test_results, ols, &
        linear_harvey_collier, linear_rainbow, spec_white_fit
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80
    real(dp) :: y(n),x(n,3),t
    integer :: i
    type(regression_results) :: fit
    type(specification_test_results) :: hc,rb,w

    do i=1,n
        t=6.0_dp*real(i-1,dp)/real(n-1,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(t)+0.06_dp*t
        x(i,3)=cos(1.31_dp*t)
        y(i)=1.0_dp+0.8_dp*x(i,2)-0.2_dp*x(i,3) + &
            0.05_dp*sin(9.0_dp*t)+0.08_dp*cos(11.0_dp*t)
    end do
    fit=ols(y,x)
    if (fit%status/=0) error stop 'OLS fit failed'
    hc=linear_harvey_collier(fit)
    rb=linear_rainbow(fit,frac=0.60_dp)
    w=spec_white_fit(fit)
    if (hc%status/=0) error stop 'Harvey-Collier test failed'
    if (rb%status/=0) error stop 'Rainbow test failed'
    if (w%status/=0) error stop 'White two-moment test failed'
    print '(a,f13.6,a,es12.4)', 'Harvey-Collier t = ',hc%statistic,', p = ',hc%pvalue
    print '(a,f13.6,a,es12.4)', 'Rainbow F        = ',rb%statistic,', p = ',rb%pvalue
    print '(a,f13.6,a,es12.4,a,i0)', 'White chi-square = ',w%statistic, &
        ', p = ',w%pvalue,', df = ',w%df
end program specification_tests
