! SPDX-License-Identifier: MIT
program theta_forecast
    !! Theta forecasting with optional seasonal decomposition.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : theta_fit, theta_results, theta_components
    implicit none
    integer, parameter :: dp=real64,n=72
    real(dp) :: y(n),t
    type(theta_results) :: fit
    type(theta_components) :: components
    integer :: i
    do i=1,n
        t=real(i-1,dp)
        y(i)=30.0_dp+0.12_dp*t+0.7_dp*sin(0.45_dp*t)
        select case(mod(i-1,4))
        case(0)
            y(i)=y(i)+2.2_dp
        case(1)
            y(i)=y(i)-0.6_dp
        case(2)
            y(i)=y(i)-1.9_dp
        case(3)
            y(i)=y(i)+0.3_dp
        end select
    end do
    fit=theta_fit(y,period=4,method='additive',use_test=.true.)
    if (fit%status/=0) error stop 'Theta fitting failed'
    components=fit%forecast_components(4)
    print *, 'Theta slope=',fit%b0,', SES alpha=',fit%alpha
    print *, 'Theta seasonal adjustment=',fit%deseasonalized
    print *, 'Trend contribution=',components%trend
    print *, 'Theta=2 next 4 forecasts=',fit%forecast(4)
    print *, 'Theta=4 next 4 forecasts=',fit%forecast(4,theta=4.0_dp)
end program theta_forecast
