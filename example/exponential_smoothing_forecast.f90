! SPDX-License-Identifier: MIT
program exponential_smoothing_forecast
    !! Demonstrate classic Holt-Winters and ETS innovations models.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : holt_winters_fit, holt_winters_results, ets_fit, ets_results
    implicit none
    integer, parameter :: dp=real64, n=64
    real(dp) :: y(n), t
    type(holt_winters_results) :: hw
    type(ets_results) :: ets
    integer :: i
    do i=1,n
        t=real(i-1,dp)
        y(i)=27.0_dp+0.21_dp*t+0.25_dp*sin(0.59_dp*t)+0.06_dp*cos(0.21_dp*t)
        select case(mod(i-1,4))
        case(0)
            y(i)=y(i)+1.8_dp
        case(1)
            y(i)=y(i)-0.4_dp
        case(2)
            y(i)=y(i)-1.2_dp
        case(3)
            y(i)=y(i)+0.3_dp
        end select
    end do
    hw=holt_winters_fit(y,trend='add',seasonal='add',seasonal_periods=4, &
        initialization_method='heuristic',max_iter=2500)
    ets=ets_fit(y,error='mul',trend='add',seasonal='mul',seasonal_periods=4, &
        initialization_method='heuristic',max_iter=2500)
    if (hw%status==1.or.ets%status==1) error stop 'Smoothing model could not be fitted'
    print *, 'Holt-Winters: status=',hw%status,', SSE=',hw%sse
    print *, '  smoothing alpha/beta/gamma: ',hw%smoothing_level,hw%smoothing_trend,hw%smoothing_seasonal
    print *, '  next 4 forecasts: ',hw%forecast(4)
    print *, 'ETS: status=',ets%status,', log likelihood=',ets%llf
    print *, '  smoothing alpha/beta/gamma: ',ets%smoothing_level,ets%smoothing_trend,ets%smoothing_seasonal
    print *, '  next 4 forecasts: ',ets%forecast(4)
end program exponential_smoothing_forecast
