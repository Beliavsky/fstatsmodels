! SPDX-License-Identifier: MIT
program example_stl_forecast
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : stl_forecast_fit, stl_forecast_results, stl_forecast_components
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=180,season_period=12
    real(dp) :: y(n)
    real(dp), allocatable :: forecast(:)
    integer :: i
    type(stl_forecast_results) :: fit
    type(stl_forecast_components) :: parts

    do i=1,n
        y(i)=10.0_dp+0.1_dp*real(i,dp)+2.0_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/12.0_dp) &
             +0.4_dp*cos(4.0_dp*acos(-1.0_dp)*real(i,dp)/12.0_dp) &
             +0.2_dp*sin(0.11_dp*real(i,dp))
    end do
    fit=stl_forecast_fit(y,season_period,model='autoreg',lags=2,seasonal=9)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'STLForecast example fit failed'
    end if
    parts=fit%forecast_components(24)
    forecast=fit%forecast(24)
    if (size(forecast)/=24) error stop 'STLForecast incorrect forecast extent'
    if (maxval(abs(forecast-(parts%nonseasonal+parts%seasonal)))>1.0e-12_dp) &
        error stop 'STLForecast component reconstruction failed'
    print '(a,3f12.5)', 'STLForecast (mean, base, season) at h=1: ', &
        forecast(1),parts%nonseasonal(1),parts%seasonal(1)

    ! Compose forecasts produced by any other nonseasonal Fortran model.
    fit=stl_forecast_fit(y,season_period,model='external')
    if (fit%status/=0) error stop 'STL-only initialization failed'
    forecast=fit%reseasonalize([(fit%adjusted(n)+0.1_dp*real(i,dp),i=1,24)])
    if (size(forecast)/=24) error stop 'External forecasting interface failed'
    print '(a,f12.5)', 'STLForecast external backend forecast h=24: ',forecast(24)
end program example_stl_forecast
