! SPDX-License-Identifier: MIT
program ss_exponential_smoothing_forecast
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ss_exponential_smoothing_fit, &
        ss_exponential_smoothing_results, ss_es_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer :: j
    real(dp) :: y(36),seasonal(4)
    type(ss_exponential_smoothing_results) :: fit
    type(ss_es_forecast_results) :: fc
    seasonal=[0.4_dp,-0.2_dp,-0.1_dp,-0.1_dp]
    do j=1,size(y)
        y(j)=20.0_dp+0.4_dp*real(j,dp)+seasonal(mod(j-1,4)+1) &
            +0.3_dp*sin(real(j,dp))
    end do
    fit=ss_exponential_smoothing_fit(y,trend=.true.,seasonal_periods=4, &
        smoothing_level=0.3_dp,smoothing_trend=0.05_dp,smoothing_seasonal=0.1_dp, &
        initialization_method='known',initial_level=20.0_dp,initial_trend=0.4_dp, &
        initial_seasonal=seasonal(4:1:-1),optimized=.false.)
    if (fit%status/=0) error stop 'State-space exponential smoothing failed'
    fc=fit%forecast(8)
    if (fc%status/=0) error stop 'State-space exponential smoothing forecast failed'
    print *, 'Fitted state-space exponential smoother:',fit%llf,' sigma2:',fit%sigma2
    print *, '8-step forecast mean:',fc%mean
    print *, '8-step 95% interval lower:',fc%lower
    print *, '8-step 95% interval upper:',fc%upper
end program ss_exponential_smoothing_forecast
