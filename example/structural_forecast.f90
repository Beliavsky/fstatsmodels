! SPDX-License-Identifier: MIT
program structural_forecast
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : unobserved_components_fit, unobserved_components_results, uc_forecast_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: observations(60)
    integer :: i
    type(unobserved_components_results) :: fit
    type(uc_forecast_results) :: fc
    do i=1,size(observations)
        observations(i)=14.0_dp+0.15_dp*real(i,dp)+1.7_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/4.0_dp) &
            +0.15_dp*cos(0.4_dp*real(i,dp))
    end do
    fit=unobserved_components_fit(observations,model='local linear trend', &
        seasonal_periods=4,stochastic_seasonal=.true.,max_iter=500)
    if (fit%status/=0.and.fit%status/=2) error stop 'Structural model did not fit'
    fc=fit%forecast(8)
    if (fc%status/=0) error stop 'Structural model forecast failed'
    print '(a,f16.5)', 'Structural model log likelihood: ',fit%llf
    print '(a,8f9.3)', 'Eight-step forecasts: ',fc%mean
    print '(a,8f9.3)', 'Eight-step standard errors: ',fc%stderr
end program structural_forecast
