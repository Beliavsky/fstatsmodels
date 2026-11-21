! SPDX-License-Identifier: MIT
program structural_cycles_forecast
    !! Two new UnobservedComponents families: rotating cycles and Fourier seasons.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : unobserved_components_fit, &
        unobserved_components_results, uc_forecast_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp) :: observations(112),t
    integer :: i
    type(unobserved_components_results) :: fit
    type(uc_forecast_results) :: fc

    do i=1,size(observations)
        t=real(i-1,dp)
        observations(i)=19.0_dp+0.06_dp*t+1.7_dp*sin(2.0_dp*pi*t/7.0_dp) &
            +0.9_dp*cos(4.0_dp*pi*t/7.0_dp)+0.8_dp*cos(0.4_dp*t)
    end do
    fit=unobserved_components_fit(observations,model='local level', &
        frequency_seasonal_periods=7,frequency_seasonal_harmonics=2, &
        stochastic_frequency_seasonal=.true.,cycle=.true., &
        stochastic_cycle=.true.,damped_cycle=.true., &
        sigma2_irregular=0.45_dp,sigma2_level=0.12_dp, &
        sigma2_frequency_seasonal=0.06_dp,sigma2_cycle=0.05_dp, &
        cycle_frequency=0.4_dp,cycle_damping=0.93_dp,optimized=.false.)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Structural example fit failed'
    end if
    fc=fit%forecast(6)
    if (fc%status/=0) error stop 'Structural example forecast failed'
    print '(a,f15.6)', 'Fourier/cycle structural log likelihood:',fit%llf
    print '(a,2i4)', 'Fourier period and harmonics:',fit%freq_seasonal_periods,fit%freq_seasonal_harmonics
    print '(a,f11.6)', 'Cycle angular frequency:',fit%cycle_frequency
    print '(a,6f11.4)', 'Six-step predictions: ',fc%mean
    print '(a,6f11.4)', 'Six-step standard errors: ',fc%stderr
    print '(a,6f11.4)', '95% interval lower bounds: ',fc%lower
    print '(a,6f11.4)', '95% interval upper bounds: ',fc%upper
end program structural_cycles_forecast
