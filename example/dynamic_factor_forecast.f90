! SPDX-License-Identifier: MIT
program dynamic_factor_forecast_example
    !! Multivariate dynamic-factor filtering and forecasting through the public API.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : dynamic_factor_fit, dynamic_factor_results, &
        dynamic_factor_forecast_results
    implicit none
    integer, parameter :: dp=real64, nobs=80, series=3, steps=6
    real(dp) :: y(nobs,series),x(nobs,1),future_x(steps,1)
    real(dp) :: loadings(series,1),factor_ar(1,1,1),beta(series,1),factor
    integer :: t
    type(dynamic_factor_results) :: fit
    type(dynamic_factor_forecast_results) :: fc

    loadings(:,1)=[0.85_dp,-0.55_dp,0.38_dp]
    beta(:,1)=[0.26_dp,-0.15_dp,0.11_dp]
    factor_ar(1,1,1)=0.58_dp
    factor=0.0_dp
    do t=1,nobs
        factor=0.58_dp*factor+0.6_dp*sin(real(t,dp)*1.8_dp)
        x(t,1)=cos(0.11_dp*real(t,dp))
        y(t,:)=loadings(:,1)*factor+beta(:,1)*x(t,1)+ &
            [0.22_dp*sin(0.31_dp*real(t,dp)), &
             0.32_dp*cos(0.48_dp*real(t,dp)), &
             0.17_dp*cos(0.67_dp*real(t,dp))]
    end do
    do t=1,steps
        future_x(t,1)=cos(0.11_dp*real(nobs+t,dp))
    end do
    ! Keep the factor dynamics and regression fixed; estimate noise variances.
    fit=dynamic_factor_fit(y,1,1,loadings=loadings,factor_ar=factor_ar, &
        exog=x,beta=beta,error_cov_type='diagonal',max_iter=700)
    if (fit%status/=0) then
        print '(a)',trim(fit%message)
        error stop 'Dynamic factor model failed'
    end if
    fc=fit%forecast(steps,exog_future=future_x)
    if (fc%status/=0) error stop 'Dynamic factor forecast failed'
    print '(a,f12.4)', 'Multivariate dynamic factor log likelihood: ',fit%llf
    print '(a,3(1x,f10.5))','Estimated observation variances:', &
        [(fit%error_cov(t,t),t=1,series)]
    print '(a)', 'Horizon  Series 1    Series 2    Series 3'
    do t=1,steps
        print '(i4,3(3x,f9.4))',t,fc%mean(t,:)
    end do
    print '(a,3(1x,f10.5))', 'First-step forecast variances:',fc%variance(1,:)
end program dynamic_factor_forecast_example
