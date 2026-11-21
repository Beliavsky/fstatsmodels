! SPDX-License-Identifier: MIT
program rolling_regression_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : rolling_ols_fit, rolling_wls_fit, rolling_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80
    real(dp) :: y(n), x(n,3), w(n), bands(n,2,3), t
    integer :: i
    type(rolling_results) :: linear, weighted, fast
    do i=1,n
        t=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(0.16_dp*t)+0.012_dp*t
        x(i,3)=cos(0.11_dp*t)-0.007_dp*t
        y(i)=0.8_dp+1.5_dp*x(i,2)-0.7_dp*x(i,3) &
            +0.15_dp*sin(1.19_dp*t)+0.06_dp*cos(1.41_dp*t)
        w(i)=0.5_dp+real(mod(i,13),dp)/10.0_dp
    end do
    y(12)=ieee_value(0.0_dp,ieee_quiet_nan)
    linear=rolling_ols_fit(y,x,window=26,min_nobs=12,expanding=.true.,missing='drop')
    if (linear%status/=0) error stop 'RollingOLS fit failed'
    print '(a,3f11.6)', 'Final RollingOLS parameters: ',linear%params(n,:)
    print '(a,i0,a,f10.6)', 'Final RollingOLS observations ',linear%nobs(n), &
        ', R-squared ', linear%rsquared(n)
    fast=rolling_ols_fit(y,x,window=26,min_nobs=12,expanding=.true., &
        missing='drop',method='incremental',reset=17)
    if (fast%status/=0) error stop 'Incremental RollingOLS fit failed'
    if (maxval(abs(fast%params(n,:)-linear%params(n,:)))>1.0e-8_dp) &
        error stop 'Incremental RollingOLS differs from refit'
    print '(a,i0,a,i0)', 'Incremental resets ',fast%n_resets, &
        ', rank-revealing fallbacks ',fast%n_fallback
    weighted=rolling_wls_fit(y,x,w,window=26,min_nobs=12, &
        missing='drop',cov_type='HC0')
    if (weighted%status/=0) error stop 'RollingWLS fit failed'
    bands=weighted%conf_int()
    print '(a,3f11.6)', 'Final RollingWLS parameters: ',weighted%params(n,:)
    print '(a,2f11.6)', 'Final weighted slope 95% CI: ',bands(n,:,2)
    fast=rolling_wls_fit(y,x,w,window=26,min_nobs=12, &
        missing='drop',cov_type='HC0',method='incremental',reset=17)
    if (fast%status/=0) error stop 'Incremental RollingWLS fit failed'
    if (maxval(abs(fast%params(n,:)-weighted%params(n,:)))>1.0e-8_dp) &
        error stop 'Incremental RollingWLS differs from refit'
end program rolling_regression_example
