! SPDX-License-Identifier: MIT
! Compile with optimization for a representative nonrobust OLS speed comparison.
program rolling_incremental_benchmark
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_rolling, only : rolling_results, rolling_ols_fit, rolling_wls_fit
    implicit none
    integer, parameter :: dp=real64, n=3000,k=5,win=200
    real(dp) :: y(n),x(n,k),w(n),t0,t1,t2,err,z
    type(rolling_results) :: slow,fast
    integer :: i
    do i=1,n
        z=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(0.053_dp*z)
        x(i,3)=cos(0.072_dp*z)
        x(i,4)=cos(0.13_dp*z)+0.002_dp*z
        x(i,5)=sin(0.17_dp*z)+0.05_dp*x(i,4)
        y(i)=0.5_dp+1.2_dp*x(i,2)-0.8_dp*x(i,3)+0.6_dp*x(i,4) &
            -0.2_dp*x(i,5)+0.1_dp*cos(z*0.32_dp)
        w(i)=0.5_dp+real(mod(13*i,23),dp)*0.07_dp
    end do
    call cpu_time(t0)
    slow=rolling_ols_fit(y,x,window=win,method='refit')
    call cpu_time(t1)
    fast=rolling_ols_fit(y,x,window=win,method='incremental')
    call cpu_time(t2)
    if (slow%status/=0 .or. fast%status/=0) error stop 'fit failed'
    err=maxval(abs(slow%params(win:n,:)-fast%params(win:n,:)))
    if (err>1.0e-8_dp) error stop 'incremental OLS coefficients differ'
    print '(a,f9.4,a,f9.4,a,f8.2,a,es12.3)', 'OLS refit ',t1-t0, &
        ' s, incremental ',t2-t1,' s; speedup ',(t1-t0)/max(1.e-9_dp,t2-t1),'x; max diff ',err
    print '(a,i0,a,i0)', 'OLS resets ',fast%n_resets,', SVD fallbacks ',fast%n_fallback
    call cpu_time(t0)
    slow=rolling_wls_fit(y,x,w,window=win,method='refit',cov_type='HC0')
    call cpu_time(t1)
    fast=rolling_wls_fit(y,x,w,window=win,method='incremental',cov_type='HC0')
    call cpu_time(t2)
    if (slow%status/=0 .or. fast%status/=0) error stop 'WLS fit failed'
    err=maxval(abs(slow%params(win:n,:)-fast%params(win:n,:)))
    if (err>1.0e-8_dp) error stop 'incremental WLS coefficients differ'
    print '(a,f9.4,a,f9.4,a,f8.2,a,es12.3)', 'WLS HC0 refit ',t1-t0, &
        ' s, incremental ',t2-t1,' s; speedup ',(t1-t0)/max(1.e-9_dp,t2-t1),'x; max diff ',err
end program rolling_incremental_benchmark
