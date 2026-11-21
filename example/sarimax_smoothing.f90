! SPDX-License-Identifier: MIT
program sarimax_smoothing_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : sarimax_mle, sarimax_results, sarimax_smooth, &
        sarimax_smoothing_results, sarimax_diagnostics, sarimax_diagnostic_results
    implicit none
    integer, parameter :: dp=real64, n=160
    real(dp) :: y(n), e(n), t
    type(sarimax_results) :: model
    type(sarimax_smoothing_results) :: smoother
    type(sarimax_diagnostic_results) :: tests
    integer :: i

    do i=1,n
        t=real(i,dp)
        e(i)=sin(0.71_dp*t*t)+0.35_dp*cos(0.17_dp*t*t)+0.15_dp*sin(1.37_dp*t)
    end do
    y=0.0_dp
    y(1)=e(1)
    do i=2,n
        y(i)=e(i)+0.48_dp*y(i-1)+0.30_dp*e(i-1)
    end do
    model=sarimax_mle(y,[1,0,1],[0,0,0,0],include_intercept=.false.)
    if (model%status/=0) then
        print '(a)',trim(model%message)
        error stop 'SARIMAX fit failed'
    end if
    smoother=sarimax_smooth(model)
    if (smoother%status/=0) then
        print '(a)',trim(smoother%message)
        error stop 'SARIMAX smoothing failed'
    end if
    tests=sarimax_diagnostics(model,lags=10,arch_lags=5)
    if (tests%status/=0) then
        print '(a)',trim(tests%message)
        error stop 'SARIMAX diagnostics failed'
    end if
    print '(a,2f12.6)','AR, MA coefficients: ',model%ar(1),model%ma(1)
    print '(a,3f12.6)','Last standardized forecast errors: ', &
        smoother%standardized_errors(n-2:n)
    print '(a,3f12.6)','Last smoothed MA shocks: ',smoother%smoothed_shock(n-2:n)
    print '(a,f12.6,a,f12.6)','Ljung-Box: Q=',tests%ljung_box_statistic, &
        ' p=',tests%ljung_box_pvalue
    print '(a,f12.6,a,f12.6)','ARCH LM: ',tests%arch_lm_statistic, &
        ' p=',tests%arch_lm_pvalue
    print '(a,f12.6,a,f12.6)','Jarque-Bera: ',tests%jarque_bera_statistic, &
        ' p=',tests%jarque_bera_pvalue
end program sarimax_smoothing_example
