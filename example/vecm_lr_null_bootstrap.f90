program vecm_lr_null_bootstrap
    !! Bootstrap critical values from a restricted (null) cointegration-space VECM.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=210, k=3
    real(dp) :: y(n,k), h(3,2), t,z,shock
    type(vecm_results) :: fit
    type(vecm_lr_bootstrap_results) :: test
    integer :: i

    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        shock=.36_dp*sin(.31_dp*t*t)+.20_dp*cos(1.17_dp*t)
        z=.5_dp*z+.23_dp*sin(.61_dp*t)
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.025_dp+shock
        y(i,2)=.8_dp*y(i,1)+z
        y(i,3)=y(i,3)+.02_dp+.18_dp*cos(.83_dp*t*t)
    end do

    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='co')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'VECM fit failed'
    end if
    ! Null: all cointegrating relations lie in the span of series 1 and 2.
    h=reshape([1.0_dp,0.0_dp,0.0_dp, 0.0_dp,1.0_dp,0.0_dp], [3,2])
    test=fit%lr_coint_space_bootstrap(h,replications=100,significance=.05_dp,seed=2026)
    if (test%status/=0) then
        print *,trim(test%message)
        error stop 'Restricted LR bootstrap failed'
    end if
    print '(a,f12.6)', 'Observed LR statistic: ',test%observed%statistic
    print '(a,f12.6)', 'Asymptotic chi-square p-value: ',test%observed%pvalue
    print '(a,f12.6)', 'Restricted bootstrap p-value: ',test%pvalue
    print '(a,f12.6)', 'Bootstrap 95 percent critical value: ',test%critical_value
    print '(a,3f12.6)', 'Critical values (90/95/99 pct): ',test%critical_values
    print '(a,i0,a,i0)', 'Successful simulations: ',test%successful,' / ',test%replications
end program vecm_lr_null_bootstrap
