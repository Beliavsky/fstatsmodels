program vecm_lr_bootstrap
    !! Standalone demonstration of v0.15.0 cointegration restrictions and IRF bands.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_irf_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=220, k=3
    real(dp) :: y(n,k), h(3,2), t,shock,cointegrating_noise
    type(vecm_results) :: fit
    type(vecm_lr_results) :: lr
    type(vecm_irf_bootstrap_results) :: boot
    integer :: i
    y=0.0_dp
    cointegrating_noise=0.0_dp
    do i=1,n
        t=real(i,dp)
        shock=.33_dp*sin(.41_dp*t*t)+.25_dp*cos(1.13_dp*t)
        cointegrating_noise=.50_dp*cointegrating_noise+.20_dp*cos(.67_dp*t*t)
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.035_dp+shock
        y(i,2)=.70_dp*y(i,1)+cointegrating_noise
        y(i,3)=y(i,3)+.020_dp+.24_dp*sin(.91_dp*t)
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='co')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'VECM estimation failed'
    end if
    ! H spans the first two variables; tests excluding the third from beta.
    h=reshape([1.0_dp,0.0_dp,0.0_dp, 0.0_dp,1.0_dp,0.0_dp],[3,2])
    lr=fit%lr_coint_space(h)
    if (lr%status/=0) then
        print *, trim(lr%message)
        error stop 'Cointegration LR failed'
    end if
    print '(a,f12.6,a,i0,a,f10.6)', 'Cointegration LR: ',lr%statistic, &
        '  df=',lr%df,'  p=',lr%pvalue

    boot=fit%irf_bootstrap(periods=6,replications=200,alpha=0.05_dp,seed=2026)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'VECM IRF bootstrap failed'
    end if
    print '(a,i0,a,i0)', 'Successful refits: ',boot%successful,' / ',boot%replications
    print '(a,3f11.5)', 'Variable 2 response to variable 1 shock, horizon 3: ', &
        boot%lower(2,1,4),boot%point(2,1,4),boot%upper(2,1,4)
end program vecm_lr_bootstrap
