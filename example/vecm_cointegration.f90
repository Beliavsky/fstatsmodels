program vecm_cointegration
    !! Estimate a rank-one VECM on a synthetic cointegrated bivariate series.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: johansen_results, coint_rank_results, vecm_results, &
        coint_johansen, select_coint_rank, vecm_fit
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: y(n,2), spread, t
    real(dp), allocatable :: forecast(:,:), bounds(:,:,:), responses(:,:,:)
    integer :: i
    type(johansen_results) :: joh
    type(coint_rank_results) :: rank
    type(vecm_results) :: fit

    y=0.0_dp
    spread=0.0_dp
    do i=1,n
        t=real(i,dp)
        if (i>1) y(i,1)=y(i-1,1)
        y(i,1)=y(i,1)+0.035_dp+0.31_dp*sin(0.39_dp*t*t)+0.27_dp*cos(1.21_dp*t)
        spread=0.65_dp*spread+0.19_dp*sin(0.71_dp*t*t)+0.31_dp*cos(0.71_dp*t)
        y(i,2)=0.75_dp*y(i,1)+spread
    end do

    joh=coint_johansen(y,det_order=0,k_ar_diff=1)
    if (joh%status/=0) then
        print *, trim(joh%message)
        error stop 'Estimation failed'
    end if
    rank=select_coint_rank(y,det_order=0,k_ar_diff=1,method='trace')
    if (rank%status/=0) then
        print *, trim(rank%message)
        error stop 'Estimation failed'
    end if
    print '(a,2f12.6)','Johansen trace statistics: ',joh%trace_stat
    print '(a,i0)','Estimated cointegration rank: ',rank%rank

    ! For this known synthetic DGP, explicitly fit the rank-one model.
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='co')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Estimation failed'
    end if
    forecast=fit%forecast(5)
    bounds=fit%forecast_interval(5)
    responses=fit%irf(5,orth=.true.)
    print '(a,2f12.6)','Error-correction coefficients: ',fit%alpha(:,1)
    print '(a,2f12.6)','Cointegration vector: ',fit%beta(:,1)
    print '(a,2f12.6)','One-step predicted levels: ',forecast(1,:)
    print '(a,2f12.6)','95% lower prediction limits: ',bounds(1,:,1)
    print '(a,2f12.6)','Orthogonalized impulse responses at impact: ',responses(:,1,1)
end program vecm_cointegration
