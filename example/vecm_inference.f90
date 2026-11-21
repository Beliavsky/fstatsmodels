program vecm_inference
    !! VECM with a trend, exogenous regressors, standard errors and a Wald test.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_results, vecm_wald_results, vecm_fit
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=240, steps=4
    real(dp) :: y(n,2), x(n,1), xc(n,1), xf(steps,1), xcf(steps-1,1)
    real(dp) :: z,t
    real(dp), allocatable :: predictions(:,:), limits(:,:,:)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_wald_results) :: hypothesis

    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        if (i>1) y(i,1)=y(i-1,1)
        y(i,1)=y(i,1)+0.035_dp+0.31_dp*sin(0.39_dp*t*t)+0.27_dp*cos(1.21_dp*t)
        z=0.65_dp*z+0.19_dp*sin(0.71_dp*t*t)+0.31_dp*cos(0.71_dp*t)
        y(i,2)=0.75_dp*y(i,1)+z
        x(i,1)=sin(0.21_dp*t)
        xc(i,1)=cos(0.051_dp*t)
    end do
    do i=1,steps
        t=real(n+i,dp)
        xf(i,1)=sin(0.21_dp*t)
        if (i<steps) xcf(i,1)=cos(0.051_dp*t)
    end do

    fit=vecm_fit(y, k_ar_diff=1, coint_rank=1, deterministic='coli', &
                 exog=x, exog_coint=xc)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'VECM fit failed'
    end if

    hypothesis=fit%wald_alpha(equation=2, restrictions=reshape([1.0_dp],[1,1]))
    if (hypothesis%status/=0) error stop 'Wald test failed'
    predictions=fit%forecast(steps,exog_future=xf,exog_coint_future=xcf)
    limits=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xcf)
    if (size(predictions,1)/=steps) error stop 'Forecast failed'

    print '(a,2f12.6)','Loadings (alpha): ',fit%alpha(:,1)
    print '(a,2f12.6)','Standard errors: ',fit%stderr_alpha(:,1)
    print '(a,2f12.6)','Two-sided p-values: ',fit%pvalues_alpha(:,1)
    print '(a,f12.6)','Joint Wald chi-square: ',hypothesis%statistic
    print '(a,f12.6)','Wald p-value: ',hypothesis%pvalue
    print '(a,2f12.6)','First forecast: ',predictions(1,:)
    print '(a,2f12.6)','95% lower bounds: ',limits(1,:,1)
end program vecm_inference
