! Fit a stationary ARMA(1,1) by Gaussian maximum likelihood and forecast.
program arma_exact
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arima_mle, arima_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: y(200), shock(200)
    real(dp), allocatable :: pred(:), bounds(:,:)
    type(arima_results) :: fit
    integer :: i

    do i=1,size(y)
        shock(i)=sin(real(i*i,dp)*2.178_dp)+0.3_dp*cos(real(i*i,dp)*0.911_dp)
    end do
    y(1)=0.4_dp+shock(1)
    do i=2,size(y)
        y(i)=0.4_dp+0.53_dp*(y(i-1)-0.4_dp)+shock(i)+0.24_dp*shock(i-1)
    end do

    fit=arima_mle(y,p=1,d=0,q=1,include_intercept=.true.)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'ARMA exact MLE failed'
    end if
    print '(a,3f12.6)', 'mean, AR, MA: ', fit%params
    print '(a,f12.6)', 'innovation variance: ', fit%sigma2
    print '(a,f12.6)', 'exact Gaussian loglik: ', fit%llf
    if (fit%inference_available) print '(a,3f12.6)', 'standard errors: ', fit%bse

    pred=fit%forecast(5)
    bounds=fit%forecast_interval(5,alpha=0.05_dp)
    print '(a)', 'forecast   lower 95%   upper 95%'
    do i=1,5
        print '(3f12.6)', pred(i), bounds(i,1), bounds(i,2)
    end do
end program arma_exact
