program arima_stationarity
    !! Demonstrate ADF automatic lag selection and conditional ARIMA forecasts.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : adfuller, stationarity_results, arima_results, arima_css
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 160
    real(dp) :: y(n), innovation(n), u
    integer, allocatable :: seed(:)
    real(dp), allocatable :: future(:)
    integer :: i, j, nseed
    type(stationarity_results) :: adf
    type(arima_results) :: fit

    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed=20261112
    call random_seed(put=seed)
    do i=1,n
        innovation(i)=0.0_dp
        do j=1,12
            call random_number(u)
            innovation(i)=innovation(i)+u
        end do
        innovation(i)=innovation(i)-6.0_dp
        y(i)=0.2_dp+innovation(i)
        if (i>1) y(i)=y(i)+0.5_dp*y(i-1)+0.3_dp*innovation(i-1)
    end do
    adf=adfuller(y,maxlag=8,regression='c',autolag='AIC')
    if (adf%status/=0) error stop 'ADF automatic lag selection failed'
    print '(a,i0,a,es13.5)', 'ADF AIC selected lag: ',adf%usedlag,'; statistic: ',adf%statistic

    fit=arima_css(y,p=1,d=0,q=1,include_intercept=.true.)
    if (fit%status/=0) then
        print '(a)', trim(fit%message)
        error stop 'Conditional ARMA fit failed'
    end if
    future=fit%forecast(3)
    print '(a,2f11.6)', 'AR, MA estimates:',fit%ar,fit%ma
    print '(a,3f11.6)', 'Next 3 forecasts:',future
end program arima_stationarity
