program demo
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, acf, autoreg_fit, autoreg_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(12,1), y(12)
    real(dp), allocatable :: rho(:), forecasts(:)
    type(regression_results) :: fit
    type(autoreg_results) :: ar
    integer :: i

    do i=1,size(y)
        x(i,1)=real(i,dp)
        y(i)=2.0_dp+0.7_dp*x(i,1)+0.12_dp*sin(1.7_dp*x(i,1))
    end do
    fit=ols(y,x,add_intercept=.true.,cov_type='HC3')
    if (fit%status/=0) error stop 'OLS fit failed'
    print '(a,2f14.7)', 'OLS HC3 intercept and slope: ',fit%params
    print '(a,2f14.7)', 'OLS HC3 standard errors:    ',fit%bse
    print '(a,f12.7)',  'R-squared:                 ',fit%rsquared
    rho=acf(y,3)
    print '(a,4f11.6)', 'Autocorrelations 0:3: ',rho
    ar=autoreg_fit(y,1)
    if (ar%status/=0) error stop 'AutoReg fit failed'
    forecasts=ar%forecast(3)
    print '(a,3f12.6)', 'AR(1) next 3 forecasts: ',forecasts
end program demo
