program sarimax_diffuse_order
    !! Example: exact diffuse seasonal ARIMA and AIC/BIC/HQIC order selection.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : sarimax_mle, sarimax_results, &
        sarimax_select_order, sarimax_order_selection_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=160
    real(dp) :: y(n),dy(n),e(n),t
    type(sarimax_results) :: fit
    type(sarimax_order_selection_results) :: chosen
    integer :: i

    y=0.0_dp
    dy=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.91_dp*t*t)+0.55_dp*cos(0.357_dp*t*t)+0.23_dp*sin(2.35_dp*t)
        dy(i)=e(i)
        if (i>4) dy(i)=dy(i)+0.70_dp*dy(i-4)
        y(i)=dy(i)
        if (i>4) y(i)=y(i)+y(i-4)
    end do
    fit=sarimax_mle(y,[0,0,0],[1,1,0,4],initialization='diffuse')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'SARIMAX diffuse fit failed'
    end if
    print '(a,*(f12.6,1x))', 'Seasonal AR parameter: ', fit%params
    print '(a,f15.6)', 'Exact diffuse likelihood: ',fit%llf
    print '(a,*(f13.6,1x))','Next four forecasts: ',fit%forecast(4)
    print '(a,*(f13.6,1x))','Forecast variances: ',fit%forecast_variance(4)

    chosen=sarimax_select_order(y,max_order=[0,0,0], &
        max_seasonal_order=[1,1,1,4],ic='bic',initialization='diffuse')
    if (chosen%status/=0) then
        print *,trim(chosen%message)
        error stop 'SARIMAX order selection failed'
    end if
    print '(a,*(i0,1x))', 'Selected (p,d,q): ',chosen%selected_order
    print '(a,*(i0,1x))', 'Selected (P,D,Q,s): ',chosen%selected_seasonal_order
    print '(a,f15.6)', 'Selected-model BIC: ',chosen%criterion_value
end program sarimax_diffuse_order
