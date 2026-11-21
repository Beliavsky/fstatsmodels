! SPDX-License-Identifier: MIT
program ardl_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ardl_fit, uecm_fit, ardl_select_order, &
        ardl_results, uecm_results, ardl_order_selection_results, bounds_test_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=150
    real(dp) :: y(n), x(n,2), future(4,2), t
    integer :: i
    type(ardl_results) :: ar
    type(uecm_results) :: ec
    type(ardl_order_selection_results) :: selection
    type(bounds_test_results) :: bounds

    y=0.0_dp
    x=0.0_dp
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(0.21_dp*t)+0.03_dp*cos(t*1.77_dp)
        x(i,2)=cos(0.32_dp*t)+0.07_dp*sin(t*0.92_dp)
        if (i>1) then
            y(i)=0.45_dp*y(i-1)+0.3_dp*x(i,1)-0.12_dp*x(i-1,2) &
                +0.11_dp*sin(1.73_dp*t)
        end if
    end do
    ar=ardl_fit(y,2,x,order=[1,2],trend='c')
    if (ar%status/=0) error stop 'ARDL example fit failed'
    do i=1,4
        t=real(n+i,dp)
        future(i,1)=sin(0.21_dp*t)+0.03_dp*cos(t*1.77_dp)
        future(i,2)=cos(0.32_dp*t)+0.07_dp*sin(t*0.92_dp)
    end do
    print '(a,4f11.6)', 'ARDL four-step forecast: ',ar%forecast(4,exog_future=future)
    selection=ardl_select_order(y,3,x,2,ic='bic')
    if (selection%status/=0) error stop 'ARDL order selection failed'
    print '(a,i0,a,*(i0,1x))', 'BIC selected AR lag ', selection%lags, &
       ', exogenous orders ',selection%order
    ec=uecm_fit(y,2,x,order=[1,2],trend='c')
    if (ec%status/=0) error stop 'UECM example fit failed'
    print '(a,f12.6)', 'UECM adjustment coefficient: ',ec%adjustment
    print '(a,2f12.6)', 'UECM long-run multipliers: ',ec%long_run
    bounds=ec%bounds_test(3)
    if (bounds%status/=0) error stop 'PSS bounds test failed'
    print '(a,f12.6)', 'PSS case-3 F statistic: ', bounds%statistic
    print '(a,2f12.6)', 'PSS lower / upper p-values: ',bounds%p_values
end program ardl_example
