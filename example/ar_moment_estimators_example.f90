! SPDX-License-Identifier: MIT
program ar_moment_estimators_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : durbin_levinson_ar_fit, yule_walker_ar_fit, ar_moment_results
    implicit none
    integer :: i, p
    real(dp) :: x(150)
    real(dp), allocatable :: coefficients(:), future(:)
    type(ar_moment_results) :: dl, yw

    x(1:2)=[0.1_dp,0.5_dp]
    do i=3,size(x)
        x(i)=0.8_dp+0.6_dp*x(i-1)-0.25_dp*x(i-2)+sin(2.3_dp*real(i,dp))
    end do
    dl=durbin_levinson_ar_fit(x,ar_order=4)
    yw=yule_walker_ar_fit(x,ar_order=4)
    if (dl%status/=0 .or. yw%status/=0) error stop 'AR moment fit failed'
    print '(a)', 'Durbin-Levinson fits for AR orders 0 through 4:'
    do p=0,4
        coefficients=dl%coefficients_at_order(p)
        print '(a,i0,a,5f12.7)', 'AR(',p,') coefficients: ',coefficients
        print '(a,i0,a,f14.8)', 'AR(',p,') innovation variance: ',dl%variance_path(p)
    end do
    print '(a,4f12.7)', 'Yule-Walker AR(4) coefficients:',yw%ar
    future=dl%forecast(5)
    print '(a,5f12.6)', 'Five conditional forecasts:',future
end program ar_moment_estimators_example
