! SPDX-License-Identifier: MIT
program pacf_ols_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : pacf_ols, pacf_ols_result, pacf_ols_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: series(20), k
    real(dp), allocatable :: efficient_pacf(:)
    type(pacf_ols_results) :: common
    integer :: j, status

    do j=1,size(series)
        k=real(j,dp)
        series(j)=sin(0.7_dp*k)+0.15_dp*cos(1.8_dp*k)+0.04_dp*k
    end do
    efficient_pacf = pacf_ols(series,nlags=5,efficient=.true.,status=status)
    if (status /= 0) error stop 'Efficient PACF OLS failed'
    common = pacf_ols_result(series,nlags=5,efficient=.false.,adjusted=.true.)
    if (common%status /= 0) error stop 'Common-sample PACF OLS failed'
    print '(a)', 'lag    efficient PACF    common-sample adjusted PACF'
    do j=0,5
        print '(i3,2(3x,f14.8))', j,efficient_pacf(lbound(efficient_pacf,1)+j),common%pacf(j)
    end do
end program pacf_ols_example
