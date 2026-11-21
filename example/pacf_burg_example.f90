! SPDX-License-Identifier: MIT
program pacf_burg_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : pacf_burg_result, pacf_burg_results, pacf_burg
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(100)
    real(dp), allocatable :: rho(:), variances(:)
    type(pacf_burg_results) :: fit
    integer :: i, status
    x(1)=0.25_dp
    do i=2,size(x)
        x(i)=0.65_dp*x(i-1)+sin(real(i,dp)*2.7_dp)
    end do
    fit=pacf_burg_result(x,nlags=8)
    if (fit%status/=0) error stop trim(fit%message)
    rho=pacf_burg(x,nlags=8,sigma2=variances,status=status)
    if (status/=0) error stop 'pacf_burg failed'
    print '(a)', 'Lag     Burg PACF         Innovation variance'
    do i=0,8
        print '(i3,2(2x,es18.9))',i,rho(lbound(rho,1)+i),variances(lbound(variances,1)+i)
    end do
    if (abs(rho(lbound(rho,1)+1)-fit%pacf(1))>1.0e-14_dp) error stop 'inconsistent interfaces'
end program pacf_burg_example
