! SPDX-License-Identifier: MIT
program arma_process_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_acovf, arma_acf
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: theoretical_cov(:),theoretical_corr(:)
    real(dp), parameter :: ar(2)=[1.0_dp,-0.6_dp]
    real(dp), parameter :: ma(2)=[1.0_dp,0.4_dp]
    integer :: status,k
    theoretical_cov=arma_acovf(ar,ma,nobs=8,sigma2=2.0_dp,status=status)
    if (status/=0) error stop 'ARMA covariance calculation failed'
    theoretical_corr=arma_acf(ar,ma,lags=8,status=status)
    if (status/=0) error stop 'ARMA correlation calculation failed'
    print '(a)', 'lag         ACOVF            ACF'
    do k=1,size(theoretical_cov)
        print '(i2,2f17.9)',k-1,theoretical_cov(k),theoretical_corr(k)
    end do
end program arma_process_example
