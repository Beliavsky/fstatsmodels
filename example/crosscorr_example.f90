! SPDX-License-Identifier: MIT
program crosscorr_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ccovf, ccf, ccf_result, ccf_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(10), y(8)
    real(dp), allocatable :: cov(:), corr(:)
    type(ccf_results) :: result
    integer :: i, status
    x=[(sin(0.35_dp*real(i,dp))+0.1_dp*real(i,dp),i=1,10)]
    y=[(cos(0.25_dp*real(i,dp))+0.2_dp*sin(0.8_dp*real(i,dp)),i=1,8)]
    cov=ccovf(x,y,adjusted=.true.,fft=.true.,status=status)
    if (status/=0) error stop 'cross-covariance failed'
    result=ccf_result(x,y,nlags=5,alpha=0.05_dp,fft=.true.)
    if (result%status/=0) error stop 'cross-correlation failed'
    corr=ccf(x,y,nlags=5,fft=.false.,status=status)
    if (status/=0) error stop 'direct cross-correlation failed'
    if (maxval(abs(corr-result%values))>1.0e-12_dp) error stop 'FFT/direct discrepancy'
    print '(a,*(f10.5,1x))','Cross-covariance:',cov(1:5)
    print '(a,*(f10.5,1x))','Cross-correlation:',result%values
    print '(a,*(f10.5,1x))','95% lower bounds:',result%confint(:,1)
end program crosscorr_example
