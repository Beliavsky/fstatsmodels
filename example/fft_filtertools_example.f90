! SPDX-License-Identifier: MIT
program fft_filtertools_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : fftconvolve3, fftconvolveinv
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: signal(6), numerator(2), denominator(3)
    real(dp), allocatable :: filtered(:), recovered(:)
    complex(dp), allocatable :: complex_output(:)
    integer :: status
    signal=[1.0_dp,-0.25_dp,0.6_dp,0.2_dp,1.2_dp,-0.1_dp]
    numerator=[1.0_dp,0.3_dp]
    denominator=[1.0_dp,-0.25_dp,0.08_dp]
    filtered=fftconvolve3(signal,numerator,denominator,mode='same',status=status)
    if (status/=0) error stop 'fftconvolve3 failed'
    recovered=fftconvolveinv(signal,denominator,mode='valid',status=status)
    if (status/=0) error stop 'fftconvolveinv failed'
    complex_output=fftconvolve3(cmplx(signal,0.1_dp*signal,kind=dp), &
        in2=cmplx(numerator,0.0_dp,kind=dp),mode='full',status=status)
    if (status/=0) error stop 'complex fftconvolve3 failed'
    print '(a,*(f10.5))','frequency-domain ARMA filter: ',filtered
    print '(a,*(f10.5))','inverse-filtered sample: ',recovered
    print '(a,2f10.5)','complex output first (re,im): ', &
        real(complex_output(1),dp),aimag(complex_output(1))
end program fft_filtertools_example
