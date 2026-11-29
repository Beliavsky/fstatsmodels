! SPDX-License-Identifier: MIT
program arma_fft_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_fft_spectrum, arma_fft_acovf, arma_fft_filter, &
        arma_spectrum_results, arma_fft_covariance_results, arma_fft_filter_results, arma_fft_success
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: ar(2)=[1.0_dp,-0.5_dp], ma(2)=[1.0_dp,0.4_dp]
    real(dp), parameter :: innovations(6)=[1.0_dp,0.0_dp,-1.0_dp,2.0_dp,0.5_dp,0.0_dp]
    type(arma_spectrum_results) :: sp
    type(arma_fft_covariance_results) :: cv
    type(arma_fft_filter_results) :: filtered
    integer :: j
    sp=arma_fft_spectrum(ar,ma,nfft=128,sigma2=2.0_dp)
    if (sp%status/=arma_fft_success) error stop 'Spectrum failed'
    print '(a,f12.6)', 'Spectral density at frequency zero: ',sp%spectral_density(1)
    cv=arma_fft_acovf(ar,ma,6,sigma2=2.0_dp)
    if (cv%status/=arma_fft_success) error stop 'Autocovariance integration failed'
    print '(a,i0,a,es12.4)', 'FFT length ',cv%nfft,', grid-change error ',cv%estimated_error
    print '(a)', ' Lag   Covariance   Correlation'
    do j=1,size(cv%acovf)
        print '(i4,2f13.6)',j-1,cv%acovf(j),cv%acf(j)
    end do
    filtered=arma_fft_filter(innovations,ar,ma)
    if (filtered%status/=arma_fft_success) error stop 'Filtering failed'
    print '(a,*(f10.4))', 'Causal output: ',filtered%values
end program arma_fft_example
