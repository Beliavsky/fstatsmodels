! SPDX-License-Identifier: MIT
program spectral_independence_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: spectral_independence_test, spectral_independence_results, lmd_success
    use statsmodels_tsa, only: tsa_test=>spectral_independence_test
    implicit none
    real(dp) :: x(200,1), rho
    integer :: i
    type(spectral_independence_results) :: fit, approx, check
    ! Alternating magnitudes with almost zero lag-one sample autocorrelation.
    do i=1,size(x,1)
        x(i,1)=real(1+mod(i-1,2),dp)*merge(1.0_dp,-1.0_dp,mod(i-1,4)<2)
    end do
    rho=dot_product(x(:199,1),x(2:,1))/sum(x(:,1)**2)
    fit=spectral_independence_test(x,max_lag=1,nperm=199,seed=12345)
    approx=spectral_independence_test(x,max_lag=1,nperm=199,seed=12345,method='projection',nfreq=64)
    check=tsa_test(x,max_lag=1,nperm=199,seed=12345)
    if (fit%status/=lmd_success.or.approx%status/=lmd_success.or.check%status/=lmd_success) error stop 'fit failed'
    if (fit%pvalue/=check%pvalue.or.fit%statistic/=check%statistic) error stop 'umbrella mismatch'
    print '(a,f10.6)', 'Lag-one autocorrelation: ',rho
    print '(a,f10.6,a,f8.4)', 'Exact statistic: ',fit%statistic,', permutation p-value: ',fit%pvalue
    print '(a,f10.6,a,f8.4)', 'Projection statistic: ',approx%statistic,', permutation p-value: ',approx%pvalue
end program spectral_independence_example
