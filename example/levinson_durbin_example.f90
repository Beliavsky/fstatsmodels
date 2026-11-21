! SPDX-License-Identifier: MIT
program levinson_durbin_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : levinson_durbin, levinson_durbin_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: sample(12), gamma(5)
    integer :: k
    type(levinson_durbin_results) :: fit

    sample = [0.1_dp,0.4_dp,1.2_dp,0.8_dp,-0.2_dp,0.2_dp,0.7_dp,1.5_dp, &
              1.1_dp,0.6_dp,-0.3_dp,0.0_dp]
    fit = levinson_durbin(sample,nlags=4)
    if (fit%status/=0) error stop 'Levinson-Durbin time series failed'
    print '(a,es13.5)', 'AR(4) innovation variance: ',fit%sigma_v
    print '(a,4f11.5)', 'AR(4) coefficients: ',fit%arcoefs
    print '(a,5f11.5)', 'PACF lag 0..4: ',fit%pacf
    print '(a)', 'Intermediate autoregressive estimates by order:'
    do k = 1,4
        print '(a,i0,a,4f11.5)', '  AR(',k,'): ',fit%phi(1:k,k)
    end do
    gamma = [1.0_dp,0.6_dp,0.36_dp,0.216_dp,0.1296_dp]
    fit = levinson_durbin(gamma,nlags=4,isacov=.true.)
    if (fit%status/=0) error stop 'Levinson-Durbin covariance input failed'
    if (abs(fit%arcoefs(1)-0.6_dp)>1.0e-12_dp) error stop 'AR(1) autocovariance check failed'
    if (maxval(abs(fit%arcoefs(2:4)))>1.0e-12_dp) error stop 'Higher AR coefficients not zero'
    print '(a,es13.5)', 'Theoretical AR(1) innovation variance: ',fit%sigma_v
end program levinson_durbin_example
