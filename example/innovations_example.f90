! SPDX-License-Identifier: MIT
program innovations_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : innovations_algo, innovations_filter, innovations_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: acov(3), x(8)
    real(dp), allocatable :: errors(:)
    type(innovations_results) :: result

    acov = [1.25_dp, 0.5_dp, 0.0_dp] ! MA(1) with coefficient 0.5 and unit innovation variance
    x = [1.0_dp,-0.25_dp,0.5_dp,0.6_dp,-0.4_dp,0.75_dp,-0.1_dp,0.2_dp]
    result = innovations_algo(acov,nobs=size(x))
    if (result%status /= 0) error stop 'innovations_algo failed'
    errors = innovations_filter(x,result%theta)
    print '(a,i0)', 'MA order: ',result%q
    print '(a,*(f9.5,1x))', 'Innovation variances: ',result%sigma2
    print '(a,*(f9.5,1x))', 'Prediction errors: ',errors
end program innovations_example
