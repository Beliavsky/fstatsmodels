! SPDX-License-Identifier: MIT
program correlation_factor_approximation
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_correlation_factors, only : corr_nearest_factor, cov_nearest_factor_homog, factor_fit_results
    implicit none
    integer, parameter :: dp = real64
    type(factor_fit_results) :: result
    real(dp) :: corr(4,4), cov(4,4), b(4,1), answer(4,1)
    integer :: status
    corr(1,:) = [1.0_dp,0.8_dp,0.2_dp,-0.1_dp]
    corr(2,:) = [0.8_dp,1.0_dp,0.5_dp,0.1_dp]
    corr(3,:) = [0.2_dp,0.5_dp,1.0_dp,0.7_dp]
    corr(4,:) = [-0.1_dp,0.1_dp,0.7_dp,1.0_dp]
    result = corr_nearest_factor(corr,rank=2)
    if (result%status == 1) error stop 'Correlation factor fit failed'
    print '(a,es14.6)', 'Correlation factor objective: ', result%objective
    print '(a,i0)', 'SPG iterations: ',result%iterations
    cov = 2.0_dp*corr
    result = cov_nearest_factor_homog(cov,rank=2)
    if (result%status /= 0) error stop 'Covariance fit failed'
    b(:,1) = [1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    answer = result%factor%solve(b,status)
    if (status /= 0) error stop 'Factorized solve failed'
    print '(a,es14.6)', 'Covariance log determinant: ',result%factor%logdet()
    print '(a,4f12.5)', 'Covariance solve: ',answer(:,1)
end program correlation_factor_approximation
