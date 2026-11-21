! SPDX-License-Identifier: MIT
program example_correlation_factor
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : corr_nearest_factor, cov_nearest_factor_homog, &
        factor_correlation_results, factored_psd_matrix
    implicit none
    integer, parameter :: dp = real64
    integer :: i, status
    real(dp) :: x(5,2), c(5,5), a(5,5), rhs(5,1), fitted(5,5), v(5,1)
    type(factor_correlation_results) :: corr_fit
    type(factored_psd_matrix) :: cov_fit

    x(:,1) = [0.25_dp,-0.15_dp,0.39_dp,-0.12_dp,0.35_dp]
    x(:,2) = [-0.36_dp,0.23_dp,0.18_dp,0.10_dp,0.05_dp]
    c = matmul(x,transpose(x))
    do i = 1,5
        c(i,i) = 1.0_dp
    end do
    corr_fit = corr_nearest_factor(c,rank=2)
    if (corr_fit%status /= 0) error stop 'Correlation factor optimizer did not converge'
    print *, 'correlation Frobenius error:',sqrt(corr_fit%objective)

    a = matmul(x,transpose(x))
    do i = 1,5
        a(i,i) = a(i,i)+0.7_dp
    end do
    cov_fit = cov_nearest_factor_homog(a,rank=2)
    if (cov_fit%status /= 0) error stop 'Covariance factor approximation failed'
    fitted = cov_fit%to_matrix()
    rhs(:,1) = [1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    v = cov_fit%solve(rhs,status)
    if (status /= 0) error stop 'Low-rank Woodbury solve failed'
    if (maxval(abs(matmul(fitted,v)-rhs)) > 1.0e-10_dp) error stop 'Incorrect solve'
    print *, 'covariance Frobenius error:',cov_fit%frobenius_error
    print *, 'covariance logdet:',cov_fit%logdet(status)
    if (status /= 0) error stop 'Log determinant failed'
end program example_correlation_factor
