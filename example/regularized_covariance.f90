! SPDX-License-Identifier: MIT
program regularized_covariance_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : regularized_inv_covariance_fit, regularized_inverse_covariance_results
    implicit none
    integer, parameter :: dp = real64
    type(regularized_inverse_covariance_results) :: result
    real(dp) :: x(30,3), t
    integer :: i
    do i = 1,30
        t = real(i,dp)
        x(i,1) = sin(t*0.12_dp)
        x(i,2) = cos(t*0.25_dp)+0.15_dp*x(i,1)
        x(i,3) = 0.25_dp*x(i,1)+0.6_dp*x(i,2)+0.1_dp*sin(t)
    end do
    result = regularized_inv_covariance_fit(x,alpha=0.04_dp)
    if (result%status /= 0) error stop 'Regularized covariance fit failed'
    print '(a)', 'Nodewise regularized approximate inverse covariance:'
    do i = 1,3
        print '(3(f14.7,1x))', result%approx_inv_cov(i,:)
    end do
    print '(a,es12.4)', 'Maximum KKT violation:',result%max_kkt_residual
end program regularized_covariance_example
