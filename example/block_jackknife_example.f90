! SPDX-License-Identifier: MIT
! Example: delete-block jackknife bias correction for the mean and autocovariance.
program block_jackknife_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : block_jackknife, block_jackknife_results, &
        block_jackknife_vector_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(40)
    integer :: i
    type(block_jackknife_results) :: scalar_fit
    type(block_jackknife_vector_results) :: vector_fit

    do i = 1, size(x)
        x(i) = 0.4_dp*real(i,dp) + sin(0.6_dp*real(i,dp))
    end do
    scalar_fit = block_jackknife(x, mean_stat, n_blocks=8)
    vector_fit = block_jackknife(x, mean_and_lag1, n_blocks=8)
    if (scalar_fit%status /= 0 .or. vector_fit%status /= 0) error stop 'Jackknife failed'

    print '(a,es15.7)', 'Bias-corrected mean: ', scalar_fit%theta_jack
    print '(a,es15.7)', 'Mean standard error: ', scalar_fit%se
    print '(a,2es15.7)', 'Mean/lag-one covariance: ', vector_fit%theta_jack
    print '(a,2es15.7)', 'Their standard errors: ', vector_fit%se

contains
    function mean_stat(y) result(v)
        real(dp), intent(in) :: y(:)         !! Observations, length n
        real(dp) :: v                       !! Sample mean
        v = sum(y)/real(size(y),dp)
    end function mean_stat

    function mean_and_lag1(y) result(v)
        real(dp), intent(in) :: y(:)         !! Observations, length n
        real(dp), allocatable :: v(:)       !! Mean and lag-one sample autocovariance
        real(dp) :: m
        integer :: n
        n = size(y)
        m = mean_stat(y)
        allocate(v(2))
        v(1) = m
        v(2) = dot_product(y(2:n)-m,y(1:n-1)-m)/real(n,dp)
    end function mean_and_lag1
end program block_jackknife_example
