! SPDX-License-Identifier: MIT
program kernel_covariance_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : kernel_covariance, kernel_covariance_model, kernel_covariance_result
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: observations(6,2), time(6)
    integer :: group(6), i
    type(kernel_covariance_model) :: fit
    type(kernel_covariance_result) :: cov

    ! Two independent realizations of a centered bivariate process.
    time = [0.0_dp,1.0_dp,2.0_dp,0.2_dp,1.1_dp,1.8_dp]
    group = [1,1,1,2,2,2]
    observations(:,1) = [1.0_dp,0.8_dp,0.2_dp,-1.1_dp,-0.9_dp,-0.3_dp]
    observations(:,2) = [0.2_dp,0.5_dp,0.9_dp,-0.3_dp,-0.6_dp,-1.0_dp]
    fit = kernel_covariance(observations,time,group,bw_factor=1.5_dp)
    if (fit%status /= 0) error stop fit%message
    cov = fit%evaluate(0.5_dp,1.5_dp)
    if (cov%status /= 0) error stop cov%message
    print *, 'Bandwidth:',fit%bandwidth
    print *, 'Estimated cross-location covariance:'
    do i = 1,fit%nvars
        print '(2f12.6)',cov%covariance(i,:)
    end do
    print *, 'Effective groups:',cov%effective_groups
end program kernel_covariance_example
