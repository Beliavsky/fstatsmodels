! SPDX-License-Identifier: MIT
program correlation_psd_repair
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : corr_nearest, cov_nearest, corr_clipped, &
        cov_ridge_regularize, correlation_repair_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: badcorr(3,3), badcov(3,3)
    type(correlation_repair_results) :: repaired
    integer :: j

    badcorr(1,:) = [1.0_dp,0.95_dp,0.8_dp]
    badcorr(2,:) = [0.95_dp,1.0_dp,-0.5_dp]
    badcorr(3,:) = [0.8_dp,-0.5_dp,1.0_dp]
    repaired = corr_nearest(badcorr,threshold=1.0e-8_dp)
    if (repaired%status /= 0 .and. repaired%status /= 2) error stop 'Nearest correlation repair failed'
    if (repaired%status == 2) print *, 'Nearest iteration limit reached (check diagnostic eigenvalues)'
    print '(a,es12.4)', 'Nearest correlation minimum eigenvalue: ',repaired%min_eigenvalue
    do j = 1,3
        print '(3f12.7)',repaired%matrix(j,:)
    end do
    repaired = corr_clipped(badcorr,threshold=1.0e-8_dp)
    if (repaired%status /= 0) error stop 'Clipped correlation repair failed'
    print '(a,es12.4)', 'Clipped correlation minimum eigenvalue: ',repaired%min_eigenvalue

    badcov = badcorr
    badcov(2,:) = 2.0_dp*badcov(2,:)
    badcov(:,2) = 2.0_dp*badcov(:,2)
    repaired = cov_nearest(badcov,method='clipped',threshold=1.0e-8_dp)
    if (repaired%status /= 0) error stop 'Nearest covariance failed'
    if (maxval(abs([repaired%matrix(1,1),repaired%matrix(2,2),repaired%matrix(3,3)] &
        -[1.0_dp,4.0_dp,1.0_dp]))>1.0e-10_dp) error stop 'Covariance variances changed'
    print '(a,es12.4)', 'Repaired covariance minimum eigenvalue: ',repaired%min_eigenvalue
    repaired = cov_ridge_regularize(badcov,eigenvalue_floor=1.0e-6_dp)
    if (repaired%status /= 0) error stop 'Ridge covariance repair failed'
    print '(a,es12.4)', 'Ridge diagonal shift: ',repaired%ridge_added
end program correlation_psd_repair
