! SPDX-License-Identifier: MIT
program multivariate_cov_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : covariance_test_results, test_cov_oneway, &
        test_cov_spherical, test_cov_diagonal, test_cov_blockdiagonal, test_cov
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: group_cov(3,3,2), ref_cov(3,3)
    type(covariance_test_results) :: b, s, d, bd, known

    group_cov(:,:,1)=reshape([ &
        1.0_dp,0.2_dp,0.1_dp, &
        0.2_dp,1.5_dp,0.0_dp, &
        0.1_dp,0.0_dp,0.9_dp], [3,3])
    group_cov(:,:,2)=reshape([ &
        1.5_dp,0.1_dp,0.2_dp, &
        0.1_dp,1.2_dp,0.1_dp, &
        0.2_dp,0.1_dp,1.2_dp], [3,3])
    ref_cov=0.0_dp
    ref_cov(1,1)=1.0_dp
    ref_cov(2,2)=1.0_dp
    ref_cov(3,3)=1.0_dp

    b=test_cov_oneway(group_cov,[35,43])
    s=test_cov_spherical(group_cov(:,:,1),35)
    d=test_cov_diagonal(group_cov(:,:,1),35)
    bd=test_cov_blockdiagonal(group_cov(:,:,1),35,[1,2])
    known=test_cov(group_cov(:,:,1),35,ref_cov)
    if (any([b%status,s%status,d%status,bd%status,known%status]/=0)) then
        error stop 'Covariance hypothesis test failed'
    end if
    print '(a,2f12.6)', 'Box M F statistic, p-value: ', b%statistic,b%pvalue
    print '(a,2f12.6)', 'Sphericity chi-square, p-value: ', s%statistic,s%pvalue
    print '(a,2f12.6)', 'Diagonality chi-square, p-value:', d%statistic,d%pvalue
    print '(a,2f12.6)', 'Block covariance chi-square, p:',bd%statistic,bd%pvalue
    print '(a,2f12.6)', 'Known covariance chi-square, p:',known%statistic,known%pvalue
end program multivariate_cov_example
