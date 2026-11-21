! SPDX-License-Identifier: MIT
program sandwich_covariance_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : regression_results, sandwich_covariance_result, &
        two_way_cluster_covariance_result, ols, cov_hac, cov_cluster, cov_cluster_2groups
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=36
    integer :: i
    real(dp) :: y(n), x(n,2), disturbance(n)
    integer :: group1(n),group2(n)
    type(regression_results) :: model
    type(sandwich_covariance_result) :: nw, cluster
    type(two_way_cluster_covariance_result) :: two_way

    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=real(i,dp)/real(n,dp)
        disturbance(i)=0.17_dp*sin(real(i*i,dp))*real(mod(i,5)+1,dp)
        y(i)=0.4_dp+2.2_dp*x(i,2)+disturbance(i)
        group1(i)=(i-1)/4
        group2(i)=mod(i-1,6)
    end do
    model=ols(y,x)
    nw=cov_hac(model,nlags=4,kernel='bartlett')
    cluster=cov_cluster(model,group1)
    two_way=cov_cluster_2groups(model,group1,group2)
    if (model%status/=0 .or. nw%status/=0 .or. cluster%status/=0 .or. two_way%status/=0) &
        error stop 'Sandwich example failed'
    print '(a,2f11.6)', 'OLS coefficients:         ',model%params
    print '(a,2f11.6)', 'Newey-West variances:     ',nw%cov(1,1),nw%cov(2,2)
    print '(a,2f11.6)', 'One-way cluster variances:',cluster%cov(1,1),cluster%cov(2,2)
    print '(a,2f11.6)', 'Two-way cluster variances:',two_way%cov(1,1),two_way%cov(2,2)
end program sandwich_covariance_example
