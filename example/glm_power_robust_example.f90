! SPDX-License-Identifier: MIT
program glm_power_robust_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gamma, glm_power_results
    implicit none
    integer :: i
    integer :: groups(12)
    real(dp) :: x(12,1),y(12)
    type(glm_power_results) :: fit
    x(:,1)=[(real(i-6,dp)/6.0_dp,i=1,12)]
    y=[0.83_dp,1.12_dp,0.98_dp,1.24_dp,1.01_dp,1.44_dp, &
       1.34_dp,1.13_dp,1.52_dp,1.45_dp,1.92_dp,1.58_dp]
    groups=[(1+(i-1)/3,i=1,12)]
    fit=glm_gamma(y,x,link='log',add_intercept=.true.,cov_type='cluster',groups=groups)
    if (fit%status/=0) error stop 'Gamma GLM failed'
    print *, 'Coefficients: ',fit%params
    print *, 'Cluster-robust standard errors: ',fit%bse
    print *, 'Clusters: ',fit%n_clusters
end program glm_power_robust_example
