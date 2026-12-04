! SPDX-License-Identifier: MIT
program cluster_jackknife_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, wls, regression_results, cov_cluster, sandwich_covariance_result
    implicit none
    integer, parameter :: dp=real64, n=72
    type(regression_results) :: fit, weighted
    type(sandwich_covariance_result) :: jk
    real(dp) :: x(n,1), y(n), weights(n)
    integer :: i, groups(n)

    do i=1,n
        groups(i)=1+mod(i-1,12)
        x(i,1)=cos(real(i,dp)*0.23_dp)
        y(i)=0.7_dp+1.3_dp*x(i,1)+0.8_dp*sin(real(groups(i),dp))+0.3_dp*cos(1.3_dp*real(i,dp))
        weights(i)=1.0_dp+0.5_dp*abs(x(i,1))
    end do
    fit=ols(y,x,add_intercept=.true.,cov_type='cluster-crv3',groups=groups,use_t=.true.)
    if (fit%status/=0) error stop 'CRV3 OLS fit failed'
    print *, 'OLS coefficients: ',fit%params
    print *, 'CRV3 standard errors: ',fit%bse
    print *, 'Clusters, inference degrees of freedom: ',fit%n_clusters,fit%df_resid_inference
    print *, '95 percent confidence intervals: ',fit%conf_int()
    weighted=wls(y,x,weights,add_intercept=.true.)
    jk=cov_cluster(weighted,groups,crv_type='cluster-jk')
    if (jk%status/=0) error stop 'WLS cluster jackknife failed'
    print *, 'WLS mean-centered jackknife standard errors: ',sqrt([jk%cov(1,1),jk%cov(2,2)])
end program cluster_jackknife_example
