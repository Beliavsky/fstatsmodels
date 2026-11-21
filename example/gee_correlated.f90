! SPDX-License-Identifier: MIT
! Marginal Poisson GEE for repeated measurements clustered by subject.
program gee_correlated
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: x(n,3), y(n), off(n), t, mu, group_effect
    integer :: group(n), i
    type(gee_results) :: fit, independent
    do i=1,n
        t=real(i,dp)
        group(i)=100+3*((i-1)/4)
        x(i,1)=1.0_dp
        x(i,2)=0.7_dp*sin(0.137_dp*t)+0.35_dp*cos(0.21_dp*t)
        x(i,3)=cos(0.087_dp*t)+0.2_dp*sin(0.27_dp*t)
        off(i)=0.07_dp*sin(0.13_dp*t)
        group_effect=sin(0.37_dp*real((i-1)/4+1,dp))
        mu=exp(0.4_dp+0.44_dp*x(i,2)-0.31_dp*x(i,3)+off(i))
        y(i)=max(0.0_dp,real(nint(mu*(1.0_dp+0.37_dp*group_effect &
            +0.19_dp*cos(0.71_dp*t))),dp))
    end do
    fit=gee_fit(y,x,group,family='poisson',cov_struct='exchangeable',offset=off)
    independent=gee_fit(y,x,group,family='poisson',cov_struct='independence',offset=off)
    if (fit%status/=0 .or. independent%status/=0) error stop 'GEE estimation failed'
    print '(a,i0)', 'Number of independent clusters: ',fit%n_groups
    print '(a,3f13.7)', 'Poisson GEE coefficients: ',fit%params
    print '(a,3f13.7)', 'Cluster-robust SE: ',fit%bse
    print '(a,f13.7)', 'Exchangeable correlation: ',fit%dep_params
    print '(a,3f13.7)', 'Independence GEE coefficients: ',independent%params
end program gee_correlated
