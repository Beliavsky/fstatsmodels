! SPDX-License-Identifier: MIT
program iv_gmm_example
    !! Endogenous regression with two instrumental variables and GMM inference.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : iv2sls_fit, linear_ivgmm_fit, iv_gmm_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=150
    integer :: i
    real(dp) :: x(n,2),z(n,3),y(n),t,u
    type(iv_gmm_results) :: two_stage,gmm
    do i=1,n
        t=real(i,dp)
        u=sin(0.31_dp*t)+0.4_dp*cos(0.11_dp*t)
        z(i,:)=[1.0_dp,sin(0.17_dp*t),cos(0.27_dp*t)]
        x(i,:)=[1.0_dp,0.9_dp*z(i,2)+0.6_dp*z(i,3)+0.45_dp*u]
        y(i)=1.3_dp+2.0_dp*x(i,2)+0.7_dp*u
    end do
    two_stage=iv2sls_fit(y,x,z)
    gmm=linear_ivgmm_fit(y,x,z,nstep=2,weight_method='HC0')
    if (two_stage%status/=0.or.gmm%status/=0) error stop 'IV example fitting failure'
    print '(a,2f13.6)', '2SLS estimates: ', two_stage%params
    print '(a,2f13.6)', 'GMM estimates:  ', gmm%params
    print '(a,2f13.6)', 'GMM std errors: ', gmm%bse
    if (gmm%j_test_valid) print '(a,2f13.6)', 'Hansen J, pval: ',gmm%j_stat,gmm%j_pvalue
end program iv_gmm_example
