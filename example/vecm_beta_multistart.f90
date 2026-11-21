! SPDX-License-Identifier: MIT
! v0.24.0: multistart normalized cointegration and adjustment-space LR.
program example_vecm_beta_multistart
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4), u,v,z3,z4,t,rb(2,4),g(4,3),q(2)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: beta_test, joint_test
    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        u=u+.02_dp+.29_dp*sin(.33_dp*t*t)+.2_dp*cos(.91_dp*t)+.12_dp*sin(.07_dp*t)
        v=v+.015_dp+.29_dp*cos(.38_dp*t*t)+.25_dp*sin(.72_dp*t)+.07_dp*cos(.081_dp*t)
        z3=.48_dp*z3+.2_dp*sin(.69_dp*t*t)+.27_dp*cos(1.07_dp*t)+.13_dp*cos(.12_dp*t)
        z4=.65_dp*z4+.22_dp*cos(.55_dp*t*t)+.18_dp*sin(.93_dp*t)+.16_dp*sin(.16_dp*t)
        y(i,:)=[u,v,.9_dp*u+.1_dp*v+z3,-.25_dp*u+.7_dp*v+z4]
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'Failed to fit VECM'
    rb=0.0_dp
    rb(1,1)=1.0_dp
    rb(2,3)=1.0_dp
    q=[-1.05_dp,-.35_dp]
    beta_test=fit%lr_beta(rb,q,nstarts=4)
    if (beta_test%status/=0) error stop 'Failed beta restriction fit'
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    joint_test=fit%lr_joint(g,rb,q,nstarts=4)
    if (joint_test%status/=0) error stop 'Failed joint restriction fit'
    print '(a,f12.6,a,i0,a,i0)', 'beta LR=',beta_test%statistic,' starts=', &
        beta_test%starts_converged,'/',beta_test%starts_attempted
    print '(a,f12.6,a,i0,a,i0)', 'joint LR=',joint_test%statistic,' starts=', &
        joint_test%starts_converged,'/',joint_test%starts_attempted
    print '(a,es12.4)', 'best joint projected gradient=',joint_test%gradient_inf_norm
end program example_vecm_beta_multistart
