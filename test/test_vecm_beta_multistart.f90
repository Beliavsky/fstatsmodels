! SPDX-License-Identifier: MIT
! v0.24.0: legacy beta and adjustment-subspace LR optimizer multistarts.
program test_vecm_beta_multistart
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4), ydeg(n,4), t, u, v, z3, z4
    real(dp) :: e1, e2, e3, e4, rb(2,4), target(2), g(4,3), eye(4,4)
    real(dp) :: fixed(4,4)
    type(vecm_results) :: fit, degenerate
    type(vecm_lr_results) :: beta0, beta1, beta4, beta_again, joint0, joint4, tmp
    type(vecm_lr_bootstrap_results) :: boot, repeat_boot, invalid_boot
    integer :: i
    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.29_dp*sin(.33_dp*t*t)+.2_dp*cos(.91_dp*t)+.12_dp*sin(.07_dp*t)
        e2=.29_dp*cos(.38_dp*t*t)+.25_dp*sin(.72_dp*t)+.07_dp*cos(.081_dp*t)
        e3=.2_dp*sin(.69_dp*t*t)+.27_dp*cos(1.07_dp*t)+.13_dp*cos(.12_dp*t)
        e4=.22_dp*cos(.55_dp*t*t)+.18_dp*sin(.93_dp*t)+.16_dp*sin(.16_dp*t)
        u=u+.02_dp+e1
        v=v+.015_dp+e2
        z3=.48_dp*z3+e3
        z4=.65_dp*z4+e4
        y(i,:)=[u,v,.9_dp*u+.1_dp*v+z3,-.25_dp*u+.7_dp*v+z4]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) error stop 'VECM did not fit'
    rb=0.0_dp
    rb(1,1)=1.0_dp
    rb(2,3)=1.0_dp
    target=[-1.05_dp,-.35_dp]
    beta0=fit%lr_beta(rb,target)
    beta1=fit%lr_beta(rb,target,nstarts=1)
    beta4=fit%lr_beta(rb,target,nstarts=4)
    if (beta0%status/=0 .or. beta1%status/=0 .or. beta4%status/=0) then
        print *, beta0%message, beta1%message, beta4%message
        error stop 'Beta-only multistart optimizer failed'
    end if
    if (beta0%statistic/=beta1%statistic) error stop 'Beta default changed'
    if (beta4%starts_attempted/=4 .or. beta4%starts_converged<1) error stop 'Wrong beta start count'
    if (beta4%best_start<1 .or. beta4%best_start>4) error stop 'Wrong best beta start'
    if (beta4%total_iterations<beta4%iterations) error stop 'Wrong beta iterations'
    if (beta4%statistic>beta0%statistic+1.0e-6_dp) error stop 'Multistart beta optimizer worse'
    if (abs(beta4%statistic-3.27880361282_dp)>3.0e-4_dp) error stop 'Independent beta LR mismatch'
    if (maxval(abs(matmul(rb,reshape(beta4%beta_restricted(3:,:),[4]))-target))>1.0e-8_dp) &
        error stop 'Beta restrictions violated'
    if (.not.(beta4%gradient_inf_norm<1.0e-3_dp)) error stop 'Large beta free score'
    beta_again=fit%lr_beta(rb,target,nstarts=4)
    if (beta_again%status/=0 .or. beta_again%best_start/=beta4%best_start) &
        error stop 'Beta optimizer not reproducible'
    if (beta_again%statistic/=beta4%statistic) error stop 'Beta multistart not deterministic'

    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    joint0=fit%lr_joint(g,rb,target)
    joint4=fit%lr_joint(g,rb,target,nstarts=4)
    if (joint0%status/=0 .or. joint4%status/=0) then
        print *, joint0%message, joint4%message
        error stop 'Joint adjustment-space multistart failed'
    end if
    if (joint4%starts_attempted/=4 .or. joint4%starts_converged<1) &
        error stop 'Wrong joint start counts'
    if (joint4%statistic>joint0%statistic+1.0e-6_dp) &
        error stop 'Multistart joint optimizer worse'
    if (abs(joint4%statistic-20.55438464765_dp)>5.0e-4_dp) &
        error stop 'Independent joint LR mismatch'
    if (maxval(abs(joint4%alpha_restricted(4,:)))>1.0e-9_dp) &
        error stop 'Restricted alpha subspace violated'
    if (maxval(abs(matmul(rb,reshape(joint4%beta_restricted(3:,:),[4]))-target))>1.0e-8_dp) &
        error stop 'Joint beta restrictions violated'
    if (.not.(joint4%gradient_inf_norm<1.0e-3_dp)) error stop 'Large joint free score'

    eye=0.0_dp
    fixed=0.0_dp
    do i=1,4
        eye(i,i)=1.0_dp
        fixed(i,i)=1.0_dp
    end do
    tmp=fit%lr_joint(eye,rb,target,nstarts=4)
    if (tmp%status/=0 .or. abs(tmp%statistic-beta4%statistic)>1.0e-10_dp) &
        error stop 'Joint all-allowed alpha does not reduce to beta-only'
    tmp=fit%lr_beta(fixed,[-.9_dp,.1_dp,-.4_dp,-1.2_dp],nstarts=8)
    if (tmp%status/=0 .or. tmp%iterations/=0 .or. tmp%starts_attempted/=1) &
        error stop 'Fully fixed beta should use just one zero-step start'
    if (tmp%gradient_inf_norm/=0.0_dp) error stop 'Fully fixed beta gradient should be zero'
    tmp=fit%lr_beta(rb,target,nstarts=0)
    if (tmp%status==0) error stop 'Accepted invalid nstarts=0'
    tmp=fit%lr_joint(g,rb,target,nstarts=33)
    if (tmp%status==0) error stop 'Accepted invalid nstarts=33'

    boot=fit%lr_joint_bootstrap(g,rb,target,10,seed=429,nstarts=2)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Multistart joint bootstrap failed'
    end if
    if (boot%observed%starts_attempted/=2 .or. boot%successful<5) &
        error stop 'Bootstrap multistart not propagated'
    repeat_boot=fit%lr_joint_bootstrap(g,rb,target,10,seed=429,nstarts=2)
    if (repeat_boot%status/=0 .or. repeat_boot%successful/=boot%successful) &
        error stop 'Repeated multistart joint bootstrap failed'
    if (any(repeat_boot%statistics/=boot%statistics)) &
        error stop 'Seeded joint bootstrap not reproducible'
    invalid_boot=fit%lr_joint_bootstrap(g,rb,target,10,nstarts=0)
    if (invalid_boot%status==0) error stop 'Bootstrap accepted invalid number of starts'

    ! Singular data must produce an explicit fitting failure; no implicit
    ! covariance jitter can turn an unidentified system into a valid LR test.
    ydeg=y
    ydeg(:,4)=ydeg(:,3)
    degenerate=vecm_fit(ydeg,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (degenerate%status==0) then
        tmp=degenerate%lr_beta(rb,target,nstarts=2)
        if (tmp%status==0) error stop 'Accepted unidentified duplicated series LR'
    end if
    print '(a,i0,a,i0,a,es10.2)', 'legacy beta restarts ',beta4%starts_converged, '/', &
        beta4%starts_attempted,' score=',beta4%gradient_inf_norm
    print *, 'test_vecm_beta_multistart: PASS'
end program test_vecm_beta_multistart
