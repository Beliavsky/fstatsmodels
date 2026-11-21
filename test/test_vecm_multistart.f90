! SPDX-License-Identifier: MIT
! v0.23.0: deterministic multi-start constrained VECM Gaussian likelihood.
program test_vecm_multistart
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4), x(n,1), t, u, v, z3, z4, e1, e2, e3, e4
    real(dp) :: coupled(2,12), qcoupled(2), ra(1,8), rb(1,4), qa(1), qb(1)
    real(dp) :: theta(12)
    type(vecm_results) :: fit
    type(vecm_lr_results) :: original, one, multi, again, joint, alpha, invalid
    type(vecm_lr_bootstrap_results) :: boot, repeated, bad
    integer :: i

    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=0.29_dp*sin(0.33_dp*t*t)+0.20_dp*cos(0.91_dp*t)+0.12_dp*sin(0.07_dp*t)
        e2=0.29_dp*cos(0.38_dp*t*t)+0.25_dp*sin(0.72_dp*t)+0.07_dp*cos(0.081_dp*t)
        e3=0.20_dp*sin(0.69_dp*t*t)+0.27_dp*cos(1.07_dp*t)+0.13_dp*cos(0.12_dp*t)
        e4=0.22_dp*cos(0.55_dp*t*t)+0.18_dp*sin(0.93_dp*t)+0.16_dp*sin(0.16_dp*t)
        u=u+0.02_dp+e1
        v=v+0.015_dp+e2
        z3=0.48_dp*z3+e3
        z4=0.65_dp*z4+e4
        y(i,:)=[u,v,0.9_dp*u+0.1_dp*v+z3,-0.25_dp*u+0.7_dp*v+z4]
        x(i,1)=sin(0.231_dp*t)
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fit failed'
    coupled=0.0_dp
    coupled(1,4)=1.0_dp
    coupled(1,12)=1.0_dp
    coupled(2,2)=1.0_dp
    coupled(2,8)=1.0_dp
    coupled(2,9)=0.1_dp
    qcoupled=[-1.1_dp,-0.2_dp]

    original=fit%lr_joint_linear(coupled,qcoupled)
    one=fit%lr_joint_linear(coupled,qcoupled,nstarts=1)
    if (original%status/=0 .or. one%status/=0) error stop 'Default optimizer failed'
    if (original%statistic/=one%statistic) error stop 'Default changed compared to nstarts=1'
    if (one%starts_attempted/=1 .or. one%starts_converged/=1 .or. one%best_start/=1) &
        error stop 'Single-start diagnostics invalid'
    if (one%total_iterations/=one%iterations) error stop 'Single-start iteration accounting'
    if (.not.(one%gradient_inf_norm<1.0e-3_dp)) error stop 'Bad projected gradient'

    multi=fit%lr_joint_linear(coupled,qcoupled,nstarts=4)
    if (multi%status/=0) then
        print *, trim(multi%message)
        error stop 'Multi-start optimizer failed'
    end if
    if (multi%starts_attempted/=4) error stop 'Incorrect multi-start attempt count'
    if (multi%starts_converged<1 .or. multi%starts_converged>4) error stop 'Incorrect convergence count'
    if (multi%best_start<1 .or. multi%best_start>4) error stop 'Missing selected start'
    if (multi%total_iterations<multi%iterations) error stop 'Total optimizer iterations incorrect'
    if (multi%statistic>one%statistic+1.0e-7_dp) error stop 'Multi-start found worse likelihood'
    if (abs(multi%statistic-24.84966553265_dp)>4.0e-4_dp) &
        error stop 'Coupled LR differs from independent SciPy likelihood'
    if (.not.(multi%gradient_inf_norm<1.0e-3_dp)) error stop 'Multistart projected gradient too large'
    theta=[reshape(multi%alpha_restricted,[8]),reshape(multi%beta_restricted(3:4,:),[4])]
    if (maxval(abs(matmul(coupled,theta)-qcoupled))>1.0e-7_dp) &
        error stop 'Coupled constraints violated'
    again=fit%lr_joint_linear(coupled,qcoupled,nstarts=4)
    if (again%status/=0 .or. again%best_start/=multi%best_start) &
        error stop 'Multi-start is not reproducible'
    if (again%statistic/=multi%statistic) error stop 'Multi-start likelihood changed'

    ra=0.0_dp
    rb=0.0_dp
    ra(1,4)=1.0_dp
    rb(1,4)=1.0_dp
    qa=[0.0_dp]
    qb=[-1.1_dp]
    joint=fit%lr_alpha_beta(ra,qa,rb,qb,nstarts=3)
    if (joint%status/=0 .or. joint%starts_attempted/=3) &
        error stop 'Separate alpha/beta multistart failed'
    if (abs(joint%statistic-8.08549457775_dp)>3.0e-4_dp) &
        error stop 'Separate alpha/beta LR changed from SciPy reference'
    alpha=fit%lr_alpha(ra,qa,nstarts=3)
    if (alpha%status/=0 .or. alpha%starts_attempted/=3) &
        error stop 'Adjustment LR multistart failed'
    if (abs(alpha%statistic-2.8812876_dp)>5.0e-4_dp) &
        error stop 'Adjustment LR changed from SciPy reference'
    invalid=fit%lr_joint_linear(coupled,qcoupled,nstarts=0)
    if (invalid%status==0) error stop 'Accepted nstarts=0'
    invalid=fit%lr_joint_linear(coupled,qcoupled,nstarts=33)
    if (invalid%status==0) error stop 'Accepted too many starts'
    invalid=fit%lr_alpha(ra,qa,nstarts=-1)
    if (invalid%status==0) error stop 'Accepted invalid alpha nstarts'

    ! Verify that restarts propagate through null-constrained bootstrap refits.
    boot=fit%lr_joint_linear_bootstrap(coupled,qcoupled,10,seed=429,nstarts=2)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Coupled multi-start bootstrap failed'
    end if
    if (boot%observed%starts_attempted/=2) error stop 'Bootstrap ignored nstarts'
    if (boot%successful<5) error stop 'Too many failed bootstrap refits'
    repeated=fit%lr_joint_linear_bootstrap(coupled,qcoupled,10,seed=429,nstarts=2)
    if (repeated%status/=0 .or. repeated%successful/=boot%successful) &
        error stop 'Reproducible multi-start bootstrap refit failed'
    if (any(repeated%statistics/=boot%statistics)) &
        error stop 'Multistart bootstrap changed across seeded runs'
    bad=fit%lr_joint_linear_bootstrap(coupled,qcoupled,10,nstarts=33)
    if (bad%status==0) error stop 'Bootstrap accepted invalid nstarts'
    print '(a,i0,a,i0,a,i0,a,es10.2)', 'multi-start: ',multi%starts_converged, '/', &
        multi%starts_attempted, ' best=',multi%best_start,' gradient=',multi%gradient_inf_norm
    print *, 'test_vecm_multistart: PASS'
end program test_vecm_multistart
