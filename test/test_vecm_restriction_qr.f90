! SPDX-License-Identifier: MIT
! Regression and scale-invariance test of QR-based VECM linear restrictions.
program test_vecm_restriction_qr
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, &
        vecm_restriction_diagnostics, vecm_restriction_condition_results, &
        vecm_status_ok, vecm_status_ill_conditioned, vecm_status_invalid
    implicit none
    integer, parameter :: dp=real64, n=260, k=4
    real(dp) :: y(n,k), rmat(2,12), scaled(2,12), q(2), qs(2), dependent(2,12), near_dep(2,12)
    real(dp) :: ra(1,8), rb(1,4), qa(1),qb(1),sra(1,8),srb(1,4)
    real(dp) :: v1,v2,w3,w4,t,eps1,eps2,eps3,eps4,scale_tol
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: original,rescaled,separate,scaled_sep,beta,scaled_beta,invalid
    type(vecm_restriction_condition_results) :: diag0,diag1,diag2,diag3

    v1=0.0_dp
    v2=0.0_dp
    w3=0.0_dp
    w4=0.0_dp
    do i=1,n
        t=real(i,dp)
        eps1=.29_dp*sin(.33_dp*t*t)+.2_dp*cos(.91_dp*t)+.12_dp*sin(.07_dp*t)
        eps2=.29_dp*cos(.38_dp*t*t)+.25_dp*sin(.72_dp*t)+.07_dp*cos(.081_dp*t)
        eps3=.2_dp*sin(.69_dp*t*t)+.27_dp*cos(1.07_dp*t)+.13_dp*cos(.12_dp*t)
        eps4=.22_dp*cos(.55_dp*t*t)+.18_dp*sin(.93_dp*t)+.16_dp*sin(.16_dp*t)
        v1=v1+.02_dp+eps1
        v2=v2+.015_dp+eps2
        w3=.48_dp*w3+eps3
        w4=.65_dp*w4+eps4
        y(i,:)=[v1,v2,.9_dp*v1+.1_dp*v2+w3,-.25_dp*v1+.7_dp*v2+w4]
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=vecm_status_ok) then
        print *,trim(fit%message)
        error stop 'VECM fitting failed'
    end if

    rmat=0.0_dp
    q=[-1.1_dp,-.2_dp]
    rmat(1,4)=1.0_dp
    rmat(1,12)=1.0_dp
    rmat(2,2)=1.0_dp
    rmat(2,8)=1.0_dp
    rmat(2,9)=.1_dp
    diag0=vecm_restriction_diagnostics(rmat)
    if (diag0%status/=vecm_status_ok .or. diag0%rank/=2) error stop 'Full rank QR incorrectly rejected'
    if (diag0%pivot_ratio<.1_dp .or. diag0%pivot_ratio>1.0_dp) &
        error stop 'Unexpected normalized restriction QR pivot ratio'
    original=fit%lr_joint_linear(rmat,q)
    if (original%status/=vecm_status_ok) then
        print *,trim(original%message)
        error stop 'Unscaled coupled restriction failed'
    end if
    if (abs(original%statistic-24.849665532654399_dp)>3.0e-4_dp) &
        error stop 'Unscaled coupled LR changed'

    ! Row rescaling must leave both the affine restriction and LR unchanged.
    ! The smaller constraint row would fail a unit-dependent absolute pivot test.
    scaled=rmat
    scaled(1,:)=1.0e12_dp*rmat(1,:)
    scaled(2,:)=1.0e-12_dp*rmat(2,:)
    qs=[1.0e12_dp*q(1),1.0e-12_dp*q(2)]
    diag1=vecm_restriction_diagnostics(scaled)
    if (diag1%status/=vecm_status_ok .or. diag1%rank/=2) &
        error stop 'Rescaled restriction rank incorrectly rejected'
    if (abs(diag1%pivot_ratio-diag0%pivot_ratio)>1.0e-11_dp) &
        error stop 'Restriction condition diagnostic depends on row units'
    rescaled=fit%lr_joint_linear(scaled,qs)
    if (rescaled%status/=vecm_status_ok) then
        print *,trim(rescaled%message)
        error stop 'Rescaled coupled LR failed'
    end if
    if (abs(rescaled%statistic-original%statistic)>2.0e-4_dp) &
        error stop 'Coupled LR not invariant under restriction row scaling'
    if (maxval(abs(matmul(rmat, &
        [reshape(rescaled%alpha_restricted,[8]),reshape(rescaled%beta_restricted(3:,:),[4])])-q))>1.0e-8_dp) &
        error stop 'Rescaled coupled LR violates original restrictions'

    ra=0.0_dp
    rb=0.0_dp
    qa=0.0_dp
    qb=-1.1_dp
    ra(1,4)=1.0_dp
    rb(1,4)=1.0_dp
    sra=1.0e12_dp*ra
    srb=1.0e-12_dp*rb
    separate=fit%lr_alpha_beta(ra,qa,rb,qb)
    scaled_sep=fit%lr_alpha_beta(sra,1.0e12_dp*qa,srb,1.0e-12_dp*qb)
    if (separate%status/=0 .or. scaled_sep%status/=0) then
        print *, 'Separate alpha/beta statuses:', separate%status, scaled_sep%status
        print *, 'Unscaled:', trim(separate%message)
        print *, 'Scaled:', trim(scaled_sep%message)
        error stop 'Separate alpha/beta LR fitting failed'
    end if
    if (abs(separate%statistic-scaled_sep%statistic)>2.0e-4_dp) &
        error stop 'Separate alpha/beta LR changed under row rescaling'
    beta=fit%lr_beta(rb,qb)
    scaled_beta=fit%lr_beta(srb,1.0e-12_dp*qb)
    if (beta%status/=0 .or. scaled_beta%status/=0) error stop 'Beta-only LR fitting failed'
    if (abs(beta%statistic-scaled_beta%statistic)>2.0e-4_dp) &
        error stop 'Beta-only LR changed under row rescaling'

    dependent(1,:)=rmat(1,:)
    dependent(2,:)=rmat(1,:)
    diag2=vecm_restriction_diagnostics(dependent)
    if (diag2%status/=vecm_status_ill_conditioned .or. diag2%rank>=2) &
        error stop 'Dependent restrictions not detected'
    near_dep(1,:)=rmat(1,:)
    near_dep(2,:)=rmat(1,:)
    near_dep(2,3)=1.0e-11_dp
    diag3=vecm_restriction_diagnostics(near_dep)
    if (diag3%status/=vecm_status_ill_conditioned) &
        error stop 'Near-dependent restriction not detected'
    invalid=fit%lr_joint_linear(near_dep,[0.0_dp,0.0_dp])
    if (invalid%status==vecm_status_ok) error stop 'Near-dependent fit accepted'
    diag3=vecm_restriction_diagnostics(rmat(1:2,1:1))
    if (diag3%status/=vecm_status_invalid) error stop 'Invalid restriction shape accepted'

    print *, 'test_vecm_restriction_qr: PASS', original%statistic,diag1%pivot_ratio
end program test_vecm_restriction_qr
