! SPDX-License-Identifier: MIT
! Independent Python/SciPy reference: tools/reference_vecm_joint_linear.py
program test_vecm_joint_linear
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=260, k=4
    real(dp) :: y(n,k), ex(n,1), ra(2,8), rb(2,4), qa(2), qb(2)
    real(dp) :: rm(2,12), qm(2), bad(2,11), duplicate(2,12)
    real(dp) :: u, v, z3, z4, t, e1, e2, e3, e4
    integer :: i
    type(vecm_results) :: fit, seasonal, inside
    type(vecm_lr_results) :: lr, plain, base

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
        ex(i,1)=sin(.231_dp*t)
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'Initial VECM fit failed'

    ra=0.0_dp
    rb=0.0_dp
    qa=0.0_dp
    qb=0.0_dp
    ra(1,4)=1.0_dp
    rb(1,4)=1.0_dp
    qb(1)=-1.1_dp
    lr=fit%lr_alpha_beta(ra(1:1,:),qa(1:1),rb(1:1,:),qb(1:1))
    if (lr%status/=0 .or. lr%df/=2) then
        print *,trim(lr%message)
        error stop 'Joint alpha/beta LR failed'
    end if
    call near('separate LR',lr%statistic,8.0854945777468856_dp,2.0e-4_dp)
    call near('separate p-value',lr%pvalue,.01754919342398537_dp,2.0e-6_dp)
    call near('restricted alpha',lr%alpha_restricted(4,1),0.0_dp,1.0e-10_dp)
    call near('restricted beta',lr%beta_restricted(4,2),-1.1_dp,1.0e-10_dp)

    ra(2,2)=1.0_dp
    ra(2,8)=1.0_dp
    qa(2)=-.1_dp
    rb(2,1)=1.0_dp
    rb(2,3)=.5_dp
    qb(2)=-1.2_dp
    lr=fit%lr_alpha_beta(ra,qa,rb,qb)
    if (lr%status/=0 .or. lr%df/=4) error stop 'Four joint restrictions failed'
    call near('four-restriction LR',lr%statistic,36.566738570370944_dp,2.0e-4_dp)
    if (any(abs(matmul(ra,reshape(lr%alpha_restricted,[8]))-qa)>1.0e-9_dp)) &
        error stop 'Alpha constraints violated'
    if (any(abs(matmul(rb,reshape(lr%beta_restricted(3:,:),[4]))-qb)>1.0e-9_dp)) &
        error stop 'Beta constraints violated'

    ! Both single-block limits must agree with the existing methods.
    lr=fit%lr_alpha_beta(ra(1:1,:),qa(1:1),rb(1:0,:),qb(1:0))
    base=fit%lr_alpha(ra(1:1,:),qa(1:1))
    if (lr%status/=0 .or. base%status/=0) error stop 'Alpha-only LR failed'
    call near('alpha-only equivalence',lr%statistic,base%statistic,3.0e-4_dp)
    lr=fit%lr_alpha_beta(ra(1:0,:),qa(1:0),rb(1:1,:),qb(1:1))
    base=fit%lr_beta(rb(1:1,:),qb(1:1))
    if (lr%status/=0 .or. base%status/=0) error stop 'Beta-only LR failed'
    call near('beta-only equivalence',lr%statistic,base%statistic,3.0e-4_dp)

    ! A coupled null may mix alpha and beta parameters in *one* row.
    rm=0.0_dp
    qm=0.0_dp
    rm(1,4)=1.0_dp
    rm(1,12)=1.0_dp
    qm(1)=-1.1_dp
    rm(2,2)=1.0_dp
    rm(2,8)=1.0_dp
    rm(2,9)=.1_dp
    qm(2)=-.2_dp
    lr=fit%lr_joint_linear(rm,qm)
    if (lr%status/=0 .or. lr%df/=2) then
        print *, trim(lr%message)
        error stop 'Coupled alpha/beta LR failed'
    end if
    call near('coupled LR',lr%statistic,24.849665532654399_dp,3.0e-4_dp)
    call near('coupled p-value',lr%pvalue,4.017572207207613e-6_dp,1.0e-8_dp)
    if (any(abs(matmul(rm, &
        [reshape(lr%alpha_restricted,[8]),reshape(lr%beta_restricted(3:,:),[4])])-qm)>1.0e-9_dp)) &
        error stop 'Coupled linear constraints violated'

    ! A block-diagonal general matrix must reproduce the specialized API.
    rm=0.0_dp
    qm=0.0_dp
    rm(1,4)=1.0_dp
    rm(2,12)=1.0_dp
    qm(2)=-1.1_dp
    lr=fit%lr_joint_linear(rm,qm)
    call near('general/separate equivalence',lr%statistic,8.0854945777468856_dp,2.0e-4_dp)

    ! Invalid and rank-deficient restrictions must return status /= 0.
    bad=0.0_dp
    lr=fit%lr_joint_linear(bad,qm)
    if (lr%status==0) error stop 'Wrong coupled shape accepted'
    duplicate(1,:)=rm(1,:)
    duplicate(2,:)=rm(1,:)
    lr=fit%lr_joint_linear(duplicate,qm)
    if (lr%status==0) error stop 'Dependent restrictions accepted'
    lr=fit%lr_alpha_beta(ra(1:1,1:7),qa(1:1),rb(1:1,:),qb(1:1))
    if (lr%status==0) error stop 'Wrong alpha dimensions accepted'
    lr=fit%lr_alpha_beta(ra(1:1,:),qa(1:1),rb(1:1,1:3),qb(1:1))
    if (lr%status==0) error stop 'Wrong beta dimensions accepted'
    lr=fit%lr_joint_linear(rm,qm,maxiter=0)
    if (lr%status==0) error stop 'Invalid iteration count accepted'

    ! Restricted deterministic/exogenous design changes beta_free dimensions.
    inside=vecm_fit(y(:,1:3),1,1,deterministic='ci')
    if (inside%status/=0) error stop 'Restricted-intercept VECM failed'
    block
        real(dp) :: ia(1,3),ib(1,3)
        ia=0.0_dp
        ib=0.0_dp
        ia(1,3)=1.0_dp
        ib(1,3)=1.0_dp
        lr=inside%lr_alpha_beta(ia,[0.0_dp],ib,[0.0_dp])
        if (lr%status/=0) then
            print *,trim(lr%message)
            error stop 'Restricted-intercept LR failed'
        end if
    end block

    seasonal=vecm_fit(y,1,2,deterministic='co',seasons=4,first_season=2,exog=ex)
    if (seasonal%status/=0) error stop 'Seasonal/exogenous VECM failed'
    lr=seasonal%lr_alpha_beta(ra(1:1,:),qa(1:1),rb(1:1,:),qb(1:1))
    if (lr%status/=0) error stop 'Seasonal/exogenous joint LR failed'
    if (lr%statistic<0.0_dp) error stop 'Negative seasonal LR'

    print *, 'test_vecm_joint_linear: PASS'
contains
    subroutine near(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label    !! comparison name
        real(dp), intent(in) :: actual           !! observed value
        real(dp), intent(in) :: expected         !! independent SciPy reference
        real(dp), intent(in) :: tolerance        !! acceptable absolute error
        if (abs(actual-expected)>tolerance) then
            print *,trim(label),': observed=',actual,' expected=',expected
            error stop 'VECM joint linear numerical mismatch'
        end if
    end subroutine near
end program test_vecm_joint_linear
