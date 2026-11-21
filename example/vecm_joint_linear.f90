! SPDX-License-Identifier: MIT
! Demonstrate general, simultaneous and coupled VECM coefficient restrictions.
program example_vecm_joint_linear
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=220
    integer :: i
    real(dp) :: y(n,4), ar(1,8), br(1,4), target_a(1), target_b(1)
    real(dp) :: joint(1,12), joint_target(1)
    real(dp) :: u,v,z3,z4,t
    type(vecm_results) :: fit
    type(vecm_lr_results) :: test

    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        u=u+0.03_dp+0.19_dp*sin(.37_dp*t*t)+0.06_dp*cos(.13_dp*t)
        v=v+0.02_dp+0.21_dp*cos(.41_dp*t*t)+0.07_dp*sin(.17_dp*t)
        z3=0.4_dp*z3+0.17_dp*sin(.73_dp*t*t)
        z4=0.5_dp*z4+0.15_dp*cos(.61_dp*t*t)
        y(i,:)=[u,v,.9_dp*u+.1_dp*v+z3,-.25_dp*u+.7_dp*v+z4]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fitting failed'

    ! vec(alpha) uses column-major order: alpha(4,1) is position 4.
    ! vec(beta_free) uses rows 3:4 of the normalized beta: beta(4,2) is position 4.
    ar=0.0_dp
    br=0.0_dp
    ar(1,4)=1.0_dp
    br(1,4)=1.0_dp
    target_a=[0.0_dp]
    target_b=[-1.1_dp]
    test=fit%lr_alpha_beta(ar,target_a,br,target_b)
    if (test%status/=0) then
        print *,trim(test%message)
        error stop 'Joint VECM LR estimation failed'
    end if
    print '(a,f12.6,a,f12.6)', 'Separate restrictions: LR=',test%statistic, &
        '  p=',test%pvalue

    ! Coupled hypothesis: alpha(4,1) + beta(4,2) = -1.1.
    ! Columns 1:8 are vec(alpha); columns 9:12 are vec(beta_free).
    joint=0.0_dp
    joint(1,4)=1.0_dp
    joint(1,12)=1.0_dp
    joint_target=[-1.1_dp]
    test=fit%lr_joint_linear(joint,joint_target)
    if (test%status/=0) then
        print *,trim(test%message)
        error stop 'Coupled VECM LR estimation failed'
    end if
    print '(a,f12.6,a,f12.6)', 'Coupled restriction: LR=',test%statistic, &
        '  p=',test%pvalue
end program example_vecm_joint_linear
