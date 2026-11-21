! SPDX-License-Identifier: MIT
! Demonstrate scale-independent QR diagnostics for VECM linear restrictions.
program vecm_restriction_qr
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, &
        vecm_restriction_diagnostics, vecm_restriction_condition_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4), r(2,12), q(2), a,b,z,w,t
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: lr
    type(vecm_restriction_condition_results) :: info
    a=0.0_dp
    b=0.0_dp
    z=0.0_dp
    w=0.0_dp
    do i=1,n
        t=real(i,dp)
        a=a+.02_dp+.29_dp*sin(.33_dp*t*t)+.2_dp*cos(.91_dp*t)+.12_dp*sin(.07_dp*t)
        b=b+.015_dp+.29_dp*cos(.38_dp*t*t)+.25_dp*sin(.72_dp*t)+.07_dp*cos(.081_dp*t)
        z=.48_dp*z+.2_dp*sin(.69_dp*t*t)+.27_dp*cos(1.07_dp*t)+.13_dp*cos(.12_dp*t)
        w=.65_dp*w+.22_dp*cos(.55_dp*t*t)+.18_dp*sin(.93_dp*t)+.16_dp*sin(.16_dp*t)
        y(i,:)=[a,b,.9_dp*a+.1_dp*b+z,-.25_dp*a+.7_dp*b+w]
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fitting failed'
    r=0.0_dp
    q=[-1.1_dp,-.2_dp]
    r(1,4)=1.0_dp
    r(1,12)=1.0_dp
    r(2,2)=1.0_dp
    r(2,8)=1.0_dp
    r(2,9)=.1_dp
    info=vecm_restriction_diagnostics(r)
    if (info%status/=0) error stop 'Restrictions are dependent'
    lr=fit%lr_joint_linear(r,q)
    if (lr%status/=0) error stop 'Constrained likelihood failed'
    print *, 'Constraint rank:', info%rank
    print *, 'Normalized QR pivot ratio:', info%pivot_ratio
    print *, 'Joint LR statistic:', lr%statistic
    print *, 'LR p-value:', lr%pvalue
end program vecm_restriction_qr
