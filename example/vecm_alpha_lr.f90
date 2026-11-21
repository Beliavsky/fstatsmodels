! SPDX-License-Identifier: MIT
program vecm_alpha_lr_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4),u,v,z3,z4,t,e1,e2,e3,e4,rmat(2,8),q(2)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: lr
    type(vecm_lr_bootstrap_results) :: boot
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
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fit failed'
    ! For vec(alpha) in column-major order, alpha(4,1) is entry 4,
    ! alpha(2,2) is entry 6, and alpha(4,2) is entry 8.
    rmat=0.0_dp
    rmat(1,4)=1.0_dp
    rmat(2,2)=1.0_dp
    rmat(2,8)=1.0_dp
    q=[0.0_dp,-.10_dp]
    lr=fit%lr_alpha(rmat,q)
    if (lr%status/=0) then
        print *,trim(lr%message)
        error stop 'Constrained likelihood failed'
    end if
    print *, 'Joint LR statistic: ',lr%statistic
    print *, 'Asymptotic p-value: ',lr%pvalue
    ! Small replication count only demonstrates the API and reproducibility.
    boot=fit%lr_alpha_bootstrap(rmat,q,12,seed=429)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Residual bootstrap failed'
    end if
    print *, 'Demonstration bootstrap p-value: ',boot%pvalue
    print *, 'Successful draws: ',boot%successful
end program vecm_alpha_lr_example
