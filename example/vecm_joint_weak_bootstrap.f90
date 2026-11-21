! Example: simultaneous restrictions on alpha/beta and bootstrap weak exogeneity.
program vecm_joint_weak_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64,n=260
    real(dp) :: y(n,4),u,v,z3,z4,t,e1,e2,e3,e4,g(4,3),r(2,4)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: joint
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
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fitting failed'
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    r=0.0_dp
    r(1,1)=1.0_dp   ! beta(3,1) in column-major vectorization
    r(2,3)=1.0_dp   ! beta(3,2)
    joint=fit%lr_joint(g,r,[-1.05_dp,-.35_dp])
    if (joint%status/=0) then
        print *, trim(joint%message)
        error stop 'Joint LR test failed'
    end if
    print '(a,f13.7,a,f12.7)', 'Joint LR=',joint%statistic,', p=',joint%pvalue
    ! Small replication count for a quickly runnable example only.
    boot=fit%lr_weak_exogeneity_bootstrap([4],20,seed=429)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Weak-exogeneity bootstrap failed'
    end if
    print '(a,f13.7,a,f12.7)', 'Weak-exogeneity LR=',boot%observed%statistic, &
        ', bootstrap p=',boot%pvalue
    print '(a,f13.7)', '95% bootstrap critical value=',boot%critical_values(2)
end program vecm_joint_weak_bootstrap
