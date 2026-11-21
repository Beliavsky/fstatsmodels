! Illustrate v0.19.0 VECM joint LR null bootstrap and indexed Wald testing.
program vecm_joint_bootstrap_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results, vecm_wald_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=260
    real(dp) :: y(n,4),t,u,v,z3,z4,e1,e2,e3,e4,g(4,3),rmat(2,4)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_bootstrap_results) :: boot
    type(vecm_wald_results) :: test

    y=0.0_dp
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
    if (fit%status/=0) error stop 'Cannot fit VECM'
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp  ! Restrict fourth adjustment equation to zero.
    rmat=0.0_dp
    rmat(1,1)=1.0_dp ! beta(3,1) = -1.05
    rmat(2,3)=1.0_dp ! beta(3,2) = -0.35

    ! Only 12 draws for this fast example. Use >=999 for genuine inference.
    boot=fit%lr_joint_bootstrap(g,rmat,[-1.05_dp,-.35_dp],12,seed=429)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Joint bootstrap failed'
    end if
    print *, 'Observed LR:',boot%observed%statistic
    print *, 'Asymptotic p-value:',boot%observed%pvalue
    print *, 'Bootstrap p-value:',boot%pvalue
    print *, 'Bootstrap 95% critical value:',boot%critical_values(2)
    print *, 'Successful replications:',boot%successful

    test=fit%wald_alpha_coefficients([4,2],[1,2],[0.0_dp,-0.4_dp])
    if (test%status/=0) error stop 'Indexed adjustment Wald test failed'
    print *, 'Indexed alpha Wald statistic:',test%statistic
end program vecm_joint_bootstrap_example
