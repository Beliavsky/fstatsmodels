! Independent numerical references in tools/reference_vecm_joint_weak_bootstrap.py
! using statsmodels 0.14.6, SciPy constrained BFGS, and a null residual bootstrap.
program test_vecm_joint_weak_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4),u,v,z3,z4,t,e1,e2,e3,e4
    real(dp) :: g(4,3), grot(4,3),rot(3,3),allg(4,4),rb(2,4),q(2),rdep(2,4),ex(n,1)
    real(dp) :: gci(3,2), rci(1,3)
    integer :: i
    type(vecm_results) :: fit, fit_seasonal, fit_ci
    type(vecm_lr_results) :: joint, beta, weak, check
    type(vecm_lr_bootstrap_results) :: boot,again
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
        ex(i,1)=sin(.231_dp*t)
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'Failed to estimate initial VECM'
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    allg=0.0_dp
    do i=1,4
        allg(i,i)=1.0_dp
    end do
    rb=0.0_dp
    rb(1,1)=1.0_dp
    rb(2,3)=1.0_dp
    q=[-1.05_dp,-.35_dp]
    joint=fit%lr_joint(g,rb,q)
    if (joint%status/=0) then
        print *,trim(joint%message)
        error stop 'Joint likelihood-ratio test failed'
    end if
    if (joint%df/=4) error stop 'Wrong joint degrees of freedom'
    call near('joint LR',joint%statistic,20.554384647651204_dp,3.0e-4_dp)
    call near('joint p-value',joint%pvalue,3.880369401888546e-4_dp,3.0e-7_dp)
    call near('restricted beta(3,1)',joint%beta_restricted(3,1),q(1),1.0e-10_dp)
    call near('restricted beta(3,2)',joint%beta_restricted(3,2),q(2),1.0e-10_dp)
    if (any(abs(joint%alpha_restricted(4,:))>1.0e-12_dp)) error stop 'Alpha restriction violated'
    call near('joint restricted beta(4,1)',joint%beta_restricted(4,1),.1226805088_dp,2.0e-4_dp)
    call near('joint restricted beta(4,2)',joint%beta_restricted(4,2),-1.1290565655_dp,2.0e-4_dp)
    beta=fit%lr_beta(rb,q)
    weak=fit%lr_weak_exogeneity([4])
    if (joint%statistic+1.0e-6_dp<max(beta%statistic,weak%statistic)) &
        error stop 'Joint test is weaker than its component restrictions'
    check=fit%lr_joint(allg,rb,q)
    if (check%status/=0) error stop 'Identity adjustment subspace failed'
    call near('joint without alpha restrictions',check%statistic,beta%statistic,1.0e-9_dp)
    rot=0.0_dp
    rot(1,1)=1.0_dp
    rot(2,2)=1.0_dp
    rot(3,3)=1.0_dp
    rot(1,2)=.2_dp
    rot(2,1)=-.3_dp
    rot(3,2)=.15_dp
    grot=matmul(g,rot)
    check=fit%lr_joint(grot,rb,q)
    if (check%status/=0) error stop 'Rotated adjustment space rejected'
    call near('rotated adjustment space',check%statistic,joint%statistic,2.0e-5_dp)
    check=fit%lr_joint(g(:,1:1),rb,q)
    if (check%status==0) error stop 'Underdimensioned adjustment space accepted'
    check=fit%lr_joint(0.0_dp*g,rb,q)
    if (check%status==0) error stop 'Rank-deficient adjustment basis accepted'
    rdep(1,:)=rb(1,:)
    rdep(2,:)=rb(1,:)
    check=fit%lr_joint(g,rdep,q)
    if (check%status==0) error stop 'Dependent beta constraints accepted'
    check=fit%lr_joint(g,rb(:,1:3),q)
    if (check%status==0) error stop 'Invalid beta restriction shape accepted'

    boot=fit%lr_weak_exogeneity_bootstrap([4],20,seed=429)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Null-constrained weak-exogeneity bootstrap failed'
    end if
    if (boot%successful/=20 .or. boot%replications/=20) error stop 'Missing bootstrap fits'
    call near('weak observed LR',boot%observed%statistic,17.178520338904054_dp,3.0e-5_dp)
    call near('weak bootstrap p-value',boot%pvalue,1.0_dp/21.0_dp,1.0e-12_dp)
    call near('weak bootstrap q95',boot%critical_values(2),7.22223367693_dp,4.0e-5_dp)
    call near('weak first statistic',boot%statistics(1),.90495876306_dp,4.0e-5_dp)
    call near('weak last statistic',boot%statistics(20),.14517390443_dp,4.0e-5_dp)
    if (any(boot%statistics<0.0_dp)) error stop 'Negative weak-exogeneity LR draw'
    again=fit%lr_weak_exogeneity_bootstrap([4],20,seed=429)
    if (again%status/=0 .or. any(again%statistics/=boot%statistics)) &
        error stop 'Weak-exogeneity bootstrap is not reproducible'
    again=fit%lr_weak_exogeneity_bootstrap([4,4],12,seed=11)
    if (again%status==0) error stop 'Duplicate zero-adjustment rows accepted'
    again=fit%lr_weak_exogeneity_bootstrap([1,2,3],12,seed=11)
    if (again%status==0) error stop 'Insufficient unrestricted adjustment rows accepted'
    again=fit%lr_weak_exogeneity_bootstrap([4],9,seed=11)
    if (again%status==0) error stop 'Insufficient replications accepted'
    again=fit%lr_weak_exogeneity_bootstrap([4],12,significance=1.0_dp,seed=11)
    if (again%status==0) error stop 'Invalid significance accepted'
    ! The same null test handles two excluded equations.
    again=fit%lr_weak_exogeneity_bootstrap([3,4],12,seed=137)
    if (again%status/=0 .or. again%observed%df/=4) then
        print *,trim(again%message)
        error stop 'Two-equation weak-exogeneity bootstrap failed'
    end if
    ! Seasonality and external regressors must stay fixed in bootstrap samples.
    fit_seasonal=vecm_fit(y,1,2,deterministic='co',seasons=4,first_season=2,exog=ex)
    if (fit_seasonal%status/=0) error stop 'Seasonal VECM fit failed'
    again=fit_seasonal%lr_weak_exogeneity_bootstrap([4],12,seed=39)
    if (again%status/=0) then
        print *,trim(again%message)
        error stop 'Seasonal/exogenous weak bootstrap failed'
    end if
    ! A deterministic term inside the cointegration relation also remains fixed.
    fit_ci=vecm_fit(y(:,1:3),1,1,deterministic='ci')
    if (fit_ci%status/=0) error stop 'Restricted-intercept VECM fit failed'
    again=fit_ci%lr_weak_exogeneity_bootstrap([3],12,seed=222)
    if (again%status/=0) then
        print *,trim(again%message)
        error stop 'Restricted-intercept weak bootstrap failed'
    end if
    check=fit_seasonal%lr_joint(g,rb,q)
    if (check%status/=0) then
        print *,trim(check%message)
        error stop 'Joint LR with seasonal/exogenous variables failed'
    end if
    if (check%df/=4 .or. any(abs(check%alpha_restricted(4,:))>1.0e-12_dp)) &
        error stop 'Invalid seasonal/exogenous joint LR result'
    gci=0.0_dp
    gci(1,1)=1.0_dp
    gci(2,2)=1.0_dp
    rci=0.0_dp
    rci(1,3)=1.0_dp
    check=fit_ci%lr_joint(gci,rci,[fit_ci%normalized_coint(4,1)])
    if (check%status/=0) then
        print *,trim(check%message)
        error stop 'Restricted-intercept joint LR failed'
    end if
    if (check%df/=2 .or. abs(check%alpha_restricted(3,1))>1.0e-12_dp) &
        error stop 'Restricted-intercept joint LR constraints violated'
    print *, 'test_vecm_joint_weak_bootstrap: PASS'
contains
    subroutine near(label,got,expected,tolerance)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got
        real(dp), intent(in) :: expected
        real(dp), intent(in) :: tolerance
        if (abs(got-expected)>tolerance) then
            print *,trim(label),': got ',got,' expected ',expected
            error stop 'Joint/weak bootstrap numerical mismatch'
        end if
    end subroutine near
end program test_vecm_joint_weak_bootstrap
