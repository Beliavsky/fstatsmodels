! Numerical references from tools/reference_vecm_restrictions.py, using
! statsmodels 0.14.6, scipy.linalg.eigh, scipy.optimize BFGS, scipy.stats.chi2.
program test_vecm_restrictions
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=260, k=4
    real(dp) :: y(n,k), u,v,z3,z4,t,e1,e2,e3,e4
    real(dp) :: restr(2,4),single(1,4),allfixed(4,4)
    real(dp) :: g(4,3), rot(3,3), restr_ci(1,3), ex(n,1)
    integer :: i
    type(vecm_results) :: fit, fit_ci, fit_seasonal
    type(vecm_lr_results) :: test,alpha1,alpha2,beta1,beta2,beta3,ci_beta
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
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'VECM estimation failed'
    end if
    call near('statsmodels log likelihood',fit%llf,50.51100538775074_dp,1.0e-5_dp)

    alpha1=fit%lr_weak_exogeneity([4])
    if (alpha1%status/=0 .or. alpha1%df/=2) error stop 'Weak exogeneity failed'
    call near('weak-exog single LR',alpha1%statistic,17.178520338922773_dp,2.0e-5_dp)
    call near('weak-exog single p',alpha1%pvalue,1.8609371455160308e-04_dp,2.0e-7_dp)
    alpha2=fit%lr_weak_exogeneity([3,4])
    if (alpha2%status/=0 .or. alpha2%df/=4) error stop 'Weak exogeneity joint failed'
    call near('weak-exog joint LR',alpha2%statistic,88.55552892657940_dp,5.0e-5_dp)
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    test=fit%lr_adjustment_space(g)
    if (test%status/=0) error stop 'Adjustment-space LR failed'
    call near('weak-exogeneity vs adjustment',test%statistic,alpha1%statistic,5.0e-6_dp)
    rot=0.0_dp
    rot(1,1)=1.0_dp
    rot(2,2)=1.0_dp
    rot(3,3)=1.0_dp
    rot(1,2)=.2_dp
    rot(2,1)=-.3_dp
    rot(3,2)=.15_dp
    test=fit%lr_adjustment_space(matmul(g,rot))
    if (test%status/=0) error stop 'Rotated adjustment-space LR failed'
    call near('rotated adjustment space',test%statistic,alpha1%statistic,5.0e-6_dp)

    ! Two different constraints, one on each normalized cointegrating vector.
    restr=0.0_dp
    restr(1,1)=1.0_dp ! beta(3,1)
    restr(2,3)=1.0_dp ! beta(3,2)
    beta1=fit%lr_beta(restr,[-1.05_dp,-.35_dp])
    if (beta1%status/=0) then
        print *, trim(beta1%message), beta1%iterations
        error stop 'Distinct beta restrictions failed'
    end if
    if (beta1%df/=2) error stop 'Wrong beta LR degrees of freedom'
    call near('distinct beta LR',beta1%statistic,3.278803612822685_dp,2.0e-4_dp)
    call near('distinct beta p',beta1%pvalue,.1940961146219187_dp,2.0e-5_dp)
    call near('restricted beta(3,1)',beta1%beta_restricted(3,1),-1.05_dp,2.0e-9_dp)
    call near('restricted beta(3,2)',beta1%beta_restricted(3,2),-.35_dp,2.0e-9_dp)
    call near('restricted beta(4,1)',beta1%beta_restricted(4,1),.11872802_dp,2.0e-4_dp)
    call near('restricted beta(4,2)',beta1%beta_restricted(4,2),-1.29133089_dp,2.0e-4_dp)

    ! Cross-vector linear restriction with a nonzero right-hand side.
    single=0.0_dp
    single(1,1)=1.0_dp
    single(1,3)=-1.0_dp
    beta2=fit%lr_beta(single,[-.75_dp])
    if (beta2%status/=0) then
        print *,trim(beta2%message),beta2%iterations
        error stop 'Cross-vector beta restriction failed'
    end if
    call near('cross-vector beta LR',beta2%statistic,1.6591671129285714_dp,2.0e-4_dp)
    call near('cross-vector beta p',beta2%pvalue,.1977158161196399_dp,2.0e-5_dp)

    allfixed=0.0_dp
    do i=1,4
        allfixed(i,i)=1.0_dp
    end do
    beta3=fit%lr_beta(allfixed,[-.9_dp,.1_dp,-.4_dp,-1.2_dp])
    if (beta3%status/=0 .or. beta3%iterations/=0) error stop 'Fully fixed beta failed'
    call near('fully fixed beta LR',beta3%statistic,102.59824095735439_dp,5.0e-4_dp)

    test=fit%lr_beta(restr(1:1,1:3),[0.0_dp])
    if (test%status==0) error stop 'Wrong beta LR shape accepted'
    test=fit%lr_beta(reshape([1.0_dp,1.0_dp,0.0_dp,0.0_dp, &
                                   1.0_dp,1.0_dp,0.0_dp,0.0_dp],[2,4]),[0.0_dp,0.0_dp])
    if (test%status==0) error stop 'Dependent restrictions accepted'
    test=fit%lr_weak_exogeneity([4,4])
    if (test%status==0) error stop 'Duplicate weakly exogenous equation accepted'
    test=fit%lr_weak_exogeneity([2,3,4])
    if (test%status==0) error stop 'Insufficient adjustment-space dimension accepted'
    test=fit%lr_weak_exogeneity([0])
    if (test%status==0) error stop 'Invalid weak-exogeneity index accepted'
    ! A restricted constant is part of the stacked normalized beta vector.
    fit_ci=vecm_fit(y(:,1:3),1,1,deterministic='ci')
    if (fit_ci%status/=0) error stop 'Restricted-constant VECM failed'
    restr_ci=0.0_dp
    restr_ci(1,3)=1.0_dp  ! fourth row of stacked cointegration beta
    ci_beta=fit_ci%lr_beta(restr_ci,[.0579481826824136_dp])
    if (ci_beta%status/=0) then
        print *,trim(ci_beta%message)
        error stop 'Restricted-constant beta LR failed'
    end if
    call near('restricted constant beta LR',ci_beta%statistic,.2981594477842009_dp,3.0e-4_dp)
    call near('restricted constant beta',ci_beta%beta_restricted(4,1), &
        .0579481826824136_dp,1.0e-9_dp)

    ! The nuisance-regression sample also includes exogenous and seasonal terms.
    do i=1,n
        ex(i,1)=sin(.231_dp*real(i,dp))
    end do
    fit_seasonal=vecm_fit(y,1,2,deterministic='co',seasons=4,first_season=2,exog=ex)
    if (fit_seasonal%status/=0) error stop 'Seasonal/exogenous VECM failed'
    test=fit_seasonal%lr_weak_exogeneity([4])
    if (test%status/=0 .or. test%df/=2) error stop 'Seasonal/exog weak exogeneity failed'
    if (.not.(test%statistic>=0.0_dp .and. test%pvalue>=0.0_dp .and. &
         test%pvalue<=1.0_dp)) error stop 'Invalid seasonal/exog weak exogeneity results'
    print *, 'test_vecm_restrictions: PASS' 
contains
    subroutine near(label,got,expected,tolerance)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got
        real(dp), intent(in) :: expected
        real(dp), intent(in) :: tolerance
        if (abs(got-expected)>tolerance) then
            print *,trim(label),': got',got,' expected',expected
            error stop 'VECM restriction mismatch'
        end if
    end subroutine near
end program test_vecm_restrictions
