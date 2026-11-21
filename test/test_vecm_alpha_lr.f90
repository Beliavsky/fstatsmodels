! SPDX-License-Identifier: MIT
! Numerical references from tools/reference_vecm_alpha_lr.py (statsmodels/SciPy).
program test_vecm_alpha_lr
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260, k=4
    real(dp) :: y(n,k), ex(n,1), u, v, z3, z4, t, e1, e2, e3, e4
    real(dp) :: restr(2,8), target(2), wrong(2,7), dependent(2,8), same(1,8)
    integer :: i
    type(vecm_results) :: fit, seasonal, with_inside
    type(vecm_lr_results) :: lr, weak, baseline
    type(vecm_lr_bootstrap_results) :: boot, again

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

    ! Restrict only the first column of alpha(4,:), unlike weak exogeneity.
    lr=fit%lr_alpha_coefficients([4],[1],[0.0_dp])
    if (lr%status/=0 .or. lr%df/=1) error stop 'Individual alpha LR failed'
    call near('single alpha LR',lr%statistic,2.88128768062_dp,2.0e-4_dp)
    call near('single alpha p',lr%pvalue,.0896143332534_dp,2.0e-6_dp)
    call near('single alpha estimate',lr%alpha_restricted(4,1),0.0_dp,2.0e-10_dp)

    ! Selected coefficients in different columns, with a nonzero null value.
    lr=fit%lr_alpha_coefficients([4,2],[1,2],[0.0_dp,-.10_dp])
    if (lr%status/=0 .or. lr%df/=2) error stop 'Multiple alpha LR failed'
    call near('two alpha LR',lr%statistic,8.13492181919_dp,3.0e-4_dp)
    call near('two alpha p',lr%pvalue,.0171208046362_dp,3.0e-6_dp)
    call near('target alpha(2,2)',lr%alpha_restricted(2,2),-.10_dp,2.0e-10_dp)

    ! A cross-equation, cross-vector affine restriction not representable by
    ! common loading subspaces, with full beta re-optimization.
    restr=0.0_dp
    restr(1,4)=1.0_dp
    restr(2,2)=1.0_dp
    restr(2,8)=1.0_dp
    target=[0.0_dp,-.10_dp]
    lr=fit%lr_alpha(restr,target)
    if (lr%status/=0 .or. lr%df/=2) then
        print *, trim(lr%message), lr%iterations
        error stop 'General alpha LR failed'
    end if
    call near('mixed alpha LR',lr%statistic,35.60546248009_dp,3.0e-4_dp)
    call near('mixed alpha p',lr%pvalue,1.85512022245e-8_dp,3.0e-10_dp)
    if (any(abs(matmul(restr,reshape(lr%alpha_restricted,[8]))-target)>1.0e-9_dp)) &
        error stop 'General alpha constraints violated'

    ! If both entries of a loading row are zero, the result must equal the
    ! exact weak-exogeneity LR test computed by a separate eigenproblem.
    weak=fit%lr_weak_exogeneity([4])
    lr=fit%lr_alpha_coefficients([4,4],[1,2],[0.0_dp,0.0_dp])
    if (lr%status/=0 .or. weak%status/=0) error stop 'Weak-exogeneity equivalent failed'
    call near('alpha LR versus weak exogeneity',lr%statistic,weak%statistic,3.0e-4_dp)

    same=0.0_dp
    same(1,4)=1.0_dp
    baseline=fit%lr_alpha(same,[fit%alpha(4,1)])
    if (baseline%status/=0 .or. abs(baseline%statistic)>2.0e-5_dp) &
        error stop 'Null matching the MLE should have zero LR'

    ! Independent Python/SciPy restricted-null bootstrap with Park--Miller RNG.
    boot=fit%lr_alpha_bootstrap(restr,target,12,seed=429)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'General alpha LR bootstrap failed'
    end if
    if (boot%successful/=12 .or. boot%replications/=12) error stop 'Missing LR bootstrap draws'
    call near('bootstrap observed LR',boot%observed%statistic,35.60546248009_dp,3.0e-4_dp)
    call near('bootstrap p',boot%pvalue,1.0_dp/13.0_dp,1.0e-12_dp)
    call near('bootstrap q95',boot%critical_values(2),6.114558571924_dp,2.0e-4_dp)
    call near('bootstrap first',boot%statistics(1),.858947088276_dp,2.0e-4_dp)
    call near('bootstrap last',boot%statistics(12),6.211997445688_dp,2.0e-4_dp)
    again=fit%lr_alpha_bootstrap(restr,target,12,seed=429)
    if (again%status/=0) error stop 'Repeated bootstrap failed'
    if (any(again%statistics/=boot%statistics)) error stop 'Bootstrap seed is not reproducible'

    ! Failure paths: invalid dimensions, dependent constraints, duplicates,
    ! invalid bootstrap settings and nonconvergence at a one-step limit.
    wrong=0.0_dp
    lr=fit%lr_alpha(wrong,target)
    if (lr%status==0) error stop 'Invalid alpha restriction shape accepted'
    dependent(1,:)=restr(1,:)
    dependent(2,:)=restr(1,:)
    lr=fit%lr_alpha(dependent,target)
    if (lr%status==0) error stop 'Dependent alpha restriction accepted'
    lr=fit%lr_alpha_coefficients([4,4],[1,1],[0.0_dp,0.0_dp])
    if (lr%status==0) error stop 'Duplicate alpha coefficient accepted'
    lr=fit%lr_alpha_coefficients([5],[1],[0.0_dp])
    if (lr%status==0) error stop 'Out-of-range alpha coefficient accepted'
    lr=fit%lr_alpha(restr,target,maxiter=1)
    if (lr%status==0) error stop 'Nonconvergent alpha LR optimizer accepted'
    again=fit%lr_alpha_bootstrap(restr,target,9,seed=429)
    if (again%status==0) error stop 'Too few bootstrap draws accepted'
    again=fit%lr_alpha_bootstrap(restr,target,12,significance=1.0_dp,seed=429)
    if (again%status==0) error stop 'Invalid bootstrap significance accepted'
    again=fit%lr_alpha_bootstrap(dependent,target,12,seed=429)
    if (again%status==0) error stop 'Dependent bootstrap restrictions accepted'

    seasonal=vecm_fit(y,1,2,deterministic='co',seasons=4,first_season=2,exog=ex)
    if (seasonal%status/=0) error stop 'Seasonal/exogenous VECM failed'
    lr=seasonal%lr_alpha_coefficients([4],[1],[0.0_dp])
    if (lr%status/=0) error stop 'Seasonal alpha LR failed'
    call near('seasonal alpha LR',lr%statistic,3.01377912753_dp,3.0e-4_dp)

    ! Restricted cointegrating intercept adds beta coordinates but does not
    ! change the k*r shape of the alpha restriction matrix.
    with_inside=vecm_fit(y(:,1:3),1,1,deterministic='ci')
    if (with_inside%status/=0) error stop 'Restricted-intercept VECM failed'
    lr=with_inside%lr_alpha_coefficients([3],[1],[0.0_dp])
    if (lr%status/=0) then
        print *, trim(lr%message)
        error stop 'Restricted-intercept alpha LR failed'
    end if
    if (lr%statistic<0.0_dp .or. lr%pvalue<0.0_dp .or. lr%pvalue>1.0_dp) &
        error stop 'Invalid restricted-intercept LR'

    print *, 'test_vecm_alpha_lr: PASS'
contains
    subroutine near(label,got,expected,tolerance)
        character(len=*), intent(in) :: label          !! name of numerical check
        real(dp), intent(in) :: got                     !! Fortran value
        real(dp), intent(in) :: expected                !! independent Python value
        real(dp), intent(in) :: tolerance               !! maximum absolute error
        if (abs(got-expected)>tolerance) then
            print *,trim(label),': got ',got,' expected ',expected
            error stop 'VECM alpha LR numerical mismatch'
        end if
    end subroutine near
end program test_vecm_alpha_lr
