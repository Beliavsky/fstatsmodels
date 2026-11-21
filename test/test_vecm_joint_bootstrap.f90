! v0.19.0: null-constrained bootstrap of joint alpha/beta LR and sparse alpha Wald.
program test_vecm_joint_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results, vecm_wald_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 260
    real(dp) :: y(n,4), ex(n,1), t, u, v, z3, z4, e1, e2, e3, e4
    real(dp) :: g(4,3), rb(2,4), q(2), ident(4,4)
    real(dp) :: ralpha(2,8)
    integer :: i
    type(vecm_results) :: fit, fitex
    type(vecm_lr_bootstrap_results) :: boot, repeat, bad
    type(vecm_wald_results) :: w1, w2, w3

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
    if (fit%status/=0) error stop 'Initial VECM fit failed'
    g=0.0_dp
    g(1,1)=1.0_dp
    g(2,2)=1.0_dp
    g(3,3)=1.0_dp
    rb=0.0_dp
    rb(1,1)=1.0_dp
    rb(2,3)=1.0_dp
    q=[-1.05_dp,-.35_dp]

    boot=fit%lr_joint_bootstrap(g,rb,q,12,seed=429)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Joint bootstrap failed'
    end if
    if (boot%successful/=12 .or. boot%observed%df/=4) error stop 'Bootstrap draw count/df mismatch'
    if (abs(boot%observed%statistic-20.55438464765_dp)>3.0e-4_dp) error stop 'Observed LR mismatch'
    call near('first joint LR resample',boot%statistics(1),8.30557072_dp,4.0e-4_dp)
    call near('last joint LR resample',boot%statistics(12),12.83727022_dp,4.0e-4_dp)
    call near('joint bootstrap q95',boot%critical_values(2),10.97531554_dp,4.0e-4_dp)
    call near('joint bootstrap p-value',boot%pvalue,1.0_dp/13.0_dp,1.0e-12_dp)
    if (abs(boot%critical_value-boot%critical_values(2))>1.0e-12_dp) &
        error stop 'Wrong 95-percent critical value'
    repeat=fit%lr_joint_bootstrap(g,rb,q,12,seed=429)
    if (repeat%status/=0) error stop 'Repeat bootstrap failed'
    if (any(repeat%statistics/=boot%statistics)) error stop 'Bootstrap is not reproducible'
    if (any(boot%statistics < 0.0_dp)) error stop 'Negative bootstrap LR statistic'
    bad=fit%lr_joint_bootstrap(g,rb,q,9,seed=429)
    if (bad%status==0) error stop 'Accepted fewer than 10 replications'
    bad=fit%lr_joint_bootstrap(g,rb,q,12,significance=1.0_dp,seed=429)
    if (bad%status==0) error stop 'Accepted invalid significance'
    bad=fit%lr_joint_bootstrap(g,rb(:,1:3),q,12,seed=429)
    if (bad%status==0) error stop 'Accepted invalid beta restriction shape'

    ident=0.0_dp
    do i=1,4
        ident(i,i)=1.0_dp
    end do
    bad=fit%lr_joint_bootstrap(ident,rb,q,12,seed=429)
    if (bad%status/=0) then
        print *, trim(bad%message)
        error stop 'Beta-only bootstrap via joint routine failed'
    end if
    if (bad%observed%df/=2) error stop 'Beta-only degrees of freedom mismatch'

    ralpha=0.0_dp
    ralpha(1,4)=1.0_dp
    ralpha(2,6)=1.0_dp
    w1=fit%wald_alpha_joint(ralpha,[0.0_dp,-.4_dp])
    w2=fit%wald_alpha_coefficients([4,2],[1,2],[0.0_dp,-.4_dp])
    if (w1%status/=0 .or. w2%status/=0) error stop 'Sparse alpha Wald failed'
    if (abs(w1%statistic-w2%statistic)>1.0e-10_dp) error stop 'Sparse alpha Wald discrepancy'
    w3=fit%wald_alpha_coefficients([4,4],[1,1])
    if (w3%status==0) error stop 'Accepted duplicate alpha coefficients'
    w3=fit%wald_alpha_coefficients([0],[1])
    if (w3%status==0) error stop 'Accepted invalid alpha index'
    w3=fit%wald_alpha_coefficients([4],[3])
    if (w3%status==0) error stop 'Accepted invalid alpha column'
    w3=fit%wald_alpha_coefficients([4],[1],q=[0.0_dp,1.0_dp])
    if (w3%status==0) error stop 'Accepted inconsistent null values'
    w3=fit%wald_alpha_coefficients([4],[1])
    if (w3%status/=0) error stop 'Default zero-valued alpha test failed'

    fitex=vecm_fit(y,1,2,deterministic='co',exog=ex,seasons=4,first_season=2)
    if (fitex%status/=0) error stop 'Seasonal/exogenous VECM fit failed'
    bad=fitex%lr_joint_bootstrap(g,rb,q,10,seed=152)
    if (bad%status/=0) then
        print *, trim(bad%message)
        error stop 'Seasonal/exogenous joint bootstrap failed'
    end if
    if (bad%successful<5) error stop 'Insufficient successful seasonal refits'
    print *, 'test_vecm_joint_bootstrap: PASS'
contains
    subroutine near(label, got, expected, tolerance)
        character(len=*), intent(in) :: label       !! name of compared quantity
        real(dp), intent(in) :: got                   !! computed value
        real(dp), intent(in) :: expected              !! independent reference
        real(dp), intent(in) :: tolerance             !! absolute tolerance
        if (abs(got-expected)>tolerance) then
            print *, label,got,expected
            error stop 'Joint bootstrap reference mismatch'
        end if
    end subroutine near
end program test_vecm_joint_bootstrap
