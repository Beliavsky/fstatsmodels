! SPDX-License-Identifier: MIT
! v0.22.0: restricted-null bootstrap of fully coupled alpha/beta LR tests.
program test_vecm_joint_linear_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4), x(n,1), t, u, v, z3, z4, e1, e2, e3, e4
    real(dp) :: coupled(2,12), qcoupled(2), ra(1,8), rb(1,4), qa(1), qb(1)
    real(dp) :: badrows(2,12), failcols(2,11)
    type(vecm_results) :: fit, seasonal
    type(vecm_lr_results) :: observed
    type(vecm_lr_bootstrap_results) :: boot, repeat, separate, bad
    integer :: i

    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=0.29_dp*sin(0.33_dp*t*t)+0.20_dp*cos(0.91_dp*t)+0.12_dp*sin(0.07_dp*t)
        e2=0.29_dp*cos(0.38_dp*t*t)+0.25_dp*sin(0.72_dp*t)+0.07_dp*cos(0.081_dp*t)
        e3=0.20_dp*sin(0.69_dp*t*t)+0.27_dp*cos(1.07_dp*t)+0.13_dp*cos(0.12_dp*t)
        e4=0.22_dp*cos(0.55_dp*t*t)+0.18_dp*sin(0.93_dp*t)+0.16_dp*sin(0.16_dp*t)
        u=u+0.02_dp+e1
        v=v+0.015_dp+e2
        z3=0.48_dp*z3+e3
        z4=0.65_dp*z4+e4
        y(i,:)=[u,v,0.9_dp*u+0.1_dp*v+z3,-0.25_dp*u+0.7_dp*v+z4]
        x(i,1)=sin(0.231_dp*t)
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fit failed'
    coupled=0.0_dp
    coupled(1,4)=1.0_dp
    coupled(1,12)=1.0_dp
    coupled(2,2)=1.0_dp
    coupled(2,8)=1.0_dp
    coupled(2,9)=0.1_dp
    qcoupled=[-1.1_dp,-0.2_dp]
    observed=fit%lr_joint_linear(coupled,qcoupled)
    if (observed%status/=0) error stop 'Observed coupled likelihood-ratio fit failed'
    call near('Observed coupled LR',observed%statistic,24.84966553265_dp,3.0e-4_dp)

    boot=fit%lr_joint_linear_bootstrap(coupled,qcoupled,12,seed=429)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Coupled restricted-null bootstrap failed'
    end if
    if (boot%successful/=12 .or. boot%observed%df/=2) error stop 'Coupled bootstrap counts/df'
    if (abs(boot%observed%statistic-observed%statistic)>1.0e-6_dp) &
        error stop 'Coupled observed LR changed'
    if (boot%critical_value/=boot%critical_values(2)) error stop '95% quantile mismatch'
    call near('Coupled bootstrap #1',boot%statistics(1),0.04672474_dp,2.0e-4_dp)
    call near('Coupled bootstrap #2',boot%statistics(2),9.44857828_dp,2.0e-4_dp)
    call near('Coupled bootstrap #12',boot%statistics(12),3.37238715_dp,2.0e-4_dp)
    call near('Coupled bootstrap p-value',boot%pvalue,1.0_dp/13.0_dp,1.0e-12_dp)
    call near('Coupled bootstrap q95',boot%critical_value,8.28525098_dp,2.0e-4_dp)
    if (size(boot%statistics)/=12) error stop 'Missing bootstrap draws'
    if (any(boot%statistics<0.0_dp)) error stop 'Negative bootstrap statistic'
    print '(a,*(f13.7,1x))','Coupled bootstrap statistics: ',boot%statistics
    print '(a,f15.9,a,f15.9)','Coupled bootstrap p=',boot%pvalue, ' q95=',boot%critical_value

    repeat=fit%lr_joint_linear_bootstrap(coupled,qcoupled,12,seed=429)
    if (repeat%status/=0) error stop 'Repeated coupled bootstrap failed'
    if (any(repeat%statistics/=boot%statistics)) error stop 'Coupled bootstrap is not reproducible'
    bad=fit%lr_joint_linear_bootstrap(coupled,qcoupled,9,seed=429)
    if (bad%status==0) error stop 'Accepted too few replications'
    bad=fit%lr_joint_linear_bootstrap(coupled,qcoupled,12,significance=1.0_dp)
    if (bad%status==0) error stop 'Accepted invalid significance'
    bad=fit%lr_joint_linear_bootstrap(coupled,qcoupled,12,maxiter=0)
    if (bad%status==0) error stop 'Accepted invalid optimizer limit'
    failcols=coupled(:,1:11)
    bad=fit%lr_joint_linear_bootstrap(failcols,qcoupled,12)
    if (bad%status==0) error stop 'Accepted wrong coupled restriction width'
    badrows(1,:)=coupled(1,:)
    badrows(2,:)=coupled(1,:)
    bad=fit%lr_joint_linear_bootstrap(badrows,qcoupled,12)
    if (bad%status==0) error stop 'Accepted dependent coupled restrictions'

    ra=0.0_dp
    rb=0.0_dp
    ra(1,4)=1.0_dp
    rb(1,4)=1.0_dp
    qa=[0.0_dp]
    qb=[-1.1_dp]
    ! Multiple deterministic starts keep all refits converged across compilers.
    separate=fit%lr_alpha_beta_bootstrap(ra,qa,rb,qb,10,seed=617,nstarts=4)
    if (separate%status/=0) then
        print *, trim(separate%message)
        error stop 'Separate alpha/beta restricted-null bootstrap failed'
    end if
    if (separate%successful/=10 .or. separate%observed%df/=2) &
        error stop 'Separate alpha/beta bootstrap counts/df'
    call near('Observed separate LR',separate%observed%statistic,8.08549457775_dp,3.0e-4_dp)
    call near('Separate bootstrap #1',separate%statistics(1),5.49582977_dp,2.0e-4_dp)
    call near('Separate bootstrap #6',separate%statistics(6),17.23306068_dp,2.0e-4_dp)
    call near('Separate bootstrap #10',separate%statistics(10),2.03085258_dp,2.0e-4_dp)
    call near('Separate bootstrap p-value',separate%pvalue,4.0_dp/11.0_dp,1.0e-12_dp)
    call near('Separate bootstrap q95',separate%critical_value,15.89399455_dp,2.0e-4_dp)
    print '(a,*(f13.7,1x))','Separate bootstrap statistics: ',separate%statistics
    print '(a,f15.9,a,f15.9)','Separate bootstrap p=',separate%pvalue, &
        ' q95=',separate%critical_value
    bad=fit%lr_alpha_beta_bootstrap(ra(:,1:7),qa,rb,qb,10)
    if (bad%status==0) error stop 'Accepted incorrect alpha restriction width'
    bad=fit%lr_alpha_beta_bootstrap(ra,qa,rb(:,1:3),qb,10)
    if (bad%status==0) error stop 'Accepted incorrect beta restriction width'
    bad=fit%lr_alpha_beta_bootstrap(ra,qa,rb,qb,9)
    if (bad%status==0) error stop 'Accepted too few separate bootstrap draws'

    seasonal=vecm_fit(y,1,2,deterministic='co',seasons=4,first_season=2,exog=x)
    if (seasonal%status/=0) error stop 'Seasonal/exogenous VECM fitting failed'
    bad=seasonal%lr_joint_linear_bootstrap(coupled,qcoupled,10,seed=331)
    if (bad%status/=0) then
        print *,trim(bad%message)
        error stop 'Seasonal/exogenous coupled bootstrap failed'
    end if
    if (bad%successful<5) error stop 'Too few successful seasonal simulations'
    print *, 'test_vecm_joint_linear_bootstrap: PASS'
contains
    subroutine near(label,got,expected,tolerance)
        character(len=*), intent(in) :: label             !! test quantity
        real(dp), intent(in) :: got                       !! calculated value
        real(dp), intent(in) :: expected                  !! reference value
        real(dp), intent(in) :: tolerance                 !! absolute error allowed
        if (abs(got-expected)>tolerance) then
            print *,trim(label),got,expected
            error stop 'Coupled bootstrap numerical mismatch'
        end if
    end subroutine near
end program test_vecm_joint_linear_bootstrap
