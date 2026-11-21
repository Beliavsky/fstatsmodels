! SPDX-License-Identifier: MIT
! v0.29: inverse-free VECM whiteness and QR-based basis checks.
program test_vecm_projection_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, &
        vecm_residual_test_results, vecm_status_ok
    implicit none
    integer, parameter :: dp=real64, n=240, k=3
    real(dp) :: y(n,k), z,e1,e2,e3,t
    real(dp) :: units(k),h(3,2),hs(3,2),g(3,2),gs(3,2)
    real(dp) :: white0,adjusted0,normal0
    integer :: i,j
    type(vecm_results) :: fit,altered
    type(vecm_lr_results) :: base,scaled
    type(vecm_residual_test_results) :: diag

    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.31_dp*sin(.39_dp*t*t)+.27_dp*cos(1.21_dp*t)+.12_dp*sin(.19_dp*t)
        e2=.19_dp*sin(.71_dp*t*t)+.31_dp*cos(.71_dp*t)+.16_dp*sin(1.1_dp*t)
        e3=.29_dp*cos(.57_dp*t*t)+.27_dp*sin(.99_dp*t)+.11_dp*cos(1.23_dp*t*t)
        z=.65_dp*z+e2
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.035_dp+e1
        y(i,2)=.75_dp*y(i,1)+z
        y(i,3)=y(i,3)+.022_dp+e3+.13_dp*e1
    end do
    fit=vecm_fit(y,1,1,deterministic='co')
    if (fit%status/=vecm_status_ok) error stop 'VECM fit failed'

    diag=fit%test_whiteness(8)
    if (diag%status/=vecm_status_ok) error stop 'Original whiteness failed'
    white0=diag%statistic
    if (abs(white0-241.593196606551345_dp)>2.0e-5_dp) &
        error stop 'White statistic disagrees with statsmodels'
    diag=fit%test_whiteness(8,adjusted=.true.)
    if (diag%status/=vecm_status_ok) error stop 'Original adjusted whiteness failed'
    adjusted0=diag%statistic
    if (abs(adjusted0-246.759613069533401_dp)>2.0e-5_dp) &
        error stop 'Adjusted white statistic disagrees with statsmodels'
    diag=fit%test_normality()
    if (diag%status/=vecm_status_ok) error stop 'Original normality failed'
    normal0=diag%statistic
    if (abs(normal0-10.2791833563496322_dp)>2.0e-5_dp) &
        error stop 'Normality differs from statsmodels'

    ! These changes of measurement units should leave both diagnostics
    ! invariant; the old normal-equation trace path formed Sigma^-1.
    altered=fit
    units=[1.0e10_dp,1.0e-10_dp,1.0e5_dp]
    do i=1,k
        altered%resid(:,i)=fit%resid(:,i)*units(i)
        do j=1,k
            altered%sigma_u(i,j)=fit%sigma_u(i,j)*units(i)*units(j)
        end do
    end do
    diag=altered%test_whiteness(8)
    if (diag%status/=vecm_status_ok) error stop 'Rescaled whiteness failed'
    if (abs(diag%statistic-white0)>1.0e-6_dp) &
        error stop 'Whiteness depends on residual units'
    diag=altered%test_whiteness(8,adjusted=.true.)
    if (diag%status/=vecm_status_ok) error stop 'Rescaled adjusted whiteness failed'
    if (abs(diag%statistic-adjusted0)>1.0e-6_dp) &
        error stop 'Adjusted whiteness depends on residual units'
    diag=altered%test_normality()
    if (diag%status/=vecm_status_ok) error stop 'Rescaled normality failed'
    if (abs(diag%statistic-normal0)>1.0e-6_dp) &
        error stop 'Normality depends on residual units'
    if (.not.ieee_is_finite(diag%pvalue)) error stop 'Nonfinite normality p-value'

    ! Basis column rescaling must not alter the LR hypothesis.
    h=reshape([1.0_dp,.3_dp,0.0_dp, &
               .2_dp,1.0_dp,0.0_dp],shape(h))
    hs=h
    hs(:,1)=h(:,1)*1.0e10_dp
    hs(:,2)=h(:,2)*1.0e-10_dp
    base=fit%lr_coint_space(h)
    scaled=fit%lr_coint_space(hs)
    if (base%status/=vecm_status_ok .or. scaled%status/=vecm_status_ok) &
        error stop 'Cointegration-space LR failed'
    if (abs(base%statistic-scaled%statistic)>1.0e-6_dp) &
        error stop 'Cointegration-space LR depends on basis units'
    hs(:,2)=hs(:,1)*(1.0_dp+1.0e-14_dp)
    scaled=fit%lr_coint_space(hs)
    if (scaled%status==vecm_status_ok) error stop 'Dependent cointegration basis accepted'

    g=reshape([1.0_dp,.3_dp,0.0_dp, &
               .2_dp,1.0_dp,0.0_dp],shape(g))
    gs=g
    gs(:,1)=g(:,1)*1.0e10_dp
    gs(:,2)=g(:,2)*1.0e-10_dp
    base=fit%lr_adjustment_space(g)
    scaled=fit%lr_adjustment_space(gs)
    if (base%status/=vecm_status_ok .or. scaled%status/=vecm_status_ok) &
        error stop 'Adjustment-space LR failed'
    if (abs(base%statistic-scaled%statistic)>1.0e-6_dp) &
        error stop 'Adjustment-space LR depends on basis units'
    gs(:,2)=gs(:,1)*(1.0_dp+1.0e-14_dp)
    scaled=fit%lr_adjustment_space(gs)
    if (scaled%status==vecm_status_ok) error stop 'Dependent adjustment basis accepted'

    ! Exclude near-singular residual covariance instead of returning
    ! misleading multivariate white-noise p-values.
    altered=fit
    altered%sigma_u(1,2)=sqrt(fit%sigma_u(1,1)*fit%sigma_u(2,2))*(1.0_dp-1.0e-14_dp)
    altered%sigma_u(2,1)=altered%sigma_u(1,2)
    diag=altered%test_whiteness(8)
    if (diag%status==vecm_status_ok) error stop 'Degenerate covariance accepted'

    print '(a,es16.8)', 'Original portmanteau statistic: ',white0
    print '(a,es16.8)', 'Adjusted portmanteau statistic: ',adjusted0
    print '(a,es16.8)', 'Original multivariate normality statistic: ',normal0
    print '(a)', 'test_vecm_projection_stability: PASS'
end program test_vecm_projection_stability
