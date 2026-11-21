! SPDX-License-Identifier: MIT
! v0.27.0: scale-free canonical whitening and inverse-free VECM Wald tests.
program test_vecm_cholesky_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: johansen_results, vecm_results, vecm_wald_results, &
        coint_johansen, vecm_fit, vecm_status_ok
    implicit none
    integer, parameter :: dp=real64,n=240
    real(dp) :: y(n,3), scaled(n,3), duplicate(n,3), r(2,3), rs(2,3)
    real(dp) :: q(2), qs(2), z,e1,e2,e3,t
    integer :: i
    type(johansen_results) :: base, changed, invalid
    type(vecm_results) :: fit, rescaled
    type(vecm_wald_results) :: wald, wald_scaled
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
    base=coint_johansen(y,-1,1)
    if (base%status/=vecm_status_ok) error stop 'Original Johansen model failed'
    if (maxval(abs(base%eig-[.475766268628187_dp, &
        .0349874249726758_dp,.00334029806406037_dp]))>2.0e-8_dp) &
        error stop 'Johansen eigenvalues differ from Python statsmodels'

    scaled=y
    scaled(:,1)=scaled(:,1)*1.0e10_dp
    scaled(:,2)=scaled(:,2)*1.0e-10_dp
    changed=coint_johansen(scaled,-1,1)
    if (changed%status/=vecm_status_ok) error stop 'Scaled Johansen model failed'
    if (maxval(abs(base%eig-changed%eig))>1.0e-8_dp) &
        error stop 'Johansen roots depend on variable measurement units'
    if (maxval(abs(base%trace_stat-changed%trace_stat))>1.0e-6_dp) &
        error stop 'Johansen trace test depends on measurement units'

    fit=vecm_fit(y,1,1,deterministic='co')
    rescaled=vecm_fit(scaled,1,1,deterministic='co')
    if (fit%status/=vecm_status_ok .or. rescaled%status/=vecm_status_ok) &
        error stop 'Scale-aware VECM estimation failed'
    ! Determinant rescaling contributes -n_eff * log(product(scales))
    ! to the Gaussian log likelihood; here product(scales)=1.
    if (abs(fit%llf-rescaled%llf)>1.0e-6_dp) &
        error stop 'Gaussian likelihood changed under volume-preserving scaling'
    if (abs(fit%llf-8.359007747109104_dp)>1.0e-6_dp) &
        error stop 'VECM log likelihood differs from statsmodels'
    r=0.0_dp
    r(1,1)=1.0_dp
    r(1,2)=.2_dp
    r(2,2)=1.0_dp
    r(2,3)=.3_dp
    q=[.02_dp,-.1_dp]
    wald=fit%wald_alpha_joint(r,q)
    if (wald%status/=vecm_status_ok) error stop 'Original joint Wald test failed'
    if (abs(wald%statistic-316.95899077954493_dp)>1.0e-5_dp) &
        error stop 'Joint Wald test differs from independent Python calculation'
    rs=r
    rs(1,:)=r(1,:)*1.0e10_dp
    rs(2,:)=r(2,:)*1.0e-10_dp
    qs=[q(1)*1.0e10_dp,q(2)*1.0e-10_dp]
    wald_scaled=fit%wald_alpha_joint(rs,qs)
    if (wald_scaled%status/=vecm_status_ok) error stop 'Scaled Wald test failed'
    if (abs(wald_scaled%statistic-wald%statistic)>1.0e-6_dp) &
        error stop 'Joint Wald statistic changed under equivalent constraints'
    if (.not.ieee_is_finite(wald_scaled%pvalue)) &
        error stop 'Wald p-value is non-finite'

    duplicate=y
    duplicate(:,3)=duplicate(:,1)
    invalid=coint_johansen(duplicate,-1,1)
    if (invalid%status==vecm_status_ok) &
        error stop 'Exactly rank-deficient Johansen problem was accepted'
    print '(a,es13.5)', 'Johansen max scaled eigenvalue difference: ',maxval(abs(base%eig-changed%eig))
    print '(a,es13.5)', 'Wald max scaled statistic difference: ',abs(wald%statistic-wald_scaled%statistic)
    print '(a)', 'test_vecm_cholesky_stability: PASS'
end program test_vecm_cholesky_stability
