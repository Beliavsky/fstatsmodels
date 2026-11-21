! SPDX-License-Identifier: MIT
! v0.26.0: QR-stable VECM nuisance regressions and parameter covariances.
program test_vecm_qr_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: vecm_fit, vecm_results, vecm_status_ok
    implicit none
    integer, parameter :: dp=real64, n=280
    real(dp) :: y(n,3), exog(n,2), u,v,z,t,s1
    real(dp) :: llf_ref, beta_ref(3), alpha_ref(3)
    type(vecm_results) :: fit, scaled, duplicate
    integer :: i

    u=0.0_dp
    v=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        s1=sin(0.23_dp*t)+0.4_dp*cos(0.33_dp*t*t)
        exog(i,:)=[s1,s1+1.0e-7_dp*cos(0.31_dp*t*t)]
        u=u+0.032_dp+0.24_dp*sin(0.47_dp*t*t)+0.18_dp*cos(1.12_dp*t)+0.03_dp*s1
        v=v+0.018_dp+0.19_dp*cos(0.51_dp*t*t)+0.13_dp*sin(0.78_dp*t)
        z=0.48_dp*z+0.23_dp*sin(0.39_dp*t*t)+0.1_dp*cos(0.15_dp*t)
        y(i,:)=[u,v,0.8_dp*u-0.25_dp*v+z]
    end do

    ! SciPy reference computed using scaled least-squares and eigh; see
    ! tools/reference_vecm_qr_stability.py.  Near-collinear exogenous terms
    ! make normal-equation regression unreliable on this example.
    llf_ref=284.7717760697_dp
    beta_ref=[1.0_dp,-0.3360096224_dp,-1.2254848_dp]
    alpha_ref=[-0.01906765_dp,0.02864876_dp,0.26401924_dp]
    fit=vecm_fit(y,1,1,deterministic='co',exog=exog)
    if (fit%status/=vecm_status_ok) then
        print *, trim(fit%message)
        error stop 'Near-collinear VECM rejected'
    end if
    if (abs(fit%llf-llf_ref)>2.0e-5_dp) error stop 'QR likelihood differs from SciPy'
    if (maxval(abs(fit%beta(:,1)-beta_ref))>2.0e-5_dp) error stop 'QR beta differs from SciPy'
    if (maxval(abs(fit%alpha(:,1)-alpha_ref))>2.0e-5_dp) error stop 'QR alpha differs from SciPy'
    if (.not.all(ieee_is_finite(fit%stderr_alpha))) error stop 'Invalid QR alpha standard errors'
    if (.not.all(ieee_is_finite(fit%stderr_gamma))) error stop 'Invalid QR gamma standard errors'
    if (.not.all(ieee_is_finite(fit%short_run_cov_factor))) error stop 'Invalid QR inverse information'
    if (maxval(abs(matmul(transpose(fit%resid),exog(3:,:))))>5.0e-6_dp) &
        error stop 'Residuals are not orthogonal to exogenous predictors'

    ! Identical statistical models under a change of regressor units.
    exog(:,1)=exog(:,1)*1.0e6_dp
    exog(:,2)=exog(:,2)*1.0e-3_dp
    scaled=vecm_fit(y,1,1,deterministic='co',exog=exog)
    if (scaled%status/=vecm_status_ok) error stop 'Unit-scaled VECM rejected'
    if (abs(fit%llf-scaled%llf)>2.0e-5_dp) error stop 'QR likelihood changes with units'
    if (maxval(abs(fit%fittedvalues-scaled%fittedvalues))>2.0e-6_dp) &
        error stop 'QR predictions change with units'
    if (maxval(abs(fit%beta-scaled%beta))>2.0e-5_dp) &
        error stop 'QR cointegration changes with units'

    ! True rank deficiency must fail rather than return arbitrary coefficients.
    exog(:,1)=exog(:,1)/1.0e6_dp
    exog(:,2)=exog(:,1)
    duplicate=vecm_fit(y,1,1,deterministic='co',exog=exog)
    if (duplicate%status==vecm_status_ok) error stop 'Duplicate regressors not rejected'
    if (index(duplicate%message,'rank deficient')==0) &
        error stop 'Rank-deficient VECM did not explain the failure'

    print '(a,f16.10)', 'Independent QR reference log likelihood: ',fit%llf
    print '(a,es12.3)', 'Max unit-rescaling forecast difference: ', &
        maxval(abs(fit%fittedvalues-scaled%fittedvalues))
    print '(a)', 'test_vecm_qr_stability: PASS'
end program test_vecm_qr_stability
