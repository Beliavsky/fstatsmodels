! SPDX-License-Identifier: MIT
! v0.25.0: scale-aware covariance condition estimates and LR diagnostics.
program test_vecm_condition
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results, &
        vecm_covariance_diagnostics, vecm_condition_results, &
        vecm_status_ok, vecm_status_invalid, vecm_status_not_spd, &
        vecm_status_ill_conditioned, vecm_status_optimizer_failed
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: a(2,2), y(n,4), t, u,v,z3,z4,e1,e2,e3,e4
    real(dp) :: coupled(2,12), q(2), expected_raw, expected_corr
    type(vecm_condition_results) :: info, changed
    type(vecm_results) :: fit
    type(vecm_lr_results) :: lr, invalid
    integer :: i

    if (vecm_status_ok/=0 .or. vecm_status_invalid/=1 .or. &
        vecm_status_not_spd/=2 .or. vecm_status_ill_conditioned/=3 .or. &
        vecm_status_optimizer_failed/=4) error stop 'Status constants changed'

    a=reshape([4.0_dp,1.2_dp,1.2_dp,9.0_dp],[2,2])
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_ok) error stop 'SPD covariance rejected'
    ! Independent NumPy cond(a, 1) and cond(diag^-1/2 a diag^-1/2,1).
    expected_raw=(4.0_dp*9.0_dp-1.2_dp**2)/(9.0_dp+1.2_dp)**2
    expected_corr=(1.0_dp-0.2_dp)/(1.0_dp+0.2_dp)
    if (abs(info%covariance_rcond-expected_raw)>2.0e-13_dp) &
        error stop 'Raw covariance rcond differs from reference'
    if (abs(info%correlation_rcond-expected_corr)>2.0e-13_dp) &
        error stop 'Correlation rcond differs from reference'
    if (info%minimum_scaled_pivot<=0.0_dp .or. info%minimum_scaled_pivot>1.0_dp) &
        error stop 'Invalid Cholesky pivot diagnostic'

    ! Units alone should not cause false near-singularity failure.
    a=0.0_dp
    a(1,1)=1.0e-10_dp
    a(2,2)=1.0e10_dp
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_ok) error stop 'Unit-scale-only covariance rejected'
    if (info%covariance_rcond>1.0e-18_dp) error stop 'Raw condition diagnostic unexpectedly large'
    if (abs(info%correlation_rcond-1.0_dp)>1.0e-12_dp) &
        error stop 'Scaling should produce identity correlation'
    a=reshape([1.0_dp,1.0_dp-1.0e-13_dp,1.0_dp-1.0e-13_dp,1.0_dp],[2,2])
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_ill_conditioned) &
        error stop 'Near-singular covariance not identified'
    if (info%correlation_rcond<=0.0_dp .or. info%correlation_rcond>=1.0e-12_dp) &
        error stop 'Unexpected near-singular condition estimate'
    changed=vecm_covariance_diagnostics(a,min_rcond=1.0e-15_dp)
    if (changed%status/=vecm_status_ok) error stop 'Explicit tolerance not applied'
    a=1.0_dp
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_not_spd) error stop 'Singular matrix accepted'
    a(1,1)=-1.0_dp
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_not_spd) error stop 'Indefinite matrix accepted'
    a=0.0_dp
    a(1,1)=1.0_dp
    a(2,2)=1.0_dp
    a(1,2)=0.2_dp
    info=vecm_covariance_diagnostics(a)
    if (info%status/=vecm_status_invalid) error stop 'Nonsymmetric covariance accepted'
    a(2,1)=0.2_dp
    info=vecm_covariance_diagnostics(a,min_rcond=-1.0_dp)
    if (info%status/=vecm_status_invalid) error stop 'Bad tolerance accepted'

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
    end do
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=vecm_status_ok) error stop 'Baseline VECM fit failed'
    info=vecm_covariance_diagnostics(fit%sigma_u)
    if (info%status/=vecm_status_ok) error stop 'Fitted residual covariance invalid'
    if (abs(fit%correlation_rcond-info%correlation_rcond)>1.0e-13_dp) &
        error stop 'VECM did not record covariance diagnostics'
    if (abs(fit%covariance_rcond-info%covariance_rcond)>1.0e-13_dp) &
        error stop 'VECM raw covariance condition mismatch'
    coupled=0.0_dp
    coupled(1,4)=1.0_dp
    coupled(1,12)=1.0_dp
    coupled(2,2)=1.0_dp
    coupled(2,8)=1.0_dp
    coupled(2,9)=0.1_dp
    q=[-1.1_dp,-0.2_dp]
    lr=fit%lr_joint_linear(coupled,q,nstarts=2)
    if (lr%status/=vecm_status_ok) then
        print *, trim(lr%message)
        error stop 'Constrained LR failed'
    end if
    if (abs(lr%statistic-24.84966553265_dp)>4.0e-4_dp) &
        error stop 'Regression LR statistic changed'
    if (lr%restricted_correlation_rcond<=0.0_dp .or. &
        lr%restricted_correlation_rcond>1.0_dp) error stop 'Missing restricted condition estimate'
    if (lr%restricted_covariance_rcond<=0.0_dp) &
        error stop 'Missing raw restricted condition estimate'
    invalid=fit%lr_joint_linear(coupled,q,nstarts=0)
    if (invalid%status/=vecm_status_invalid) error stop 'Invalid LR status wrong'
    print '(a,es12.4,a,es12.4)', 'VECM scaled rcond ',fit%correlation_rcond, &
        ', restricted ',lr%restricted_correlation_rcond
    print *, 'test_vecm_condition: PASS'
end program test_vecm_condition
