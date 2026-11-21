! SPDX-License-Identifier: MIT
! v0.25.0: diagnose covariance conditioning before interpreting VECM inference.
program vecm_condition
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_covariance_diagnostics, vecm_condition_results, &
        vecm_status_ok, vecm_status_ill_conditioned
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: covariance(2,2)
    type(vecm_condition_results) :: info

    covariance=reshape([1.0_dp,0.8_dp,0.8_dp,1.0_dp],[2,2])
    info=vecm_covariance_diagnostics(covariance)
    if (info%status/=vecm_status_ok) error stop 'Unexpected non-SPD covariance'
    print '(a,es12.4)', 'Raw covariance reciprocal condition: ',info%covariance_rcond
    print '(a,es12.4)', 'Scaled correlation reciprocal condition: ',info%correlation_rcond

    covariance(1,2)=1.0_dp-1.0e-13_dp
    covariance(2,1)=covariance(1,2)
    info=vecm_covariance_diagnostics(covariance)
    if (info%status/=vecm_status_ill_conditioned) error stop 'Near-singular covariance not flagged'
    print '(a,a)', 'Near-singular warning: ',trim(info%message)
end program vecm_condition
