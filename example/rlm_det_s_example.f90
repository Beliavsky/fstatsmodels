! SPDX-License-Identifier: MIT
program rlm_det_s_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: rlm_det_s, rlm_det_s_results, detcov_success
    implicit none
    type(rlm_det_s_results) :: fit
    real(dp) :: x(120,3), y(120), t
    integer :: i
    do i=1,120
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(1.79_dp*t),cos(1.23_dp*t)]
        y(i)=1.0_dp+2.0_dp*x(i,2)-0.5_dp*x(i,3)+0.15_dp*sin(2.13_dp*t)
    end do
    x(111:120,2:3)=x(111:120,2:3)+10.0_dp
    y(111:120)=y(111:120)+40.0_dp
    fit=rlm_det_s(y,x,breakdown_point=0.5_dp,include_endog=.true.,maxiter=1000)
    if (fit%status/=detcov_success) error stop 'DetS regression failed'
    print *, 'coefficients:',fit%params
    print *, 'scale:',fit%scale,'converged:',fit%converged
    print *, 'outliers with zero weight:',count(fit%weights(111:120)==0.0_dp)
    print *, 'best deterministic start:',fit%idx_best,trim(fit%start_methods(fit%idx_best))
    if (fit%inference_valid) print *, 'H1 standard errors:',fit%bse
end program rlm_det_s_example
