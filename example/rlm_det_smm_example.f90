! SPDX-License-Identifier: MIT
program rlm_det_smm_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: rlm_det_smm, rlm_det_smm_results, detcov_success
    implicit none
    type(rlm_det_smm_results) :: fit, adaptive
    real(dp) :: x(120,3), y(120), t
    integer :: i
    do i=1,120
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(1.79_dp*t),cos(1.23_dp*t)]
        y(i)=1.0_dp+2.0_dp*x(i,2)-0.5_dp*x(i,3)+0.15_dp*sin(2.13_dp*t)
    end do
    x(111:120,2:3)=x(111:120,2:3)+10.0_dp
    y(111:120)=y(111:120)+40.0_dp
    fit=rlm_det_smm(y,x,breakdown_point=0.5_dp,efficiency=0.95_dp, &
        include_endog=.true.,scale_binding=.true.,s_maxiter=1000,maxiter=1000)
    if (fit%status/=detcov_success) error stop 'DetSMM regression failed'
    print *, 'coefficients:',fit%params
    print *, 'S coefficients:',fit%initial%params
    print *, 'scale:',fit%scale,'converged:',fit%converged
    print *, 'M cutoff:',fit%tuning,'efficiency:',fit%efficiency
    print *, 'outliers with zero weight:',count(fit%weights(111:120)==0.0_dp)
    if (fit%inference_valid) print *, 'H1 standard errors:',fit%bse
    adaptive=rlm_det_smm(y,x,efficiency=0.95_dp,scale_binding=.false., &
        start_params=fit%start_params,start_scale=fit%start_scale,maxiter=1000)
    if (adaptive%status/=detcov_success) error stop 'Adaptive MM regression failed'
    print *, 'adaptive attempted:',adaptive%adaptive_attempted
    print *, 'adaptive valid:',adaptive%adaptive_valid
    print *, 'adaptive selected:',adaptive%used_adaptive
    print *, 'selected scale:',adaptive%scale
end program rlm_det_smm_example
