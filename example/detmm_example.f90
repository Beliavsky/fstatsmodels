! SPDX-License-Identifier: MIT
program detmm_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: cov_det_mm, cov_det_mm_results, detcov_success
    implicit none
    type(cov_det_mm_results) :: fit
    real(dp) :: x(100,2), t
    integer :: i
    do i=1,100
        t=real(i,dp)
        x(i,1)=sin(t*1.791_dp)+0.25_dp*cos(t*2.13_dp)
        x(i,2)=0.5_dp*x(i,1)+cos(t*1.23_dp)
    end do
    x(91:100,:)=x(91:100,:)+12.0_dp
    fit=cov_det_mm(x,efficiency=0.95_dp)
    if (fit%status/=detcov_success) error stop 'DetMM fit failed'
    print *, 'location:',fit%mean
    print *, 'covariance:',fit%cov
    print *, 'scale:',fit%scale,'converged:',fit%converged
    print *, 'initial S scale:',fit%initial%scale
    print *, 'tuning and normal-model location efficiency:',fit%tuning,fit%efficiency
    print *, 'outliers with zero weight:',count(fit%weights(91:100)==0.0_dp)
    print *, 'normalized loss (initial, final):',fit%initial_rho_mean,fit%rho_mean
end program
