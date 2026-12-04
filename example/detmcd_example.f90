! SPDX-License-Identifier: MIT
program detmcd_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: cov_det_mcd, cov_det_mcd_results, detcov_success
    implicit none
    real(dp) :: x(80,2), classical(2)
    type(cov_det_mcd_results) :: fit
    integer :: i
    do i=1,80
        x(i,1)=sin(real(i,dp)*1.37_dp)
        x(i,2)=0.6_dp*x(i,1)+cos(real(i,dp)*0.79_dp)
    end do
    x(71:80,:)=x(71:80,:)+15.0_dp
    classical=sum(x,dim=1)/real(size(x,1),dp)
    fit=cov_det_mcd(x,h=56)
    if (fit%status/=detcov_success) error stop 'DetMCD estimation failed'
    print *, 'Classical mean:', classical
    print *, 'Robust mean:',fit%mean
    print *, 'Robust covariance:',fit%cov
    print *, 'Chosen start:',trim(fit%method), 'converged:',fit%converged
    print *, 'Retained after reweighting:',count(fit%inlier)
    if (any(fit%inlier(71:80))) error stop 'Outliers were not rejected'
end program detmcd_example
