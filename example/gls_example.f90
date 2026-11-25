! SPDX-License-Identifier: MIT
! Generalized least squares with an AR(1)-correlated observation covariance.
program gls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gls_fit, gls_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=14
    real(dp) :: y(n), x(n,1), covariance(n,n), prediction(3,1)
    real(dp), allocatable :: forecast(:)
    type(gls_results) :: fit
    integer :: i,j

    do i=1,n
        x(i,1)=-1.0_dp+2.0_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=1.5_dp+2.2_dp*x(i,1)+0.2_dp*sin(2.0_dp*real(i,dp))
        do j=1,n
            covariance(i,j)=0.5_dp**abs(i-j)
        end do
    end do
    fit=gls_fit(y,x,covariance,add_intercept=.true.)
    if (fit%status/=0) error stop 'GLS fit unsuccessful'
    prediction(:,1)=[-0.5_dp,0.0_dp,0.5_dp]
    forecast=fit%predict(prediction)
    print '(a,2f12.6)', 'GLS intercept and slope:',fit%params
    print '(a,2f12.6)', 'GLS standard errors:    ',fit%bse
    print '(a,f14.6)', 'Gaussian log likelihood:',fit%llf
    print '(a,3f12.6)', 'Predictions:             ',forecast
    if (abs(fit%params(1)-1.5_dp)>0.3_dp) error stop 'Unexpected GLS intercept'
    if (abs(fit%params(2)-2.2_dp)>0.3_dp) error stop 'Unexpected GLS slope'
end program gls_example
