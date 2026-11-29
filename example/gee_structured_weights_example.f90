! SPDX-License-Identifier: MIT
program gee_structured_weights_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_stationary_fit, gee_stationary_results
    implicit none
    integer, parameter :: dp=real64,n=48
    real(dp) :: y(n),x(n,2),w(n)
    integer :: groups(n),time(n),i
    type(gee_stationary_results) :: fit
    do i=1,n
        groups(i)=(i-1)/4+1
        time(i)=mod(i-1,4)
        x(i,:)=[1.0_dp,real(time(i),dp)]
        w(i)=1.0_dp+0.2_dp*real(mod(i,3),dp)
        y(i)=2.0_dp+0.35_dp*x(i,2)+0.4_dp*sin(real(groups(i),dp))+0.3_dp*cos(real(i,dp))
    end do
    fit=gee_stationary_fit(y,x,groups,time,weights=w,max_lag=2,min_eigen=0.18_dp,cov_type='bias_reduced')
    if (fit%status/=0) error stop fit%message
    if (.not.fit%bias_reduced_available) error stop 'Bias-reduced covariance unavailable'
    print '(a,2f12.6)', 'Coefficients: ',fit%params
    print '(a,2f12.6)', 'Bias-reduced SE: ',fit%bse
    print '(a,3f12.6)', 'Working lag correlations: ',fit%correlation
end program gee_structured_weights_example
