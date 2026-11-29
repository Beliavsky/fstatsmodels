! SPDX-License-Identifier: MIT
program gee_weighted_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64, n=30
    real(dp) :: x(n,2),y(n),weights(n)
    integer :: groups(n),i
    type(gee_results) :: fit
    do i=1,n
        groups(i)=1+(i-1)/5
        x(i,:)=[1.0_dp,real(mod(i,5),dp)]
        y(i)=0.8_dp+0.2_dp*x(i,2)+0.5_dp*sin(real(groups(i),dp))+0.2_dp*cos(real(i,dp))
        weights(i)=1.0_dp+0.2_dp*real(mod(i,3),dp)
    end do
    fit=gee_fit(y,x,groups,weights=weights,cov_struct='exchangeable',cov_type='bias_reduced')
    if (fit%status/=0) error stop fit%message
    if (.not.fit%bias_reduced_available) error stop 'Bias-reduced covariance unavailable'
    print *, 'Coefficients:',fit%params
    print *, 'Standard errors:',fit%bse
    print *, 'Working correlation:',fit%dep_params
end program gee_weighted_example
