! SPDX-License-Identifier: MIT
program gee_bias_reduced_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64,n=48
    type(gee_results) :: fit
    real(dp) :: x(n,2),y(n),t
    integer :: i,groups(n)
    do i=1,n
        groups(i)=1+(i-1)/6
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.21_dp*t)]
        y(i)=1.0_dp+0.6_dp*x(i,2)+0.4_dp*cos(real(groups(i),dp))+0.2_dp*sin(0.91_dp*t)
    end do
    fit=gee_fit(y,x,groups,cov_struct='exchangeable',cov_type='bias_reduced')
    if (fit%status/=0) error stop fit%message
    if (.not. fit%bias_reduced_available) error stop 'Bias-reduced covariance is unavailable'
    print *, 'Coefficients:',fit%params
    print *, 'Mancl-DeRouen SE:',fit%bse
    print *, 'Ordinary robust SE:',sqrt([fit%cov_robust(1,1),fit%cov_robust(2,2)])
end program gee_bias_reduced_example
