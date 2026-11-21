! SPDX-License-Identifier: MIT
! Example of statsmodels-style robust linear regression with gross outliers.
program robust_regression
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: rlm_fit, rlm_results, ols, regression_results
    implicit none
    integer, parameter :: dp=real64, n=90
    real(dp) :: x(n,1), y(n), t
    integer :: i
    type(rlm_results) :: robust
    type(regression_results) :: ordinary

    do i=1,n
        t=real(i,dp)
        x(i,1)=t/20.0_dp
        y(i)=2.0_dp+0.7_dp*x(i,1)+0.13_dp*sin(0.67_dp*t)
        if (mod(i,19)==0) y(i)=y(i)+8.0_dp
    end do
    ordinary=ols(y,x,add_intercept=.true.)
    robust=rlm_fit(y,x,add_intercept=.true.,norm='huber',cov_type='H2')
    if (ordinary%status/=0 .or. robust%status/=0) then
        print *, trim(robust%message)
        error stop 'Robust regression example failed'
    end if
    print *, 'OLS intercept and slope:',ordinary%params
    print *, 'Huber intercept and slope:',robust%params
    print *, 'Huber robust SE:',robust%bse
    print *, 'Robust MAD scale:',robust%scale
    print *, 'Outlier weight (observation 19):',robust%weights(19)
    print *, 'IRLS iterations:',robust%iterations
end program robust_regression
