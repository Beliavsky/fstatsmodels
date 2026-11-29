! SPDX-License-Identifier: MIT
program gee_score_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_fit, gee_results, gee_compare_score_test, gee_score_test_result
    implicit none
    integer, parameter :: dp=real64, n=120
    real(dp) :: y(n), x(n,2), z(n,1), t, a
    integer :: groups(n), i
    type(gee_results) :: fit
    type(gee_score_test_result) :: test
    ! Test an added predictor without fitting the larger GEE model.
    do i=1,n
        groups(i)=1+(i-1)/6
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.2_dp*t)]
        z(i,1)=cos(0.71_dp*t)
        a=0.4_dp*sin(real(groups(i),dp))
        y(i)=1.5_dp+0.3_dp*x(i,2)+0.15_dp*z(i,1)+a+0.25_dp*sin(1.12_dp*t)
    end do
    fit=gee_fit(y,x,groups,family='gaussian',cov_struct='exchangeable')
    if (fit%status/=0) error stop fit%message
    test=gee_compare_score_test(fit,y,x,z,groups)
    if (test%status/=0) error stop test%message
    print *, 'Null coefficients:',fit%params
    print *, 'Robust score chi-square:',test%statistic
    print *, 'Degrees of freedom:',test%df
    print *, 'p-value:',test%pvalue
end program
