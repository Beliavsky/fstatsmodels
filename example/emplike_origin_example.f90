! SPDX-License-Identifier: MIT
program emplike_origin_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: empirical_likelihood_origin_result, empirical_likelihood_ci_result, &
        el_origin_fit, el_origin_test, el_origin_ci
    implicit none
    real(dp) :: x(16,1),y(16)
    type(empirical_likelihood_origin_result) :: fit,test
    type(empirical_likelihood_ci_result) :: ci
    integer :: i
    x(:,1)=[(0.25_dp*real(i-7,dp),i=1,16)]
    y=0.15_dp+0.7_dp*x(:,1)+[(0.35_dp*sin(real(i,dp)),i=1,16)]
    fit=el_origin_fit(y,x)
    if (fit%status/=0) error stop 'Origin fit failed'
    test=el_origin_test(y,x,[0.7_dp],param_nums=[2])
    if (test%status/=0) error stop 'Origin slope test failed'
    ci=el_origin_ci(y,x,2)
    if (ci%status/=0) error stop 'Origin confidence interval failed'
    print '(A,2F12.6)','Intercept and slope: ',fit%params
    print '(A,F12.6)','Origin restriction LR: ',fit%absolute_lr
    print '(A,2F12.6)','Slope test LR and p: ',test%statistic,test%pvalue
    print '(A,2F12.6)','95% slope interval: ',ci%lower,ci%upper
end program emplike_origin_example
