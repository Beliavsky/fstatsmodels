! SPDX-License-Identifier: MIT
program rates_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : poisson_rate_interval_result, poisson_rate_test_result, &
        confint_poisson, test_poisson, test_poisson_2indep, &
        confint_poisson_2indep, tost_poisson_2indep
    implicit none
    integer, parameter :: dp=real64
    type(poisson_rate_interval_result) :: ci
    type(poisson_rate_test_result) :: t
    ! Two clinics have 12 cases in 85 patient-years and 8 in 120.
    ci=confint_poisson(12,85.0_dp,method='exact-c')
    if (ci%status/=0) error stop 'One-sample Poisson interval failed'
    print '(a,2f13.7)', 'Exact single-rate 95% confidence interval: ',ci%lower,ci%upper
    t=test_poisson(12,85.0_dp,0.10_dp,method='midp-c')
    if (t%status/=0) error stop 'Exact Poisson test failed'
    print '(a,f12.7)', 'Mid-p single-rate test p-value: ',t%pvalue
    t=test_poisson_2indep(12,85.0_dp,8,120.0_dp,method='score',compare='ratio')
    if (t%status/=0) error stop 'Two-sample score test failed'
    print '(a,2f12.7)', 'Rate ratio score z and p-value: ',t%statistic,t%pvalue
    ci=confint_poisson_2indep(12,85.0_dp,8,120.0_dp,method='score',compare='ratio')
    if (ci%status/=0) error stop 'Two-sample confidence interval failed'
    print '(a,2f12.7)', 'Rate ratio 95% confidence interval: ',ci%lower,ci%upper
    t=tost_poisson_2indep(12,85.0_dp,8,120.0_dp,low=0.5_dp,upp=3.0_dp,method='score')
    if (t%status/=0) error stop 'Equivalence testing failed'
    print '(a,f12.7)', 'Rate ratio equivalence TOST p-value: ',t%pvalue
end program
