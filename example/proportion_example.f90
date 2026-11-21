! SPDX-License-Identifier: MIT
program proportion_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : proportion_interval_result, proportion_test_result, &
        proportion_confint, test_proportions_2indep, &
        confint_proportions_2indep, tost_proportions_2indep, binom_test
    implicit none
    integer, parameter :: dp=real64
    type(proportion_interval_result) :: ci
    type(proportion_test_result) :: test

    ci=proportion_confint(34,100,method='wilson')
    if (ci%status/=0) error stop 'Wilson interval failed'
    print '(A,2F10.6)', 'Wilson 95% proportion interval: ',ci%lower,ci%upper

    ci=proportion_confint(2,40,method='beta')
    if (ci%status/=0) error stop 'Exact interval failed'
    print '(A,2F10.6)', 'Clopper-Pearson interval: ',ci%lower,ci%upper

    test=binom_test(12,50,prop=0.35_dp)
    if (test%status/=0) error stop 'Binomial test failed'
    print '(A,F10.6)', 'Exact binomial p-value: ',test%pvalue

    test=test_proportions_2indep(40,100,27,120,method='score',compare='diff')
    if (test%status/=0) error stop 'Two-proportion score test failed'
    print '(A,F10.6,A,F10.6)','Difference z statistic: ',test%statistic,' p-value: ',test%pvalue

    ci=confint_proportions_2indep(40,100,27,120,method='newcomb')
    if (ci%status/=0) error stop 'Newcombe interval failed'
    print '(A,2F10.6)','Newcombe difference interval: ',ci%lower,ci%upper

    test=tost_proportions_2indep(40,100,43,120,-0.12_dp,0.15_dp,method='agresti-caffo')
    if (test%status/=0) error stop 'Two-proportion equivalence test failed'
    print '(A,F10.6)','Equivalence TOST p-value: ',test%pvalue
end program proportion_example
