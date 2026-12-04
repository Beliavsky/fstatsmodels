! SPDX-License-Identifier: MIT
program exact_binomial_ci_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : proportion_confint, proportion_interval_result, binom_test, proportion_test_result
    implicit none
    type(proportion_interval_result) :: ci, cp
    type(proportion_test_result) :: t
    ci=proportion_confint(1,30,alpha=0.05_dp,method='binom_test')
    cp=proportion_confint(1,30,alpha=0.05_dp,method='beta')
    t=binom_test(1,30,prop=0.176_dp)
    if (ci%status/=0.or.cp%status/=0.or.t%status/=0) error stop 'Binomial calculation failed'
    print *, 'Probability-ordered exact interval:',ci%lower,ci%upper
    print *, 'Clopper-Pearson interval:',cp%lower,cp%upper
    print *, 'Exact p-value at p=0.176:',t%pvalue
end program exact_binomial_ci_example
