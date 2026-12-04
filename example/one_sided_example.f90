! SPDX-License-Identifier: MIT
program one_sided_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : proportion_confint, confint_poisson, proportion_interval_result, poisson_rate_interval_result
    implicit none
    type(proportion_interval_result) :: prop
    type(poisson_rate_interval_result) :: rate
    prop=proportion_confint(5,100,method='wilson',alternative='larger')
    if (prop%status/=0) error stop 'proportion interval failed'
    print '(a,f12.8)', '95% upper proportion bound: ',prop%upper
    prop=proportion_confint(5,100,method='beta',alternative='smaller')
    if (prop%status/=0) error stop 'proportion interval failed'
    print '(a,f12.8)', '95% lower proportion bound: ',prop%lower
    rate=confint_poisson(0,100.0_dp,method='exact-c',alternative='larger')
    if (rate%status/=0) error stop 'Poisson interval failed'
    print '(a,f12.8)', '95% upper Poisson rate bound: ',rate%upper
end program one_sided_example
