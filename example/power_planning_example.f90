program power_planning_example
    !! Power and sample size planning for a two-arm proportions study
    !! and Poisson/negative-binomial event-rate comparisons.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : two_sample_power_results, two_sample_size_results, &
        power_proportions_2indep, samplesize_proportions_2indep_onetail, &
        power_poisson_ratio_2indep, power_poisson_diff_2indep, power_negbin_ratio_2indep
    implicit none
    integer, parameter :: dp=real64
    type(two_sample_power_results) :: r
    type(two_sample_size_results) :: n

    r=power_proportions_2indep(0.1_dp,0.3_dp,200.0_dp,ratio=1.5_dp,alternative='two-sided')
    if (r%status/=0) error stop 'Proportion power calculation failed'
    print '(a,f8.5)', 'Two-proportion power: ',r%power
    n=samplesize_proportions_2indep_onetail(0.1_dp,0.3_dp,0.8_dp,ratio=1.5_dp)
    if (n%status/=0) error stop 'Proportion sample-size calculation failed'
    print '(a,f9.2)', 'Approximate sample size, first group: ',n%nobs1
    r=power_poisson_ratio_2indep(0.8_dp,1.0_dp,180.0_dp, &
        alternative='smaller',method_var='score')
    if (r%status/=0) error stop 'Poisson ratio power calculation failed'
    print '(a,f8.5)', 'Poisson rate-ratio power: ',r%power
    r=power_poisson_diff_2indep(0.8_dp,1.0_dp,180.0_dp)
    if (r%status/=0) error stop 'Poisson difference power calculation failed'
    print '(a,f8.5)', 'Poisson rate-difference power: ',r%power
    r=power_negbin_ratio_2indep(0.8_dp,1.0_dp,180.0_dp, &
        dispersion=0.1_dp,method_var='score')
    if (r%status/=0) error stop 'Negative binomial rate-ratio power failed'
    print '(a,f8.5)', 'Negative binomial rate-ratio power: ',r%power
end program power_planning_example
