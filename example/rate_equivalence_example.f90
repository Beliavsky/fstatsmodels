program rate_equivalence_example
    !! Equivalence-test power for Poisson and negative binomial event rates.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : rate_equivalence_power_results, &
        power_equivalence_poisson_2indep, power_equivalence_neginb_2indep
    implicit none
    integer, parameter :: dp=real64
    type(rate_equivalence_power_results) :: p

    p=power_equivalence_poisson_2indep(0.96_dp,1.0_dp,250.0_dp,0.8_dp,1.25_dp, &
        nobs_ratio=1.4_dp,method_var='score')
    if (p%status/=0) error stop 'Poisson equivalence power failed'
    print '(a,f9.5)', 'Poisson rate-ratio equivalence power: ',p%power
    print '(a,2f9.5)', 'Poisson lower/upper non-rejection tails: ',p%power_margins

    p=power_equivalence_neginb_2indep(0.96_dp,1.0_dp,250.0_dp,0.8_dp,1.25_dp, &
        nobs_ratio=1.4_dp,dispersion=0.12_dp,method_var='score')
    if (p%status/=0) error stop 'Negative binomial equivalence power failed'
    print '(a,f9.5)', 'Negative binomial equivalence power: ',p%power
end program rate_equivalence_example
