program oneway_inference_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: confint_effectsize_oneway, oneway_effectsize_ci_results, &
        simulate_power_equivalence_oneway, oneway_power_simulation_results
    implicit none
    type(oneway_effectsize_ci_results) :: ci
    type(oneway_power_simulation_results) :: sim
    ci=confint_effectsize_oneway(4.5_dp,[2.0_dp,57.0_dp])
    if (ci%status/=0) error stop 'confidence interval failed'
    print *, '95% CI for eta squared:',ci%eta2
    sim=simulate_power_equivalence_oneway([0.0_dp,0.1_dp,0.2_dp],[20,20,20], &
        0.12_dp,k_mc=100,seed=12345)
    if (sim%status/=0) error stop 'power simulation failed'
    print *, 'Power (Welch, equal, BF):',sim%power
    print *, 'Monte Carlo standard errors:',sim%mcse
end program oneway_inference_example
