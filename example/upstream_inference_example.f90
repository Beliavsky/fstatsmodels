program upstream_inference_example
    use iso_fortran_env, only: dp=>real64
    use statsmodels, only: samplesize_confint_proportion, chisquare_effectsize, &
        nonequivalence_poisson_2indep, poisson_rate_test_result, ztest, zconfint, ztost, &
        weighted_test_result, weighted_interval_result, weighted_tost_result
    implicit none
    real(dp) :: x(5)=[1.0_dp,2.0_dp,3.0_dp,2.0_dp,4.0_dp]
    type(poisson_rate_test_result) :: r
    type(weighted_test_result) :: z
    type(weighted_interval_result) :: ci
    type(weighted_tost_result) :: t
    r=nonequivalence_poisson_2indep(24,10.0_dp,12,10.0_dp,0.8_dp,1.2_dp)
    z=ztest(x,value=2.0_dp,ddof=0.5_dp)
    ci=zconfint(x,ddof=0.5_dp)
    t=ztost(x,1.0_dp,4.0_dp,ddof=0.5_dp)
    if (any([r%status,z%status,ci%status,t%status]/=0)) error stop 'Inference failed'
    print *, 'Minimum-effect p-value: ', r%pvalue
    print *, 'Sample size (round up): ', ceiling(samplesize_confint_proportion(0.5_dp,0.05_dp))
    print *, 'Chi-square effect size: ', chisquare_effectsize([0.5_dp,0.5_dp],[0.4_dp,0.6_dp])
    print *, 'z, p: ', z%statistic,z%pvalue
    print *, 'Confidence interval: ',ci%lower,ci%upper
    print *, 'TOST p-value: ', t%pvalue
end program upstream_inference_example
