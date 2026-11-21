! SPDX-License-Identifier: MIT
program robust_compare_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : trimmed_mean_stats, trimmed_mean_test, &
        yuen_welch_test, yuen_welch_interval, scale_transform, &
        trimmed_mean_results, robust_test_results, robust_interval_results, robust_transform_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: baseline(10),treated(10)
    type(trimmed_mean_results) :: summary
    type(robust_test_results) :: one,two
    type(robust_interval_results) :: limits
    type(robust_transform_results) :: scale

    baseline=[2.0_dp,1.4_dp,1.8_dp,2.1_dp,2.3_dp,1.9_dp,2.2_dp,2.0_dp,1.7_dp,13.0_dp]
    treated=[2.6_dp,2.9_dp,3.0_dp,3.1_dp,3.4_dp,2.5_dp,2.8_dp,3.5_dp,3.2_dp,14.0_dp]
    summary=trimmed_mean_stats(baseline,0.2_dp)
    one=trimmed_mean_test(baseline,0.2_dp,2.0_dp)
    two=yuen_welch_test(treated,baseline,0.2_dp)
    limits=yuen_welch_interval(treated,baseline,0.2_dp)
    scale=scale_transform(baseline,'median','abs')
    if(summary%status/=0 .or. one%status/=0 .or. two%status/=0 .or. &
        limits%status/=0 .or. scale%status/=0) error stop 'Robust statistics failed'
    print '(a,f10.5)', 'Trimmed baseline mean: ',summary%mean_trimmed
    print '(a,f10.5)', 'One-sample trimmed-mean p-value: ',one%pvalue
    print '(a,f10.5)', 'Yuen difference of trimmed means: ',two%estimate
    print '(a,f10.5)', 'Yuen-Welch p-value: ',two%pvalue
    print '(a,2f10.5)', 'Yuen difference 95% CI: ',limits%lower,limits%upper
    print '(a,f10.5)', 'Mean absolute deviation from median: ',sum(scale%values)/real(size(baseline),dp)
end program robust_compare_example
