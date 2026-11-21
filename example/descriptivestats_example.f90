! SPDX-License-Identifier: MIT
program descriptivestats_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : describe, descriptive_stats_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: sample(6,2), nan
    type(descriptive_stats_results) :: summary
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    sample(:,1)=[1.5_dp,2.2_dp,4.3_dp,3.0_dp,5.8_dp,nan]
    sample(:,2)=[0.7_dp,1.2_dp,1.5_dp,2.1_dp,1.8_dp,2.3_dp]
    summary=describe(sample,alpha=0.05_dp,use_t=.true., &
        percentiles=[25.0_dp,50.0_dp,75.0_dp])
    if (summary%status/=0) error stop 'Description failed'
    print '(a,*(f12.5))','Means:        ',summary%mean
    print '(a,*(f12.5))','Std deviations:',summary%std
    print '(a,*(f12.5))','95% CI lower: ',summary%lower_ci
    print '(a,*(f12.5))','95% CI upper: ',summary%upper_ci
    print '(a,*(f12.5))','Medians:      ',summary%median
    print '(a,*(f12.5))','JB p-values:  ',summary%jarque_bera_pval
    print '(a,*(f12.5))','25% quantiles:',summary%percentile_values(1,:)
end program descriptivestats_example
