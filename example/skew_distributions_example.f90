! SPDX-License-Identifier: MIT
program skew_distributions_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : skewnorm_cdf, skewnorm_ppf, acskewt_logsf, acskewt_stats, acskewt_rvs, &
        skew_distribution_stats
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(5)
    type(skew_distribution_stats) :: moments
    print '(a,f12.6)', 'Skew-normal CDF at 1: ',skewnorm_cdf(1.0_dp,3.0_dp)
    print '(a,f12.6)', 'Skew-normal 95th percentile: ',skewnorm_ppf(0.95_dp,3.0_dp)
    print '(a,f12.6)', 'Skew-t log survival at 10: ',acskewt_logsf(10.0_dp,5.0_dp,2.0_dp)
    moments=acskewt_stats(5.0_dp,2.0_dp)
    print '(a,4f12.6)', 'Mean, variance, skewness, excess kurtosis: ',moments%mean,moments%variance, &
        moments%skewness,moments%excess_kurtosis
    x=acskewt_rvs(size(x),5.0_dp,2.0_dp)
    print '(a,5f12.6)', 'Five random draws: ',x
end program skew_distributions_example
