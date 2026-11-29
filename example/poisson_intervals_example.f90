! SPDX-License-Identifier: MIT
program poisson_intervals_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : poisson_rate_interval_result, confint_quantile_poisson, tolerance_int_poisson
    implicit none
    type(poisson_rate_interval_result) :: ci
    ! Observed 35 events in 20 hours; forecast counts over the next 5 hours.
    ci=confint_quantile_poisson(35,20.0_dp,0.95_dp,exposure_new=5.0_dp,method='exact-c')
    if (ci%status/=0) error stop 'Quantile interval failed'
    print '(a,2f10.0)', '95% CI for the 95th percentile: ',ci%lower,ci%upper
    ci=tolerance_int_poisson(35,20.0_dp,prob=0.95_dp,exposure_new=5.0_dp,method='exact-c')
    if (ci%status/=0) error stop 'Tolerance interval failed'
    print '(a,2f10.0)', '95% confidence, 95% content:    ',ci%lower,ci%upper
    ci=tolerance_int_poisson(35,20.0_dp,prob=0.95_dp,exposure_new=5.0_dp,alternative='larger')
    if (ci%status/=0) error stop 'One-sided tolerance interval failed'
    print '(a,2f10.0)', 'One-sided upper limit:          ',ci%lower,ci%upper
end program
