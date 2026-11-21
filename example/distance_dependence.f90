! SPDX-License-Identifier: MIT
program demo_distance_dependence
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : distance_statistics, distance_covariance_test, &
        distance_dependence_results, distance_independence_test_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(9), y(9)
    type(distance_dependence_results) :: d
    type(distance_independence_test_results) :: test

    x = [-4.0_dp,-3.0_dp,-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    y = x**2
    d = distance_statistics(x,y)
    if (d%status/=0) error stop 'Distance statistics failed'
    test = distance_covariance_test(x,y,method='emp',b=199,seed=20261116)
    if (test%status/=0) error stop 'Distance covariance test failed'
    print '(a,f11.6)', 'Distance covariance: ',d%distance_covariance
    print '(a,f11.6)', 'Distance correlation: ',d%distance_correlation
    print '(a,f11.6)', 'Independence p-value: ',test%pvalue
    print '(a,a)', 'Independence-test method: ',trim(test%method)
end program demo_distance_dependence
