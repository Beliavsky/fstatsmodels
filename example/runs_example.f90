! SPDX-License-Identifier: MIT
program runs_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : runstest_1samp, runstest_2samp, &
        median_test_ksample, sign_test, &
        runs_test_results, median_test_results, sign_test_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: sequence(8) = &
        [-1.0_dp,2.0_dp,-0.5_dp,0.2_dp,-0.8_dp,1.7_dp,-0.3_dp,1.1_dp]
    type(runs_test_results) :: r1, r2
    type(median_test_results) :: med
    type(sign_test_results) :: sig

    r1=runstest_1samp(sequence,cutoff=0.0_dp)
    if (r1%status/=0) error stop 'One-sample runs test failed'
    r2=runstest_2samp(&
        [0.0_dp,1.0_dp,3.0_dp,5.0_dp,7.0_dp,9.0_dp], &
        [2.0_dp,4.0_dp,6.0_dp,8.0_dp,10.0_dp,11.0_dp])
    if (r2%status/=0) error stop 'Two-sample runs test failed'
    med=median_test_ksample(&
        [1.0_dp,3.0_dp,5.0_dp,2.0_dp,4.0_dp,6.0_dp,3.0_dp,6.0_dp,8.0_dp], &
        [1,1,1,2,2,2,3,3,3])
    if (med%status/=0) error stop 'K-sample median test failed'
    sig=sign_test([1.0_dp,2.0_dp,3.0_dp,-2.0_dp,-1.0_dp,0.0_dp])
    if (sig%status/=0) error stop 'Exact sign test failed'

    print '(a,i0,a,f12.6)', 'One-sample runs: ',r1%n_runs,' z=',r1%statistic
    print '(a,i0,a,f12.6)', 'Two-sample runs: ',r2%n_runs,' p=',r2%pvalue
    print '(a,f12.6,a,f12.6)', 'Median chi-square: ',med%statistic,' p=',med%pvalue
    print '(a,f12.6,a,f12.6)', 'Sign M: ',sig%statistic,' p=',sig%pvalue
end program runs_example
