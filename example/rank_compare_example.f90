! SPDX-License-Identifier: MIT
program rank_compare_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : rank_compare_2indep, rank_compare_2ordinal, &
        rank_compare_results, rank_prob_test_results
    implicit none
    integer, parameter :: dp=real64
    type(rank_compare_results) :: fit, ordinal_fit
    type(rank_prob_test_results) :: test
    real(dp) :: interval(2)

    fit=rank_compare_2indep([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp], &
        [1.0_dp,1.5_dp,2.0_dp,2.5_dp,3.0_dp,3.5_dp])
    if (fit%status/=0) error stop 'Rank comparison failed'
    test=fit%test_prob_superior(0.5_dp)
    interval=fit%conf_int(alpha=0.05_dp)
    print *, 'Brunner-Munzel: P, statistic, pvalue = ',fit%prob1,test%statistic,test%pvalue
    print *, '95% confidence interval: ',interval

    ordinal_fit=rank_compare_2ordinal([3,8,6,4,2],[7,10,8,3,2])
    if (ordinal_fit%status/=0) error stop 'Ordinal rank comparison failed'
    test=ordinal_fit%test_prob_superior()
    print *, 'Ordinal P, pvalue = ',ordinal_fit%prob1,test%pvalue
end program rank_compare_example
