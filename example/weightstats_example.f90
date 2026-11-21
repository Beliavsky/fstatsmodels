! Example of frequency-weighted mean comparisons and equivalence tests.
program weightstats_example
    use iso_fortran_env, only : real64
    use statsmodels, only : descrstatsw, weighted_stats_result, &
        weighted_compare, weighted_test_result, weighted_compare_interval, &
        weighted_interval_result, weighted_compare_tost, weighted_tost_result
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: x(5)=[1.3_dp,2.2_dp,1.8_dp,3.1_dp,2.5_dp]
    real(dp), parameter :: y(5)=[1.1_dp,1.7_dp,1.2_dp,1.8_dp,2.0_dp]
    real(dp), parameter :: w(5)=[2.0_dp,1.0_dp,3.0_dp,2.0_dp,1.0_dp]
    type(weighted_stats_result) :: d
    type(weighted_test_result) :: t
    type(weighted_interval_result) :: ci
    type(weighted_tost_result) :: eq
    d=descrstatsw(x,w,ddof=1.0_dp)
    if (d%status/=0) error stop 'descriptive sample failure'
    print '(a,f10.5,a,f10.5)', 'Weighted mean: ',d%mean, ' variance: ',d%variance
    t=weighted_compare(x,y,w,usevar='unequal')
    ci=weighted_compare_interval(x,y,w,usevar='unequal')
    eq=weighted_compare_tost(x,y,-0.7_dp,1.2_dp,w,usevar='unequal')
    if (t%status/=0.or.ci%status/=0.or.eq%status/=0) error stop 'Inference failure'
    print '(a,f10.5,a,es12.4)', 'Welch t: ',t%statistic, ' p value: ',t%pvalue
    print '(a,2f10.5)', '95% confidence interval:',ci%lower,ci%upper
    print '(a,es12.4)', 'TOST equivalence p value:',eq%pvalue
end program weightstats_example
