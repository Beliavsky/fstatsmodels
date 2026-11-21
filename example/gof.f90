! SPDX-License-Identifier: MIT
program goodness_of_fit_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gof_test_results, kstest_normal, kstest_exponential, normal_ad
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(12), positive_x(12)
    integer :: i
    type(gof_test_results) :: result
    x=[-1.4_dp,0.2_dp,1.7_dp,-0.8_dp,0.1_dp,0.9_dp,0.4_dp,0.6_dp, &
       0.5_dp,-0.6_dp,1.1_dp,-0.2_dp]
    positive_x=[(real(i,dp)**1.45_dp,i=1,12)]
    result=kstest_normal(x)
    if (result%status/=0) error stop 'Normal Lilliefors failed'
    print '(a,2(1x,f12.8))', 'Normal Lilliefors D, p:',result%statistic,result%pvalue
    result=kstest_exponential(positive_x)
    if (result%status/=0) error stop 'Exponential Lilliefors failed'
    print '(a,2(1x,f12.8))', 'Exponential Lilliefors D, p:',result%statistic,result%pvalue
    result=normal_ad(x)
    if (result%status/=0) error stop 'Anderson-Darling failed'
    print '(a,2(1x,f12.8))', 'Anderson-Darling A2, p:',result%statistic,result%pvalue
end program goodness_of_fit_example
