! SPDX-License-Identifier: MIT
program partial_mdd_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : partial_mdd_test, partial_mdd_test_results, mdd_success
    use statsmodels_dist_dependence, only : partial_mdd_statistics, partial_mdd_results
    use statsmodels_tsa, only : tsa_partial_mdd => partial_mdd_statistics
    implicit none
    integer, parameter :: n=96
    real(dp) :: x(n), y(n,2), z(n,2), t
    type(partial_mdd_results) :: s, v
    type(partial_mdd_test_results) :: test
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i)=sin(0.31_dp*t)
        z(i,1)=cos(0.63_dp*t)
        z(i,2)=sin(1.79_dp*t)
        y(i,1)=2.0_dp*x(i)**2+z(i,1)+0.05_dp*cos(2.81_dp*t)
        y(i,2)=x(i)+z(i,2)**2+0.05_dp*sin(2.39_dp*t)
    end do
    s=partial_mdd_statistics(x,y,z)
    v=tsa_partial_mdd(x,y,z)
    test=partial_mdd_test(x,y,z,nresamples=999,seed=12345)
    if (s%status/=mdd_success.or.test%status/=mdd_success.or.v%status/=mdd_success) error stop 'partial MDD failed'
    if (abs(s%pmdc-v%pmdc)>1.0e-13_dp) error stop 'inconsistent public interfaces'
    print '(a,f12.8)', 'Partial MDD: ',s%pmdd
    print '(a,f12.8)', 'Partial MDC: ',s%pmdc
    print '(a,f12.8)', 'Permutation p-value: ',test%pvalue
    print '(a,f12.8)', 'Monte Carlo standard error: ',test%mcse
end program partial_mdd_example
