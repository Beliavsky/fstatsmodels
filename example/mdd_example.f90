! SPDX-License-Identifier: MIT
program mdd_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : mdd_test, mdd_test_results, mdd_success
    use statsmodels_dist_dependence, only : mdd_statistics, mdd_results
    implicit none
    integer, parameter :: n=101
    real(dp) :: x(n,2), y(n)
    type(mdd_results) :: s
    type(mdd_test_results) :: t
    integer :: i
    do i=1,n
        x(i,1)=real(i-51,dp)/50.0_dp
        x(i,2)=sin(7.0_dp*x(i,1))
        y(i)=x(i,1)**2+0.03_dp*cos(17.0_dp*x(i,1))
    end do
    s=mdd_statistics(x,y)
    t=mdd_test(x,y,nresamples=999,seed=12345,wild='mammen')
    if (s%status/=mdd_success.or.t%status/=mdd_success) error stop 'MDD failed'
    print '(a,f12.8)', 'MDD squared: ',s%mdd2
    print '(a,f12.8)', 'MDC: ',s%mdc
    print '(a,f12.8)', 'Unbiased squared MDD: ',s%mdd2_unbiased
    print '(a,f12.8)', 'Wild bootstrap p-value: ',t%pvalue
end program mdd_example
