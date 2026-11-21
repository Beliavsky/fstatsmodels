! SPDX-License-Identifier: MIT
program omni_normtest_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : omni_normtest, omni_normtest_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: observations(22), grouped(22,2)
    type(omni_normtest_results) :: test
    type(omni_normtest_results), allocatable :: column_tests(:)
    integer :: j, status

    observations=[(real(j,dp)*0.4_dp+sin(real(j,dp)*0.7_dp),j=1,22)]
    test=omni_normtest(observations,status)
    if (status/=0) error stop 'omni_normtest failed'
    print '(a,f12.6,a,es12.4)', 'K^2=',test%statistic, ' p-value=',test%pvalue
    print '(a,f12.6,a,f12.6)', 'skew z=',test%skew_z, ' kurtosis z=',test%kurtosis_z
    grouped(:,1)=observations
    grouped(:,2)=exp(observations/5.0_dp)
    column_tests=omni_normtest(grouped,status=status)
    if (status/=0.or.size(column_tests)/=2) error stop 'matrix omnibus reduction failed'
    print '(a,2f12.6)', 'Column K^2 statistics: ',column_tests(:)%statistic
end program omni_normtest_example
