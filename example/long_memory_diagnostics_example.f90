! SPDX-License-Identifier: MIT
program long_memory_diagnostics_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_tsa, only : lo_rs_test, variance_ratio_test, detrended_fluctuation_analysis, &
        rescaled_range_results, variance_ratio_results, dfa_results
    implicit none
    integer, parameter :: dp=real64,n=1024
    integer :: i
    real(dp) :: x(n),u(2)
    type(rescaled_range_results) :: r
    type(variance_ratio_results) :: v
    type(dfa_results) :: d
    do i=1,n
        call random_number(u)
        x(i)=sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))*cos(2.0_dp*acos(-1.0_dp)*u(2))
        if (i>1) x(i)=x(i)+0.5_dp*x(i-1)
    end do
    r=lo_rs_test(x)
    v=variance_ratio_test(x,8)
    d=detrended_fluctuation_analysis(x,[8,16,32,64,128,256],order=1)
    if (r%status/=0.or.v%status/=0.or.d%status/=0) error stop 'Diagnostic failed'
    print *, 'Modified R/S, bandwidth, p-value: ',r%statistic,r%bandwidth,r%pvalue
    print *, 'Variance ratio, robust z, p-value: ',v%ratio,v%statistic,v%pvalue
    print *, 'DFA scaling exponent and R-squared: ',d%exponent,d%r_squared
end program long_memory_diagnostics_example
