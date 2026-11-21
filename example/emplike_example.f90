! SPDX-License-Identifier: MIT
program emplike_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : empirical_likelihood_result, el_mean_test, &
        el_variance_test, el_correlation_test, el_regression_test
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: a(20),b(20),x(20,2)
    integer :: i
    type(empirical_likelihood_result) :: r
    do i=1,20
        a(i)=sin(real(i,dp)*0.42_dp)+0.12_dp*real(i,dp)
        b(i)=0.4_dp*a(i)+0.1_dp*real(i,dp)+cos(real(i,dp)*1.23_dp)
        x(i,:)=[1.0_dp,a(i)]
    end do
    r=el_mean_test(a,1.0_dp)
    if (r%status/=0) error stop 'EL mean test failed'
    print '(A,F10.5,A,F10.6)', 'EL mean statistic ',r%statistic,' p-value ',r%pvalue
    r=el_variance_test(a,0.7_dp)
    if (r%status/=0) error stop 'EL variance test failed'
    print '(A,F10.5,A,F10.6)', 'EL variance statistic ',r%statistic,' p-value ',r%pvalue
    r=el_correlation_test(a,b,0.55_dp)
    if (r%status/=0) error stop 'EL correlation test failed'
    print '(A,F10.5,A,F10.6)', 'EL correlation statistic ',r%statistic,' p-value ',r%pvalue
    r=el_regression_test(b,x,[0.3_dp,0.8_dp])
    if (r%status/=0) error stop 'EL joint regression test failed'
    print '(A,F10.5,A,F10.6)', 'EL regression statistic ',r%statistic,' p-value ',r%pvalue
end program emplike_example
