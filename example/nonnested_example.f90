! SPDX-License-Identifier: MIT
program nonnested_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : nonnested_results, compare_j, compare_cox
    implicit none
    integer, parameter :: dp=real64
    integer :: i
    real(dp) :: y(80),x(80,2),z(80,2),t
    type(nonnested_results) :: j,cox
    do i=1,80
        t=real(i,dp)/80.0_dp
        x(i,:)=[1.0_dp,t]
        z(i,:)=[1.0_dp,sin(6.0_dp*t)]
        y(i)=1.0_dp+0.8_dp*t+0.5_dp*sin(6.0_dp*t)+0.15_dp*cos(real(3*i,dp))
    end do
    j=compare_j(y,x,z)
    cox=compare_cox(y,x,z)
    if (j%status/=0 .or. cox%status/=0) error stop 'Non-nested model test failed'
    print '(a,f12.6,a,es15.6e3)', 'J-test t=',j%statistic,' p=',j%pvalue
    print '(a,f12.6,a,es15.6e3)', 'Cox-test z=',cox%statistic,' p=',cox%pvalue
end program nonnested_example
