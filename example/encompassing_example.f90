! SPDX-License-Identifier: MIT
program encompassing_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : compare_encompassing, encompassing_results, ols, regression_results
    implicit none
    integer, parameter :: dp=real64
    integer :: i
    real(dp) :: y(80),x(80,3),z(80,3),t
    type(encompassing_results) :: test
    type(regression_results) :: rx,rz
    do i=1,80
        t=real(i,dp)/80.0_dp
        x(i,:)=[1.0_dp,t,sin(8.0_dp*t)]
        z(i,:)=[1.0_dp,t,cos(7.0_dp*t)]
        y(i)=1.0_dp+1.2_dp*t+0.4_dp*sin(8.0_dp*t)+0.2_dp*cos(7.0_dp*t)+0.08_dp*sin(31.0_dp*t)
    end do
    test=compare_encompassing(y,x,z)
    if (test%status/=0) error stop trim(test%message)
    print '(a,2f13.6,2i6)', 'Null X F,p,df_num,df_den:',test%x%statistic, &
            test%x%pvalue,test%x%df_num,test%x%df_denom
    print '(a,2f13.6,2i6)', 'Null Z F,p,df_num,df_den:',test%z%statistic, &
            test%z%pvalue,test%z%df_num,test%z%df_denom
    rx=ols(y,x)
    rz=ols(y,z)
    test=compare_encompassing(rx,rz,cov_type='HC3')
    if (test%status/=0) error stop trim(test%message)
    print '(a,2f13.6)', 'HC3 directional F values:',test%x%statistic,test%z%statistic
end program encompassing_example
