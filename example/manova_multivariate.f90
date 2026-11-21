! SPDX-License-Identifier: MIT
program manova_multivariate
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : manova_fit, manova_results
    implicit none
    integer, parameter :: dp=real64,n=96
    real(dp) :: x(n,3),y(n,2),l(1,3),r(2,2),a
    integer :: i
    type(manova_results) :: fit
    do i=1,n
        a=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.1_dp*a),cos(0.13_dp*a)]
        y(i,1)=0.8_dp+0.7_dp*x(i,2)+0.2_dp*x(i,3)+sin(0.47_dp*a)
        y(i,2)=-0.2_dp+0.6_dp*x(i,2)-0.4_dp*x(i,3)+0.3_dp*sin(0.47_dp*a)+cos(0.39_dp*a)
    end do
    l(1,:)=[0.0_dp,1.0_dp,0.0_dp]
    r=0.0_dp
    r(1,1)=1.0_dp; r(2,2)=1.0_dp
    fit=manova_fit(y,x,l,r)
    if (fit%status/=0) error stop 'MANOVA example did not converge'
    print '(a,4f12.6)', 'Wilks, Pillai, Hotelling, Roy: ',fit%statistic
    print '(a,4f12.6)', 'Approximate F values: ',fit%fvalue
    print '(a,4es12.4)', 'Approximate F p-values: ',fit%pvalue
end program manova_multivariate
