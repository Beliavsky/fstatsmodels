! SPDX-License-Identifier: MIT
program recursive_ls_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : recursive_ls_fit, recursive_ls_results, recursive_ls_bounds_results
    implicit none
    integer, parameter :: n=90
    type(recursive_ls_results) :: fit
    type(recursive_ls_bounds_results) :: bands
    real(dp) :: y(n), x(n,3), t
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.14_dp*t),cos(0.08_dp*t)]
        y(i)=1.5_dp+0.8_dp*x(i,2)-0.4_dp*x(i,3)+ &
            0.11_dp*sin(1.43_dp*t)+0.08_dp*cos(0.72_dp*t)
    end do
    fit=recursive_ls_fit(y,x)
    if (fit%status/=0) error stop 'RecursiveLS example failed'
    bands=fit%cusum_bounds(alpha=0.05_dp)
    if (bands%status/=0) error stop 'CUSUM bounds failed'
    print '(a,3f12.6)', 'RecursiveLS final coefficients:',fit%params
    print '(a,f12.6)', 'Recursive residual variance:',fit%scale
    print '(a,f12.6)', 'Final CUSUM:',fit%cusum(n-3)
    print '(a,2f12.6)', 'CUSUM 95% upper reference endpoints:',bands%upper
    print '(a,f12.6)', 'Final CUSUM of squares:',fit%cusum_squares(n-3)
end program recursive_ls_example
