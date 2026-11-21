! SPDX-License-Identifier: MIT
program gee_regularized_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_scad_fit, gee_regularized_results
    implicit none
    integer, parameter :: dp=real64, n=180
    integer :: i
    integer :: groups(n)
    real(dp) :: y(n), x(n,3),t,cluster
    type(gee_regularized_results) :: fit
    do i=1,n
        t=real(i,dp)
        groups(i)=10+5*((i-1)/6)
        cluster=0.2_dp*sin(0.71_dp*real((i-1)/6,dp))
        x(i,1)=1.0_dp
        x(i,2)=sin(0.17_dp*t)+0.3_dp*cos(0.29_dp*t)
        x(i,3)=cos(0.23_dp*t)
        y(i)=0.75_dp+0.55_dp*x(i,2)+cluster+0.4_dp*sin(0.68_dp*t)
    end do
    fit=gee_scad_fit(y,x,groups,0.055_dp,family='gaussian', &
                     cov_struct='exchangeable',max_iter=240,ctol=1.0e-7_dp)
    if (fit%status/=0) then
        print *, 'SCAD GEE failed:',fit%message,' iterations=',fit%iterations
        error stop 'SCAD GEE example failed'
    end if
    print '(a,3f11.6)', 'Coefficients:',fit%params
    print '(a,3f11.6)', 'Robust standard errors:',fit%bse
    print '(a,i0,a,i0)', 'Selected coefficients: ',fit%n_selected,' of ',size(fit%params)
    print '(a,f9.5)', 'Exchangeable correlation:',fit%dep_params
    if (maxval(abs(fit%predict(x)-fit%fittedvalues))>1.0e-11_dp) &
        error stop 'Regularized GEE prediction check failed'
end program gee_regularized_example
