! SPDX-License-Identifier: MIT
program gam_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gam_bspline_smoother, gam_results, bsplines, glm_gam_fit
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80
    integer :: i
    real(dp) :: smooth_x(n,1),linear_x(n,1),y(n)
    type(gam_bspline_smoother) :: s
    type(gam_results) :: r
    linear_x(:,1)=1.0_dp
    do i=1,n
        smooth_x(i,1)=real(i-1,dp)/real(n-1,dp)
        y(i)=1.0_dp+sin(6.283185307179586_dp*smooth_x(i,1))+0.05_dp*sin(real(i,dp))
    end do
    s=bsplines(smooth_x,df=[9],degree=[3])
    if (s%status/=0) error stop 'B-spline construction failed'
    r=glm_gam_fit(y,s,family='gaussian',alpha=[0.01_dp],exog=linear_x)
    if (r%status/=0) error stop 'GAM estimation failed'
    print '(A,I0,A,F10.6,A,F10.6)', 'Gaussian penalized GAM, iterations=',r%iterations, &
        ' effective df=',r%edf,', first fitted=',r%fittedvalues(1)
end program gam_example
