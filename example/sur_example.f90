! SPDX-License-Identifier: MIT
program sur_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : sur_fit, sur_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(80,2),x(80,3,2),t,noise1,noise2
    integer :: i
    type(sur_results) :: res

    x=0.0_dp
    do i=1,80
        t=real(i,dp)/40.0_dp
        x(i,1,1)=1.0_dp
        x(i,2,1)=t
        x(i,1,2)=1.0_dp
        x(i,2,2)=sin(2.0_dp*t)
        x(i,3,2)=cos(3.0_dp*t)
        noise1=0.17_dp*sin(real(i,dp)*1.17_dp)
        noise2=0.6_dp*noise1+0.13_dp*cos(real(i,dp)*1.71_dp)
        y(i,1)=2.0_dp-0.5_dp*t+noise1
        y(i,2)=-1.0_dp+1.2_dp*x(i,2,2)+0.4_dp*x(i,3,2)+noise2
    end do
    res=sur_fit(y,x,[2,3],iterative=.true.)
    if (res%status/=0) then
        print *, trim(res%message)
        error stop 'SUR example fit failure'
    end if
    print '(a,*(f12.6,1x))','SUR coefficients: ',res%params
    print '(a,*(f12.6,1x))','SUR standard errors: ',res%bse
    print '(a,i0,a,es13.4)', 'Iterations=',res%iterations,', gradient_inf_norm=',res%gradient_inf_norm
end program sur_example
