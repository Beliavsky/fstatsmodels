program nonlinear_ls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : nonlinear_ls_fit, nonlinear_ls_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=32
    integer :: i
    real(dp) :: x(n,1),y(n),pred(1)
    type(nonlinear_ls_results) :: fit
    do i=1,n
        x(i,1)=4.0_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=2.3_dp*exp(-0.65_dp*x(i,1))+0.35_dp+0.02_dp*sin(real(i,dp))
    end do
    fit=nonlinear_ls_fit(y,x,decay,[1.8_dp,0.9_dp,0.2_dp],jac=decay_jac)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Nonlinear regression failed'
    end if
    print '(a,3f11.5)', 'Fitted [amplitude,rate,offset]:',fit%params
    print '(a,3f11.5)', 'Standard errors:',fit%bse
    print '(a,f11.5)', 'Residual standard deviation:',sqrt(fit%scale)
    pred=fit%predict(reshape([2.0_dp],[1,1]),decay)
    print '(a,f11.5)', 'Prediction at x=2:',pred(1)
contains
    subroutine decay(z,p,yhat)
        real(dp), intent(in) :: z(:,:)     !! Input covariate (m,1)
        real(dp), intent(in) :: p(:)       !! Amplitude, decay, offset
        real(dp), intent(out) :: yhat(:)   !! Predicted response (m)
        yhat=p(1)*exp(-p(2)*z(:,1))+p(3)
    end subroutine decay
    subroutine decay_jac(z,p,j)
        real(dp), intent(in) :: z(:,:)     !! Input covariate (m,1)
        real(dp), intent(in) :: p(:)       !! Amplitude, decay, offset
        real(dp), intent(out) :: j(:,:)    !! Derivative of predictions (m,3)
        j(:,1)=exp(-p(2)*z(:,1))
        j(:,2)=-p(1)*z(:,1)*j(:,1)
        j(:,3)=1.0_dp
    end subroutine decay_jac
end program nonlinear_ls_example
