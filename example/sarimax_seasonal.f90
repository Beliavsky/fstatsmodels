program sarimax_seasonal
    !! Seasonal Gaussian model and forecasting with future exogenous data.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: sarimax_mle, sarimax_results
    implicit none
    integer, parameter :: dp=real64,n=140,steps=4
    real(dp) :: y(n),x(n,1),u(n),e(n),z(n),next_x(steps,1),t
    real(dp), allocatable :: interval(:,:),pred(:)
    type(sarimax_results) :: model
    integer :: i
    u=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.73_dp*t*t)+0.45_dp*cos(0.39_dp*t*t)
        x(i,1)=sin(0.19_dp*t)+0.01_dp*t
        z(i)=e(i)
        if (i>1) z(i)=z(i)+0.48_dp*z(i-1)
        u(i)=z(i)
        if (i>4) u(i)=u(i)+u(i-4)
        y(i)=u(i)+1.2_dp*x(i,1)
    end do
    model=sarimax_mle(y,[1,0,0],[0,1,0,4],exog=x)
    if (model%status/=0) error stop 'SARIMAX fit failed'
    do i=1,steps
        t=real(n+i,dp)
        next_x(i,1)=sin(0.19_dp*t)+0.01_dp*t
    end do
    pred=model%forecast(steps,next_x)
    interval=model%forecast_interval(steps,exog_future=next_x)
    print '(a,*(f12.6,1x))','Exog, AR coefficients: ',model%params
    print '(a,f12.6)','Log likelihood: ',model%llf
    do i=1,steps
        print '(i3,3f14.6)',i,pred(i),interval(i,:)
    end do
end program sarimax_seasonal
