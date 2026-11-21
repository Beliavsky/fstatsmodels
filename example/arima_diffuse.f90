! Full state-space ARIMA with exact diffuse initialization of integrated levels.
program example_arima_diffuse
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arima_mle, arima_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(120), innovations(120), increments(120)
    real(dp), allocatable :: prediction(:), intervals(:,:)
    type(arima_results) :: fit
    integer :: i
    do i=1,size(y)
        innovations(i)=sin(0.712345_dp*real(i,dp))+0.25_dp*cos(2.019_dp*real(i,dp))
    end do
    increments(1)=innovations(1)
    do i=2,size(y)
        increments(i)=0.32_dp*increments(i-1)+innovations(i)
    end do
    y(1)=12.0_dp
    do i=2,size(y)
        y(i)=y(i-1)+increments(i)+0.1_dp
    end do

    fit=arima_mle(y,p=1,d=1,q=0,include_intercept=.true.,initialization='diffuse')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'diffuse state-space ARIMA fit failed'
    end if
    if (.not.fit%diffuse_initialized) error stop 'expected integrated state space'
    prediction=fit%forecast(4)
    intervals=fit%forecast_interval(4,alpha=0.05_dp)
    print '(a,f14.7)', 'Exact-diffuse ARIMA log likelihood: ',fit%llf
    print '(a,*(f12.6,1x))', 'Mean and AR parameter: ',fit%params
    print '(a)', 'Horizon  Forecast       Lower 95%      Upper 95%'
    do i=1,4
        print '(i5,3f15.6)', i,prediction(i),intervals(i,1),intervals(i,2)
    end do
end program example_arima_diffuse
