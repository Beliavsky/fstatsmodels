program test_sarimax
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: sarimax_mle, sarimax_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=220, horizon=5
    real(dp) :: y(n), e(n),u(n), x(n,1),xnew(horizon,1),dy(n),t
    real(dp), allocatable :: pred(:),var(:),bounds(:,:)
    type(sarimax_results) :: res
    integer :: i
    e=0.0_dp; u=0.0_dp; y=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.91_dp*t*t)+0.55_dp*cos(0.357_dp*t*t)+0.23_dp*sin(2.35_dp*t)
        if (i>4) then
            u(i)=0.6_dp*u(i-4)+e(i)+0.35_dp*e(i-4)
        else
            u(i)=e(i)
        end if
    end do
    y=u
    res=sarimax_mle(y,[0,0,0],[1,0,1,4],include_intercept=.false.,max_iter=240)
    print '(a,i0,a,a)', 'seasonal status=',res%status,': ',trim(res%message)
    if (res%status/=0) error stop 'seasonal SARMA did not converge'
    call check_array(res%params,[0.62342871_dp,0.33408736_dp],2.0e-3_dp,'seasonal parameters')
    call check_scalar(res%llf,-268.1307218915_dp,2.0e-3_dp,'seasonal log likelihood')
    print '(a,*(f15.8,1x))', 'seasonal params: ',res%params
    print '(a,*(f15.8,1x))', 'seasonal loglik and scale: ',res%llf,res%sigma2
    pred=res%forecast(horizon)
    var=res%forecast_variance(horizon)
    bounds=res%forecast_interval(horizon)
    print '(a,*(f13.7,1x))','seasonal forecast: ',pred
    print '(a,*(f13.7,1x))','seasonal variance: ',var
    if (any(var<=0.0_dp) .or. any(bounds(:,1)>pred) .or. any(bounds(:,2)<pred)) error stop 'invalid intervals'
    call check_array(pred,[0.57127543_dp,-0.53205936_dp,-0.87476770_dp,-0.22778717_dp,0.35614951_dp], &
                     2.0e-3_dp,'seasonal forecast')
    call check_array(var,[0.65815687_dp,0.65815687_dp,0.65815687_dp,0.65815687_dp,1.26157946_dp], &
                     2.0e-3_dp,'seasonal forecast variance')
    ! Simulate a seasonal-integrated AR process with nonstationary X in levels.
    u=0.0_dp
    do i=1,n
        t=real(i,dp)
        x(i,1)=0.04_dp*t+sin(0.13_dp*t)+0.5_dp*cos(0.041_dp*t*t)
        dy(i)=0.0_dp
        if (i>1) dy(i)=0.42_dp*dy(i-1)
        dy(i)=dy(i)+e(i)
        if (i>4) then
            u(i)=u(i-4)+dy(i)
        else
            u(i)=dy(i)
        end if
        y(i)=u(i)+1.6_dp*x(i,1)
    end do
    res=sarimax_mle(y,[1,0,0],[0,1,0,4],exog=x,include_intercept=.false.,max_iter=240)
    print '(a,i0,a,a)', 'SARIMAX status=',res%status,': ',trim(res%message)
    if (res%status/=0) error stop 'SARIMAX with exog did not converge'
    call check_array(res%params,[1.52407163_dp,0.41936519_dp],2.0e-3_dp,'SARIMAX parameters')
    call check_scalar(res%llf,-261.7747024155_dp,2.0e-3_dp,'SARIMAX log likelihood')
    print '(a,*(f15.8,1x))', 'SARIMAX params: ',res%params
    print '(a,*(f15.8,1x))', 'SARIMAX loglik and scale: ',res%llf,res%sigma2
    do i=1,horizon
        t=real(n+i,dp)
        xnew(i,1)=0.04_dp*t+sin(0.13_dp*t)+0.5_dp*cos(0.041_dp*t*t)
    end do
    pred=res%forecast(horizon,xnew)
    var=res%forecast_variance(horizon)
    bounds=res%forecast_interval(horizon,exog_future=xnew)
    print '(a,*(f13.7,1x))','SARIMAX forecast: ',pred
    print '(a,*(f13.7,1x))','SARIMAX variance: ',var
    call check_array(pred,[7.41081355_dp,9.45309025_dp,6.33107372_dp,9.77360869_dp,6.85027012_dp], &
                     2.0e-3_dp,'SARIMAX forecast')
    call check_array(var,[0.66037970_dp,0.77651881_dp,0.79694386_dp,0.80053596_dp,1.50239750_dp], &
                     2.0e-3_dp,'SARIMAX forecast variance')
    if (any(var<=0.0_dp) .or. any(bounds(:,1)>pred) .or. any(bounds(:,2)<pred)) error stop 'invalid intervals'
    print '(a)','test_sarimax PASSED'
contains
    subroutine check_scalar(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual       !! model result
        real(dp), intent(in) :: expected     !! reference statsmodels value
        real(dp), intent(in) :: tolerance    !! permitted absolute error
        character(len=*), intent(in) :: description !! test label
        if (abs(actual-expected)>tolerance) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference scalar mismatch'
        end if
    end subroutine check_scalar

    subroutine check_array(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual(:)     !! observed values
        real(dp), intent(in) :: expected(:)   !! reference values
        real(dp), intent(in) :: tolerance     !! absolute tolerance
        character(len=*), intent(in) :: description !! test label
        if (size(actual)/=size(expected)) error stop 'reference shape mismatch'
        if (any(abs(actual-expected)>tolerance)) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference array mismatch'
        end if
    end subroutine check_array
end program test_sarimax
