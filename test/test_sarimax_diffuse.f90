program test_sarimax_diffuse
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: sarimax_mle, sarimax_results, arima_mle, arima_results
    implicit none
    integer, parameter :: dp=real64, n=220, horizon=5
    real(dp) :: y(n),e(n),u(n),dy(n),x(n,1),x_future(horizon,1),z(n),t
    type(sarimax_results) :: fit
    type(arima_results) :: ordinary
    integer :: i
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.91_dp*t*t)+0.55_dp*cos(0.357_dp*t*t)+0.23_dp*sin(2.35_dp*t)
    end do
    u=0.0_dp
    do i=1,n
        u(i)=e(i)
        if (i>4) u(i)=u(i)+0.37_dp*e(i-4)+u(i-4)
    end do
    fit=sarimax_mle(u,[0,0,0],[0,1,1,4],max_iter=240,initialization='diffuse')
    call report(fit,'seasonal MA integrated')
    if (.not.fit%diffuse_initialized) error stop 'diffuse flag not set'
    if (fit%n_eff/=n-4 .or. size(fit%resid)/=n) error stop 'incorrect diffuse sample'
    if (any(ieee_is_finite(fit%resid(1:4)))) error stop 'initial diffuse errors should be undefined'
    if (.not.all(ieee_is_finite(fit%resid(5:n)))) error stop 'invalid regular errors'
    call check_array(fit%params,[0.36403850_dp],2.0e-3_dp,'seasonal MA coefficient')
    call check_scalar(fit%llf,-265.9844882167_dp,2.0e-3_dp,'seasonal MA diffuse log likelihood')
    call check_scalar(fit%aic,543.9689764335_dp,2.0e-3_dp,'seasonal MA diffuse AIC')
    call check_scalar(fit%bic,564.3307417116_dp,2.0e-3_dp,'seasonal MA diffuse BIC')
    call check_array(fit%forecast(horizon), &
        [-6.42718859_dp,-1.14802978_dp,-6.58764579_dp,-0.20272448_dp,-6.42718859_dp], &
        3.0e-3_dp,'seasonal MA level forecast')
    call check_array(fit%forecast_variance(horizon), &
        [0.66249731_dp,0.66249731_dp,0.66249731_dp,0.66249731_dp,1.89514049_dp], &
        3.0e-3_dp,'seasonal MA level variance')
    ! Same data and deterministic exogenous variable as test_sarimax.f90.
    u=0.0_dp
    do i=1,n
        t=real(i,dp)
        x(i,1)=0.04_dp*t+sin(0.13_dp*t)+0.5_dp*cos(0.041_dp*t*t)
        dy(i)=e(i)
        if (i>1) dy(i)=dy(i)+0.42_dp*dy(i-1)
        u(i)=dy(i)
        if (i>4) u(i)=u(i)+u(i-4)
        y(i)=u(i)+1.6_dp*x(i,1)
    end do
    do i=1,horizon
        t=real(n+i,dp)
        x_future(i,1)=0.04_dp*t+sin(0.13_dp*t)+0.5_dp*cos(0.041_dp*t*t)
    end do
    fit=sarimax_mle(y,[1,0,0],[0,1,0,4],exog=x,include_intercept=.false., &
        max_iter=240,initialization='diffuse')
    call report(fit,'regression seasonal AR')
    call check_array(fit%params,[1.52407163_dp,0.41936519_dp],2.0e-3_dp,'diffuse regression and AR')
    call check_scalar(fit%llf,-265.4504565483_dp,2.0e-3_dp,'diffuse SARIMAX log likelihood')
    call check_scalar(fit%aic,544.9009130966_dp,2.0e-3_dp,'diffuse SARIMAX AIC')
    call check_scalar(fit%bic,568.6563059210_dp,2.0e-3_dp,'diffuse SARIMAX BIC')
    call check_array(fit%forecast(horizon,x_future), &
        [7.41081355_dp,9.45309025_dp,6.33107372_dp,9.77360869_dp,6.85027012_dp], &
        3.0e-3_dp,'diffuse SARIMAX level forecast')
    call check_array(fit%forecast_variance(horizon), &
        [0.66037970_dp,0.77651881_dp,0.79694386_dp,0.80053596_dp,1.50239750_dp], &
        3.0e-3_dp,'diffuse SARIMAX level variance')
    ! Integration (1-B)(1-B^4) of a stationary AR(1) process.
    u=0.0_dp
    z=0.0_dp
    do i=1,n
        z(i)=e(i)
        if (i>1) z(i)=z(i)+0.55_dp*z(i-1)
        u(i)=z(i)
        if (i>1) u(i)=u(i)+u(i-1)
        if (i>4) u(i)=u(i)+u(i-4)
        if (i>5) u(i)=u(i)-u(i-5)
    end do
    fit=sarimax_mle(u,[1,1,0],[0,1,0,4],max_iter=240,initialization='diffuse')
    call report(fit,'ordinary plus seasonal integration')
    if (fit%n_eff/=n-5) error stop 'incorrect double differencing sample'
    call check_array(fit%params,[0.55505332_dp],2.0e-3_dp,'combined integration AR parameter')
    call check_scalar(fit%llf,-264.6560005409_dp,2.0e-3_dp,'combined integration log likelihood')
    call check_scalar(fit%aic,543.3120010818_dp,2.0e-3_dp,'combined integration AIC')
    call check_scalar(fit%bic,567.0673939063_dp,2.0e-3_dp,'combined integration BIC')
    call check_array(fit%forecast(horizon), &
        [-409.24631943_dp,-413.95064441_dp,-421.34228498_dp,-425.55245422_dp,-432.55529771_dp], &
        3.0e-3_dp,'combined integration level forecast')
    call check_array(fit%forecast_variance(horizon), &
        [0.65676326_dp,2.24494216_dp,4.52475222_dp,7.24226009_dp,13.67262571_dp], &
        3.0e-3_dp,'combined integration forecast variance')
    ! Stationary fallback in diffuse mode must agree with default.
    u=0.0_dp
    do i=1,n
        u(i)=e(i)
        if (i>1) u(i)=u(i)+0.4_dp*u(i-1)+0.25_dp*e(i-1)
        if (i>4) u(i)=u(i)+0.3_dp*u(i-4)+0.3_dp*e(i-4)
        if (i>5) u(i)=u(i)-0.12_dp*u(i-5)+0.075_dp*e(i-5)
    end do
    fit=sarimax_mle(u,[1,0,1],[1,0,1,4],max_iter=240,initialization='diffuse',include_intercept=.false.)
    call report(fit,'stationary fallback')
    if (fit%n_eff/=n) error stop 'stationary fallback effective n'
    call check_array(fit%params,[0.45204560_dp,0.18404836_dp,0.43129614_dp,0.20178164_dp], &
        2.0e-3_dp,'stationary fallback parameters')
    call check_scalar(fit%llf,-266.9397446076_dp,2.0e-3_dp,'stationary likelihood')
    ! Compare the generic diffuse integration states to v0.6.0's
    ! independent nonseasonal ARIMA diffuse implementation, d=1 and d=2.
    do i=1,2
        call verify_nonseasonal(i)
    end do
    fit=sarimax_mle(u,[1,0,1],[1,0,1,4],max_iter=240,initialization='wrong')
    if (fit%status==0) error stop 'invalid initializer incorrectly accepted'
    print '(a)','test_sarimax_diffuse PASSED'
contains
    subroutine verify_nonseasonal(d)
        integer, intent(in) :: d  !! ordinary differencing order 1 or 2
        real(dp) :: levels(n), stationary(n), integrated(n)
        integer :: t
        stationary=0.0_dp
        levels=0.0_dp
        integrated=0.0_dp
        do t=1,n
            stationary(t)=e(t)
            if (t>1) stationary(t)=stationary(t)+0.5_dp*stationary(t-1)
            integrated(t)=stationary(t)
            if (t>1) integrated(t)=integrated(t)+integrated(t-1)
            levels(t)=integrated(t)
            if (d==2 .and. t>1) levels(t)=levels(t)+levels(t-1)
        end do
        fit=sarimax_mle(levels,[1,d,0],[0,0,0,0],initialization='diffuse',max_iter=240)
        ordinary=arima_mle(levels,p=1,d=d,q=0,initialization='diffuse',max_iter=240)
        if (fit%status/=0 .or. ordinary%status/=0) error stop 'nonseasonal compatibility fit failure'
        call check_array(fit%params,ordinary%params,1.0e-5_dp,'nonseasonal parameter compatibility')
        call check_scalar(fit%llf,ordinary%llf,1.0e-6_dp,'nonseasonal diffuse likelihood compatibility')
        call check_array(fit%forecast(horizon),ordinary%forecast(horizon), &
            1.0e-5_dp,'nonseasonal level forecast compatibility')
        call check_array(fit%forecast_variance(horizon),ordinary%forecast_variance(horizon), &
            1.0e-4_dp,'nonseasonal variance compatibility')
    end subroutine verify_nonseasonal

    subroutine report(res,label)
        type(sarimax_results), intent(in) :: res
        character(len=*), intent(in) :: label
        print '(a,a,a,i0,1x,a)', 'case ',label,' status ',res%status,trim(res%message)
        if (res%status/=0) error stop 'SARIMAX diffuse did not converge'
        print '(a,*(f16.9,1x))','params: ',res%params
        print '(a,f16.9)','llf: ',res%llf
        print '(a,l1,a,*(f14.9,1x))','infer: ',res%inference_available,' bse: ',res%bse
        if (res%n_exog>0) then
            print '(a,*(f16.9,1x))','forecast: ',res%forecast(horizon,exog_future=x_future)
        else
            print '(a,*(f16.9,1x))','forecast: ',res%forecast(horizon)
        end if
        print '(a,*(f16.9,1x))','variance: ',res%forecast_variance(horizon)
        if (.not.all(ieee_is_finite(res%forecast_variance(horizon)))) error stop 'bad forecast variance'
    end subroutine report

    subroutine check_scalar(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual      !! computed statistic
        real(dp), intent(in) :: expected    !! Python statsmodels reference statistic
        real(dp), intent(in) :: tolerance   !! maximum absolute difference
        character(len=*), intent(in) :: description !! check name
        if (abs(actual-expected)>tolerance) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference scalar mismatch'
        end if
    end subroutine check_scalar

    subroutine check_array(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual(:)       !! computed statistic vector
        real(dp), intent(in) :: expected(:)     !! reference statistic vector
        real(dp), intent(in) :: tolerance       !! maximum absolute difference
        character(len=*), intent(in) :: description !! check name
        if (size(actual)/=size(expected)) error stop 'reference length mismatch'
        if (any(abs(actual-expected)>tolerance)) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference vector mismatch'
        end if
    end subroutine check_array
end program test_sarimax_diffuse
