! SPDX-License-Identifier: MIT
! Independent statsmodels 0.14.6 STLForecast reference comparisons.
program test_stl_forecast
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_stl_forecast, only : stl_forecast_fit, stl_forecast_results, stl_forecast_components
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ios,ncases,k,n,p,model_id,lags,hasc,rob,window,h,i
    real(dp) :: alpha,beta,level,slope,largest,nan
    real(dp), allocatable :: y(:),season(:),adjusted(:),fitted(:),base(:),sf(:), &
        mean(:),variance(:),got(:),pred(:)
    character(len=1) :: trend
    type(stl_forecast_results) :: fit
    type(stl_forecast_components) :: parts
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=unit,file='test/fixtures/stl_forecast_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open STLForecast reference fixture'
    read(unit,*) ncases
    if (ncases<100) error stop 'Insufficient STLForecast reference cases'
    largest=0.0_dp
    do k=1,ncases
        read(unit,*) n,p,model_id,lags,hasc,rob,window,h
        read(unit,*) alpha,beta,level,slope
        allocate(y(n),season(n),adjusted(n),fitted(n),base(h),sf(h),mean(h),variance(h))
        read(unit,*) y
        read(unit,*) season
        read(unit,*) adjusted
        read(unit,*) fitted
        read(unit,*) base
        read(unit,*) sf
        read(unit,*) mean
        read(unit,*) variance
        if (hasc==1) then
            trend='c'
        else
            trend='n'
        end if
        select case(model_id)
        case(1)
            fit=stl_forecast_fit(y,p,model='autoreg',lags=lags,ar_trend=trend, &
                seasonal=window,robust=(rob==1))
        case(2)
            fit=stl_forecast_fit(y,p,model='ses',seasonal=window,robust=(rob==1), &
                smoothing_level=alpha,initial_level=level,optimized=.false.)
        case(3)
            fit=stl_forecast_fit(y,p,model='holt',seasonal=window,robust=(rob==1), &
                smoothing_level=alpha,smoothing_trend=beta,initial_level=level, &
                initial_trend=slope,optimized=.false.)
        case(4)
            fit=stl_forecast_fit(y,p,model='external',seasonal=window,robust=(rob==1))
        case default
            error stop 'Unknown reference model'
        end select
        if (fit%status/=0) then
            print *, 'Case ',k,' fit error: ',trim(fit%message)
            error stop 'STLForecast fit failed'
        end if
        call check(fit%decomposition%seasonal,season,k,'STL season',2.0e-8_dp,largest)
        call check(fit%adjusted,adjusted,k,'adjusted',2.0e-8_dp,largest)
        got=fit%seasonal_forecast(h)
        call check(got,sf,k,'season extrapolation',2.0e-8_dp,largest)
        if (model_id==4) then
            got=fit%reseasonalize(base)
            call check(got,mean,k,'external forecast',2.0e-8_dp,largest)
            if (size(fit%forecast(h))/=0) error stop 'External model incorrectly has fitted forecast'
        else
            call check(fit%model_fitted,fitted,k,'in-sample fitted',2.0e-8_dp,largest)
            parts=fit%forecast_components(h)
            call check(parts%nonseasonal,base,k,'base model forecast',2.0e-8_dp,largest)
            call check(parts%seasonal,sf,k,'forecast season',2.0e-8_dp,largest)
            call check(parts%mean,mean,k,'forecast sum',2.0e-8_dp,largest)
            got=fit%forecast(h)
            call check(got,mean,k,'forecast',2.0e-8_dp,largest)
            pred=fit%predict(1,n+h)
            if (size(pred)/=n+h) error stop 'Wrong in-sample/out-of-sample prediction length'
            call check(pred(1:n),fitted+season,k,'in-sample prediction',2.0e-8_dp,largest)
            call check(pred(n+1:n+h),mean,k,'out-of-sample prediction',2.0e-8_dp,largest)
            got=fit%forecast_variance(h)
            if (model_id==1) then
                call check(got,variance,k,'AR forecast variances',2.0e-8_dp,largest)
            else
                if (.not.all(ieee_is_nan(got))) error stop 'Non-AR backend returned invented variances'
            end if
        end if
        deallocate(y,season,adjusted,fitted,base,sf,mean,variance)
    end do
    close(unit)
    fit=stl_forecast_fit([1.0_dp,2.0_dp,3.0_dp],5)
    if (fit%status==0) error stop 'Invalid seasonal period accepted'
    fit=stl_forecast_fit([1.0_dp,2.0_dp,3.0_dp,nan,5.0_dp,6.0_dp,7.0_dp],3)
    if (fit%status==0) error stop 'Nonfinite data accepted'
    fit=stl_forecast_fit([(real(i,dp)+sin(real(i,dp)),i=1,30)],5,model='banana')
    if (fit%status==0) error stop 'Invalid forecasting model accepted'
    fit=stl_forecast_fit([(real(i,dp)+sin(real(i,dp)),i=1,30)],5,model='autoreg',lags=-1)
    if (fit%status==0) error stop 'Invalid AR lags accepted'
    fit=stl_forecast_fit([(real(i,dp)+sin(real(i,dp)),i=1,30)],5,model='holt',initial_level=5.0_dp)
    if (fit%status==0) error stop 'Incomplete Holt initialization accepted'
    fit=stl_forecast_fit([(real(i,dp)+sin(real(i,dp)),i=1,30)],5,model='external')
    if (fit%status/=0) error stop 'External fit rejected'
    if (size(fit%reseasonalize([nan]))/=0) error stop 'Nonfinite external forecast accepted'
    if (size(fit%seasonal_forecast(-1))/=0) error stop 'Negative forecast horizon accepted'
    ! Also exercise automatic smoothing parameter and initial-state optimization.
    fit=stl_forecast_fit([(10.0_dp+0.06_dp*real(i,dp) &
        +1.0_dp*sin(acos(-1.0_dp)*real(i,dp)/3.0_dp) &
        +0.1_dp*sin(0.37_dp*real(i,dp)),i=1,90)],6,model='ses')
    if (fit%status/=0) then
        print *, 'SES automatic fit: ',trim(fit%message)
        error stop 'SES automatic fit failed'
    end if
    got=fit%forecast(10)
    if (size(got)/=10.or..not.all(ieee_is_finite(got))) error stop 'SES auto forecast invalid'
    fit=stl_forecast_fit([(10.0_dp+0.06_dp*real(i,dp) &
        +1.0_dp*sin(acos(-1.0_dp)*real(i,dp)/3.0_dp) &
        +0.1_dp*sin(0.37_dp*real(i,dp)),i=1,90)],6,model='holt')
    if (fit%status/=0) then
        print *, 'Holt automatic fit: ',trim(fit%message)
        error stop 'Holt automatic fit failed'
    end if
    got=fit%forecast(10)
    if (size(got)/=10.or..not.all(ieee_is_finite(got))) error stop 'Holt auto forecast invalid'
    print '(a,i0,a,es12.3)','STLForecast reference cases passed: ',ncases,', maximum scaled error = ',largest
contains
    subroutine check(a,b,case_id,tag,tol,max_error)
        real(dp), intent(in) :: a(:)       !! computed values
        real(dp), intent(in) :: b(:)       !! reference values
        integer, intent(in) :: case_id    !! case label
        character(len=*), intent(in) :: tag !! field name
        real(dp), intent(in) :: tol        !! relative-scaled acceptance threshold
        real(dp), intent(inout) :: max_error !! global maximum error
        real(dp) :: discrepancy,scale
        integer :: j
        if(size(a)/=size(b)) then
            print *, 'size mismatch case',case_id,' field ',tag
            error stop 'Array extent mismatch'
        end if
        do j=1,size(a)
            if (ieee_is_nan(b(j))) then
                if (.not.ieee_is_nan(a(j))) then
                    print *, 'NaN mismatch case',case_id,' field ',tag,' at',j
                    error stop 'Expected missing value'
                end if
                cycle
            end if
            if (.not.ieee_is_finite(a(j))) then
                print *, 'nonfinite case',case_id,' field ',tag,' at',j
                error stop 'Unexpected nonfinite value'
            end if
            scale=max(1.0_dp,abs(a(j)),abs(b(j)))
            discrepancy=abs(a(j)-b(j))/scale
            max_error=max(max_error,discrepancy)
            if (discrepancy>tol) then
                print *, 'CASE',case_id,'FIELD',tag,'index',j
                print *, 'calculated ',a(j),' expected ',b(j),' relscaled ',discrepancy
                error stop 'STLForecast statsmodels reference mismatch'
            end if
        end do
    end subroutine check
end program test_stl_forecast
