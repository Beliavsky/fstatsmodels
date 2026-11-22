! SPDX-License-Identifier: MIT
! STL-based forecasting as in statsmodels.tsa.forecasting.stl (0.14.6).
! Additive seasonal adjustment, fitted nonseasonal model, cyclic extrapolation.
! STL uses the existing BSD-3-Clause implementation; see THIRD_PARTY_NOTICES.md.
module statsmodels_stl_forecast
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_seasonal, only : stl_fit, seasonal_decomposition_results
    use statsmodels_exponential_smoothing, only : holt_winters_fit, holt_winters_results
    implicit none
    private
    integer, parameter :: dp=real64
    public :: stl_forecast_fit, stl_forecast_results, stl_forecast_components

    type :: stl_forecast_components
        real(dp), allocatable :: nonseasonal(:) !! forecast from fitted nonseasonal model
        real(dp), allocatable :: seasonal(:)    !! repeated final complete STL seasonal cycle
        real(dp), allocatable :: mean(:)        !! sum of nonseasonal and seasonal forecasts
    end type stl_forecast_components

    type :: stl_forecast_results
        type(seasonal_decomposition_results) :: decomposition !! fitted STL result
        type(holt_winters_results) :: smoothing_fit !! nonseasonal SES/Holt fit, when selected
        real(dp), allocatable :: adjusted(:)    !! y - STL seasonal component
        real(dp), allocatable :: model_fitted(:) !! fitted nonseasonal series (NaN for AR initial lags)
        real(dp), allocatable :: ar_coeff(:)    !! AR(1)..AR(p) coefficient estimates
        real(dp) :: ar_intercept=0.0_dp          !! estimated AR intercept, if selected
        real(dp) :: sigma2=0.0_dp              !! innovation MLE variance, AR or smoothing
        integer :: nobs=0                      !! number of observations
        integer :: period=0                    !! period in time units
        integer :: lags=0                      !! autoregressive lag order
        integer :: status=1                    !! 0 means successful STL and backend fitting
        logical :: has_intercept=.true.        !! AR includes an intercept
        character(len=12) :: model='autoreg'   !! autoreg, ses, holt or external
        character(len=200) :: message='Not fitted'
    contains
        procedure :: forecast => stl_forecast_mean
        procedure :: forecast_components => stl_forecast_parts
        procedure :: seasonal_forecast => stl_forecast_seasonal
        procedure :: reseasonalize => stl_forecast_reseasonalize
        procedure :: predict => stl_forecast_predict
        procedure :: forecast_variance => stl_forecast_variance
    end type stl_forecast_results

contains

    function stl_forecast_fit(y,period,model,lags,ar_trend,seasonal,trend,low_pass, &
                              seasonal_deg,trend_deg,low_pass_deg,robust, &
                              seasonal_jump,trend_jump,low_pass_jump,inner_iter,outer_iter, &
                              smoothing_level,smoothing_trend,initial_level,initial_trend,optimized) result(res)
        !! Fit STL, then fit a nonseasonal model to y - seasonal.
        !! For arbitrary models, select 'external', fit your model to result%adjusted,
        !! and call result%reseasonalize(model_forecast). This is equivalent to
        !! statsmodels' STLForecast with a custom model class.
        real(dp), intent(in) :: y(:)                    !! observed finite series, (n)
        integer, intent(in) :: period                   !! seasonal length >= 2
        character(len=*), intent(in), optional :: model !! 'autoreg'(default),'ses','holt','external'
        integer, intent(in), optional :: lags           !! AR lag order, default 1
        character(len=*), intent(in), optional :: ar_trend !! AR 'c' or 'n' (default 'c')
        integer, intent(in), optional :: seasonal       !! STL odd seasonal smoothing window
        integer, intent(in), optional :: trend          !! STL odd trend smoothing window
        integer, intent(in), optional :: low_pass       !! STL odd low-pass smoothing window
        integer, intent(in), optional :: seasonal_deg   !! STL seasonal polynomial degree, 0 or 1
        integer, intent(in), optional :: trend_deg      !! STL trend polynomial degree, 0 or 1
        integer, intent(in), optional :: low_pass_deg   !! STL low-pass degree, 0 or 1
        logical, intent(in), optional :: robust         !! STL robust smoothing
        integer, intent(in), optional :: seasonal_jump  !! STL interpolation step
        integer, intent(in), optional :: trend_jump     !! STL interpolation step
        integer, intent(in), optional :: low_pass_jump  !! STL interpolation step
        integer, intent(in), optional :: inner_iter     !! STL inner iterations
        integer, intent(in), optional :: outer_iter     !! STL robustness iterations
        real(dp), intent(in), optional :: smoothing_level !! fixed HW alpha if supplied
        real(dp), intent(in), optional :: smoothing_trend !! fixed HW beta for Holt
        real(dp), intent(in), optional :: initial_level !! known pre-sample level for SES/Holt
        real(dp), intent(in), optional :: initial_trend !! known pre-sample trend for Holt
        logical, intent(in), optional :: optimized     !! optimize unspecified smoothing parameters
        type(stl_forecast_results) :: res
        character(len=12) :: selected
        character(len=1) :: tr
        logical :: do_opt
        integer :: n,p

        n=size(y)
        res%message='STLForecast requires finite data and at least one complete period'
        if (n<period.or.period<2) return
        if (.not.all(ieee_is_finite(y))) return
        selected='autoreg'
        if (present(model)) selected=trim(adjustl(lowercase(model)))
        select case (selected)
        case ('ar','autoreg')
            res%model='autoreg'
        case ('ses','holt','external')
            res%model=selected
        case default
            res%message='model must be autoreg, ses, holt or external'
            return
        end select
        res%decomposition=stl_fit(y,period,seasonal=seasonal,trend=trend,low_pass=low_pass, &
            seasonal_deg=seasonal_deg,trend_deg=trend_deg,low_pass_deg=low_pass_deg,robust=robust, &
            seasonal_jump=seasonal_jump,trend_jump=trend_jump,low_pass_jump=low_pass_jump, &
            inner_iter=inner_iter,outer_iter=outer_iter)
        if (res%decomposition%status/=0) then
            res%message=res%decomposition%message
            return
        end if
        res%nobs=n
        res%period=period
        res%adjusted=y-res%decomposition%seasonal
        res%model_fitted=spread(ieee_value(0.0_dp,ieee_quiet_nan),1,n)
        select case (res%model)
        case ('autoreg')
            p=1
            if (present(lags)) p=lags
            tr='c'
            if (present(ar_trend)) tr=trim(adjustl(ar_trend))
            if (tr/='c'.and.tr/='n') then
                res%message='ar_trend must be c or n'
                return
            end if
            res%has_intercept=(tr=='c')
            res%lags=p
            if (p<0.or.n<2*p+3.or.(p==0.and.tr=='n')) then
                res%message='AutoReg needs 0 <= lags and at least 2*lags+3 observations'
                return
            end if
            call fit_autoreg(res)
            if (res%status/=0) return
        case ('ses','holt')
            if (present(initial_level)) then
                if (.not.ieee_is_finite(initial_level)) then
                    res%message='initial_level must be finite'
                    return
                end if
                if (res%model=='holt'.and..not.present(initial_trend)) then
                    res%message='Holt known initialization also requires initial_trend'
                    return
                end if
            else if (present(initial_trend)) then
                res%message='initial_trend requires initial_level'
                return
            end if
            do_opt=.true.
            if (present(optimized)) do_opt=optimized
            if (present(initial_level)) then
                if (res%model=='holt') then
                    res%smoothing_fit=holt_winters_fit(res%adjusted,trend='add',seasonal='none', &
                        smoothing_level=smoothing_level,smoothing_trend=smoothing_trend, &
                        initialization_method='known',initial_level=initial_level, &
                        initial_trend=initial_trend,optimized=do_opt)
                else
                    res%smoothing_fit=holt_winters_fit(res%adjusted,trend='none',seasonal='none', &
                        smoothing_level=smoothing_level,initialization_method='known', &
                        initial_level=initial_level,optimized=do_opt)
                end if
            else
                if (res%model=='holt') then
                    res%smoothing_fit=holt_winters_fit(res%adjusted,trend='add',seasonal='none', &
                        smoothing_level=smoothing_level,smoothing_trend=smoothing_trend, &
                        initialization_method='estimated',optimized=do_opt)
                else
                    res%smoothing_fit=holt_winters_fit(res%adjusted,trend='none',seasonal='none', &
                        smoothing_level=smoothing_level,initialization_method='estimated',optimized=do_opt)
                end if
            end if
            if (res%smoothing_fit%status/=0) then
                res%message='Holt-Winters backend: '//trim(res%smoothing_fit%message)
                return
            end if
            res%model_fitted=res%smoothing_fit%fittedvalues
            res%sigma2=res%smoothing_fit%sigma2
            res%status=0
        case ('external')
            ! Caller supplies nonseasonal predictions from any backend. No model fit here.
            res%status=0
        end select
        res%message='OK'
    end function stl_forecast_fit

    subroutine fit_autoreg(res)
        !! Conditional OLS fit using twice reorthogonalized modified Gram-Schmidt QR.
        type(stl_forecast_results), intent(inout) :: res !! STL fit and deseasonalized series
        real(dp), allocatable :: x(:,:), q(:,:), r(:,:), v(:), b(:), rhs(:), y(:)
        real(dp) :: delta, normcol, tolerance
        integer :: p,n,k,ne,i,j,pass,offset
        n=res%nobs
        p=res%lags
        ne=n-p
        offset=0
        if (res%has_intercept) offset=1
        k=p+offset
        allocate(x(ne,k),q(ne,k),r(k,k),v(ne),b(k),rhs(k),y(ne))
        y=res%adjusted(p+1:n)
        x=0.0_dp
        if (res%has_intercept) x(:,1)=1.0_dp
        do j=1,p
            x(:,j+offset)=res%adjusted(p+1-j:n-j)
        end do
        r=0.0_dp
        q=0.0_dp
        do j=1,k
            v=x(:,j)
            normcol=sqrt(sum(v*v))
            tolerance=1.0e-11_dp*max(1.0_dp,normcol)
            do pass=1,2
                do i=1,j-1
                    delta=dot_product(q(:,i),v)
                    r(i,j)=r(i,j)+delta
                    v=v-delta*q(:,i)
                end do
            end do
            r(j,j)=sqrt(sum(v*v))
            if (.not.ieee_is_finite(r(j,j)).or.r(j,j)<=tolerance) then
                res%message='AutoReg design is rank deficient'
                return
            end if
            q(:,j)=v/r(j,j)
        end do
        rhs=matmul(transpose(q),y)
        do i=k,1,-1
            b(i)=(rhs(i)-dot_product(r(i,i+1:k),b(i+1:k)))/r(i,i)
        end do
        if (.not.all(ieee_is_finite(b))) then
            res%message='AutoReg regression coefficients were nonfinite'
            return
        end if
        res%ar_intercept=0.0_dp
        if (res%has_intercept) res%ar_intercept=b(1)
        res%ar_coeff=b(offset+1:k)
        res%model_fitted(p+1:n)=matmul(x,b)
        res%sigma2=sum((y-res%model_fitted(p+1:n))**2)/real(ne,dp)
        res%status=0
    end subroutine fit_autoreg

    function stl_forecast_seasonal(self,steps) result(season)
        !! Repeat the final complete STL seasonal cycle, regardless of phase.
        class(stl_forecast_results), intent(in) :: self !! fitted STL result
        integer, intent(in) :: steps                  !! horizon >= 0
        real(dp), allocatable :: season(:)             !! future seasonal component, (steps)
        integer :: i,n,p
        allocate(season(0))
        if (self%status/=0.or.steps<0) return
        n=self%nobs
        p=self%period
        if (p<1.or.n<p) return
        deallocate(season)
        allocate(season(steps))
        do i=1,steps
            season(i)=self%decomposition%seasonal(n-p+mod(i-1,p)+1)
        end do
    end function stl_forecast_seasonal

    function stl_forecast_reseasonalize(self,base) result(mean)
        !! Compose arbitrary externally fitted model forecast with STL seasonality.
        class(stl_forecast_results), intent(in) :: self !! successful STL fit
        real(dp), intent(in) :: base(:)               !! future nonseasonal mean, (steps)
        real(dp), allocatable :: mean(:)              !! future forecast, (steps)
        real(dp), allocatable :: season(:)
        allocate(mean(0))
        if (self%status/=0.or..not.all(ieee_is_finite(base))) return
        season=self%seasonal_forecast(size(base))
        if (size(season)/=size(base)) return
        mean=base+season
    end function stl_forecast_reseasonalize

    function model_forecast(self,steps) result(mean)
        !! Native AutoReg or Holt-Winters forecast of the deseasonalized series.
        class(stl_forecast_results), intent(in) :: self !! fitted object
        integer, intent(in) :: steps                  !! forecast horizon >= 0
        real(dp), allocatable :: mean(:)               !! nonseasonal prediction, (steps)
        real(dp), allocatable :: history(:)
        integer :: i,j,n,p
        allocate(mean(0))
        if (self%status/=0.or.steps<0) return
        if (self%model=='external') return
        select case (self%model)
        case ('autoreg')
            deallocate(mean)
            allocate(mean(steps))
            p=self%lags
            n=self%nobs
            history=[self%adjusted,spread(0.0_dp,1,steps)]
            do i=1,steps
                mean(i)=self%ar_intercept
                do j=1,p
                    mean(i)=mean(i)+self%ar_coeff(j)*history(n+i-j)
                end do
                history(n+i)=mean(i)
            end do
        case ('ses','holt')
            mean=self%smoothing_fit%forecast(steps)
        end select
    end function model_forecast

    function stl_forecast_parts(self,steps) result(parts)
        !! Return separately the seasonal and base-model forecast components.
        class(stl_forecast_results), intent(in) :: self !! fitted object
        integer, intent(in) :: steps                  !! forecast horizon >= 0
        type(stl_forecast_components) :: parts
        parts%seasonal=self%seasonal_forecast(steps)
        parts%nonseasonal=model_forecast(self,steps)
        allocate(parts%mean(0))
        if (size(parts%seasonal)/=size(parts%nonseasonal)) return
        if (steps<0.or.self%status/=0.or.self%model=='external') return
        parts%mean=parts%seasonal+parts%nonseasonal
    end function stl_forecast_parts

    function stl_forecast_mean(self,steps) result(mean)
        !! Out-of-sample STLForecast predictions, length steps.
        class(stl_forecast_results), intent(in) :: self !! fitted object
        integer, intent(in) :: steps                  !! horizon, nonnegative
        real(dp), allocatable :: mean(:)
        type(stl_forecast_components) :: parts
        parts=self%forecast_components(steps)
        mean=parts%mean
    end function stl_forecast_mean

    function stl_forecast_predict(self,start_index,end_index) result(pred)
        !! In-sample one-step predictions and out-of-sample recursive forecasts.
        !! Indices are 1-based and inclusive; AR initial lags return NaN.
        class(stl_forecast_results), intent(in) :: self !! fitted model
        integer, intent(in) :: start_index            !! first 1-based index, >=1
        integer, intent(in) :: end_index              !! final 1-based index, >= start
        real(dp), allocatable :: pred(:)              !! forecast means (end-start+1)
        real(dp), allocatable :: future(:)
        integer :: j,t,n
        allocate(pred(0))
        if (self%status/=0.or.self%model=='external') return
        if (start_index<1.or.end_index<start_index) return
        n=self%nobs
        allocate(future(0))
        if (end_index>n) future=self%forecast(end_index-n)
        deallocate(pred)
        allocate(pred(end_index-start_index+1))
        do j=1,size(pred)
            t=start_index+j-1
            if (t<=n) then
                pred(j)=self%model_fitted(t)+self%decomposition%seasonal(t)
            else
                pred(j)=future(t-n)
            end if
        end do
    end function stl_forecast_predict

    function stl_forecast_variance(self,steps) result(variance)
        !! AR conditional forecast error variances; deterministic STL seasonality
        !! adds no estimated variance (same convention as statsmodels STLForecast).
        !! Other backends currently return NaNs, never fabricated intervals.
        class(stl_forecast_results), intent(in) :: self !! fitted object
        integer, intent(in) :: steps                  !! horizon >= 0
        real(dp), allocatable :: variance(:)         !! forecast variance, (steps)
        real(dp), allocatable :: psi(:)
        integer :: h,j,p
        allocate(variance(0))
        if (self%status/=0.or.steps<0) return
        deallocate(variance)
        allocate(variance(steps))
        variance=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%model/='autoreg'.or.steps==0) return
        p=self%lags
        allocate(psi(0:steps-1))
        psi=0.0_dp
        psi(0)=1.0_dp
        do h=1,steps-1
            do j=1,min(p,h)
                psi(h)=psi(h)+self%ar_coeff(j)*psi(h-j)
            end do
        end do
        do h=1,steps
            variance(h)=self%sigma2*sum(psi(0:h-1)**2)
        end do
    end function stl_forecast_variance

    pure function lowercase(str) result(out)
        character(len=*), intent(in) :: str !! string to normalize
        character(len=len(str)) :: out
        integer :: i,j
        out=str
        do i=1,len(str)
            j=iachar(out(i:i))
            if (j>=iachar('A').and.j<=iachar('Z')) out(i:i)=achar(j+32)
        end do
    end function lowercase

end module statsmodels_stl_forecast
