! SPDX-License-Identifier: MIT
! Theta forecasting (Assimakopoulos-Nikolopoulos / Hyndman-Billah).
! OLS trend, known-initial-level SES, optional classical seasonal decomposition,
! and ACF-based seasonality test as in statsmodels.tsa.forecasting.theta.
! Independent portable Fortran 2008 implementation.
module statsmodels_theta
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: seasonal_critical_value=2.705543454095404_dp

    public :: theta_fit, theta_results, theta_components

    type :: theta_components
        !! Components of a Theta forecast, before seasonal recombination.
        real(dp), allocatable :: trend(:)     !! undamped trend forecast component (steps)
        real(dp), allocatable :: ses(:)       !! flat one-step SES forecast (steps)
        real(dp), allocatable :: seasonal(:)  !! additive offsets or multiplicative factors (steps)
    end type theta_components

    type :: theta_results
        !! Theta model fit, corresponding to ThetaModel.fit(use_mle=False).
        integer :: status=1                   !! 0 success; 1 invalid input; 2 numerical issue
        integer :: nobs=0                     !! original time-series length
        integer :: period=0                   !! seasonal period; 0 if not specified
        integer :: iterations=0               !! SES smoothing coefficient search steps
        character(len=200) :: message='Not fitted' !! diagnostic or success message
        character(len=3) :: method='add'       !! 'add' or 'mul' seasonality
        logical :: deseasonalized=.false.     !! seasonal factors actually removed
        logical :: use_test=.false.           !! ACF seasonality test performed
        logical :: difference=.false.         !! differenced before seasonality test
        logical :: optimized=.false.          !! SES smoothing coefficient estimated
        logical :: converged=.false.          !! alpha optimizer converged or coefficient fixed
        real(dp) :: seasonality_stat=0.0_dp   !! lag-period ACF chi-square statistic
        real(dp) :: b0=0.0_dp                 !! OLS linear time trend slope
        real(dp) :: alpha=0.0_dp              !! SES smoothing coefficient
        real(dp) :: one_step=0.0_dp           !! first out-of-sample SES prediction
        real(dp) :: ses_sse=0.0_dp            !! SES sum squared errors (initial error zero)
        real(dp) :: ses_sigma2=0.0_dp         !! SES SSE/n, NOT IMA(1,1) ML variance
        real(dp), allocatable :: seasonal_factors(:)  !! periodic pattern indexed from t=1
        real(dp), allocatable :: adjusted_y(:)        !! deseasonalized input (nobs)
        real(dp), allocatable :: fittedvalues(:)      !! in-sample SES one-step predictions
        real(dp), allocatable :: resid(:)             !! SES one-step errors (adjusted scale)
        real(dp), allocatable :: level(:)             !! SES filtered levels (adjusted scale)
    contains
        procedure :: forecast => theta_forecast
        procedure :: forecast_components => theta_forecast_components
    end type theta_results

contains

    function theta_fit(y,period,deseasonalize,use_test,method,difference, &
                       smoothing_level,max_iter,tol) result(res)
        !! Fit Theta method by OLS trend and SES. Follows statsmodels 0.14.6
        !! ThetaModel.fit(use_mle=False), without its ARIMA-based MLE mode.
        real(dp), intent(in) :: y(:)                  !! finite series, n >= 3
        integer, intent(in), optional :: period       !! seasonal cycle length >= 2 if deseasonalized
        logical, intent(in), optional :: deseasonalize !! remove seasonality (default true)
        logical, intent(in), optional :: use_test     !! ACF test before adjustment (default true)
        character(len=*), intent(in), optional :: method !! 'auto','add','mul' (default 'auto')
        logical, intent(in), optional :: difference   !! difference data for seasonal test (default false)
        real(dp), intent(in), optional :: smoothing_level !! fixed SES alpha 0..1, if supplied
        integer, intent(in), optional :: max_iter      !! SES bounded search budget (default 400)
        real(dp), intent(in), optional :: tol          !! alpha search tolerance (default 1e-11)
        type(theta_results) :: res
        real(dp), allocatable :: z(:), seasonal(:), diff_y(:)
        real(dp) :: mid,den,stat,alpha,tolerance,mean_z
        integer :: n,m,limit,i
        logical :: do_deseasonalize,test_season,needed,converged
        character(len=16) :: selected_method

        n=size(y)
        res%message='Theta requires at least 3 finite observations'
        if (n<3) return
        if (.not.all(ieee_is_finite(y))) return
        res%nobs=n

        do_deseasonalize=.true.
        if (present(deseasonalize)) do_deseasonalize=deseasonalize
        test_season=do_deseasonalize
        if (present(use_test)) test_season=do_deseasonalize.and.use_test
        res%use_test=test_season
        res%difference=.false.
        if (present(difference)) res%difference=difference
        m=0
        if (present(period)) m=period
        res%period=m
        if (do_deseasonalize) then
            res%message='Seasonality adjustment requires period >= 2 and two complete seasons'
            if (m<2 .or. n<2*m) return
        else if (present(period)) then
            if (m<2) then
                res%message='When supplied, period must be >= 2'
                return
            end if
        end if
        selected_method='auto'
        if (present(method)) selected_method=lowercase(trim(adjustl(method)))
        select case(trim(selected_method))
        case('auto')
            if (minval(y)>0.0_dp) then
                res%method='mul'
            else
                res%method='add'
            end if
        case('add','additive')
            res%method='add'
        case('mul','multiplicative')
            res%method='mul'
        case default
            res%message='method must be auto, additive/add or multiplicative/mul'
            return
        end select
        if (do_deseasonalize.and.res%method=='mul'.and.any(y<=0.0_dp)) then
            res%message='Multiplicative seasonality requires positive data'
            return
        end if
        limit=400
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-11_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not.ieee_is_finite(tolerance)) then
            res%message='Invalid optimizer options'
            return
        end if
        if (tolerance<=0.0_dp) then
            res%message='Optimizer tolerance must be positive'
            return
        end if
        alpha=0.0_dp
        if (present(smoothing_level)) then
            alpha=smoothing_level
            if (.not.ieee_is_finite(alpha)) then
                res%message='smoothing_level must be finite and between 0 and 1'
                return
            end if
            if (alpha<0.0_dp.or.alpha>1.0_dp) then
                res%message='smoothing_level must be between 0 and 1'
                return
            end if
        end if

        needed=do_deseasonalize
        if (test_season) then
            if (res%difference) then
                allocate(diff_y(n-1))
                diff_y=y(2:n)-y(1:n-1)
                stat=seasonality_test(diff_y,m)
            else
                stat=seasonality_test(y,m)
            end if
            res%seasonality_stat=stat
            needed=stat>seasonal_critical_value
        end if
        allocate(z(n))
        z=y
        allocate(seasonal(0))
        if (needed) then
            deallocate(seasonal)
            allocate(seasonal(m))
            call decompose_periodic(y,m,res%method,seasonal)
            if (res%method=='mul'.and.any(seasonal<=0.0_dp)) then
                res%method='add'
                call decompose_periodic(y,m,res%method,seasonal)
            end if
            if (.not.all(ieee_is_finite(seasonal))) then
                res%message='Seasonal decomposition produced invalid factors'
                return
            end if
            do i=1,n
                if (res%method=='mul') then
                    if (abs(seasonal(mod(i-1,m)+1))<=tiny(1.0_dp)) then
                        res%message='Seasonal factor is zero'
                        return
                    end if
                    z(i)=y(i)/seasonal(mod(i-1,m)+1)
                else
                    z(i)=y(i)-seasonal(mod(i-1,m)+1)
                end if
            end do
            if (.not.all(ieee_is_finite(z))) then
                res%message='Nonfinite deseasonalized observations'
                return
            end if
        end if
        res%deseasonalized=needed
        res%seasonal_factors=seasonal
        res%adjusted_y=z

        ! Orthogonal centered-time OLS: b0 = Cov(t,y)/Var(t), t=0..n-1.
        mid=0.5_dp*real(n-1,dp)
        den=real(n,dp)*(real(n,dp)**2-1.0_dp)/12.0_dp
        res%b0=0.0_dp
        mean_z=sum(z)/real(n,dp)
        do i=1,n
            res%b0=res%b0+(real(i-1,dp)-mid)*(z(i)-mean_z)
        end do
        res%b0=res%b0/den

        if (.not.present(smoothing_level)) then
            call fit_alpha(z,limit,tolerance,alpha,res%iterations,converged)
            res%optimized=.true.
        else
            converged=.true.
        end if
        res%alpha=alpha
        res%converged=converged
        allocate(res%fittedvalues(n),res%resid(n),res%level(n))
        call ses_filter(z,alpha,res%fittedvalues,res%resid,res%level,res%one_step,res%ses_sse)
        res%ses_sigma2=res%ses_sse/real(n,dp)
        res%status=0
        res%message='Theta OLS/SES fit successful'
        if (.not.converged) then
            res%status=2
            res%message='SES alpha search reached iteration limit'
        end if
    end function theta_fit

    function theta_forecast_components(self,steps) result(comp)
        class(theta_results), intent(in) :: self !! successful model fit
        integer, intent(in) :: steps            !! number of forecast periods; nonnegative
        type(theta_components) :: comp
        integer :: h,n,m
        real(dp) :: trend_h
        allocate(comp%trend(0),comp%ses(0),comp%seasonal(0))
        if (self%status/=0 .and. self%status/=2) return
        if (steps<=0) return
        n=self%nobs
        deallocate(comp%trend,comp%ses,comp%seasonal)
        allocate(comp%trend(steps),comp%ses(steps),comp%seasonal(steps))
        comp%ses=self%one_step
        if (self%method=='mul') then
            comp%seasonal=1.0_dp
        else
            comp%seasonal=0.0_dp
        end if
        do h=1,steps
            ! Continuous alpha->0 limit avoids subtractive cancellation.
            if (self%alpha<=1.0e-10_dp) then
                trend_h=real(n+h-1,dp)
            else
                trend_h=real(h-1,dp)+(1.0_dp-(1.0_dp-self%alpha)**n)/self%alpha
            end if
            comp%trend(h)=self%b0*trend_h
        end do
        if (self%deseasonalized) then
            m=self%period
            do h=1,steps
                comp%seasonal(h)=self%seasonal_factors(mod(n+h-1,m)+1)
            end do
        end if
    end function theta_forecast_components

    function theta_forecast(self,steps,theta) result(fcast)
        !! Forecast using theta>=1.  theta=2 is standard; +infinity is undamped.
        class(theta_results), intent(in) :: self !! fitted model
        integer, intent(in) :: steps             !! horizon (nonnegative)
        real(dp), intent(in), optional :: theta   !! theta weight, >=1; default 2
        real(dp), allocatable :: fcast(:)
        type(theta_components) :: comp
        real(dp) :: theta_value,weight
        allocate(fcast(0))
        if ((self%status/=0.and.self%status/=2).or.steps<=0) return
        theta_value=2.0_dp
        if (present(theta)) theta_value=theta
        if (theta_value<1.0_dp.or.ieee_is_nan(theta_value)) return
        weight=1.0_dp
        if (theta_value<4.0_dp/epsilon(1.0_dp)) weight=(theta_value-1.0_dp)/theta_value
        comp=self%forecast_components(steps)
        deallocate(fcast)
        allocate(fcast(steps))
        fcast=weight*comp%trend+comp%ses
        if (self%deseasonalized) then
            if (self%method=='mul') then
                fcast=fcast*comp%seasonal
            else
                fcast=fcast+comp%seasonal
            end if
        end if
    end function theta_forecast

    function lowercase(s) result(out)
        character(len=*), intent(in) :: s !! string input
        character(len=len(s)) :: out
        integer :: j,k
        out=s
        do j=1,len(s)
            k=iachar(out(j:j))
            if (k>=iachar('A').and.k<=iachar('Z')) out(j:j)=achar(k+32)
        end do
    end function lowercase

    real(dp) function seasonality_test(y,period) result(stat)
        !! Statsmodels ThetaModel ACF test: n*rho(m)^2/sum(rho(0:m-1)^2).
        real(dp), intent(in) :: y(:) !! series, possibly first-differenced
        integer, intent(in) :: period !! tested seasonal lag
        real(dp) :: mid,den,lagval,denom,rm
        integer :: n,j,k
        n=size(y)
        stat=0.0_dp
        if (period>=n.or.period<1) return
        mid=sum(y)/real(n,dp)
        den=sum((y-mid)**2)
        if (den<=tiny(1.0_dp)) return
        denom=1.0_dp
        rm=0.0_dp
        do k=1,period
            lagval=0.0_dp
            do j=k+1,n
                lagval=lagval+(y(j)-mid)*(y(j-k)-mid)
            end do
            lagval=lagval/den
            if (k<period) denom=denom+lagval**2
            if (k==period) rm=lagval
        end do
        stat=real(n,dp)*rm**2/denom
    end function seasonality_test

    subroutine decompose_periodic(y,period,method,seasonal)
        !! Classical centered moving-average seasonal decomposition, matching
        !! statsmodels.tsa.seasonal.seasonal_decompose(..., two_sided=True).
        real(dp), intent(in) :: y(:) !! time series with >=2m observations
        integer, intent(in) :: period !! cycle length m>=2
        character(len=3), intent(in) :: method !! 'add' or 'mul'
        real(dp), intent(out) :: seasonal(period) !! normalized periodic factors
        integer :: n,m,half,i,j,phase
        real(dp) :: trend,adjusted,avg
        real(dp) :: counts(period)
        n=size(y)
        m=period
        half=m/2
        counts=0.0_dp
        seasonal=0.0_dp
        do i=half+1,n-half
            trend=0.0_dp
            if (mod(m,2)==0) then
                trend=0.5_dp*(y(i-half)+y(i+half))
                do j=-half+1,half-1
                    trend=trend+y(i+j)
                end do
            else
                do j=-half,half
                    trend=trend+y(i+j)
                end do
            end if
            trend=trend/real(m,dp)
            if (method=='mul') then
                if (trend<=tiny(1.0_dp)) then
                    seasonal=0.0_dp
                    return
                end if
                adjusted=y(i)/trend
            else
                adjusted=y(i)-trend
            end if
            phase=mod(i-1,m)+1
            seasonal(phase)=seasonal(phase)+adjusted
            counts(phase)=counts(phase)+1.0_dp
        end do
        do phase=1,m
            if (counts(phase)>0.0_dp) seasonal(phase)=seasonal(phase)/counts(phase)
        end do
        avg=sum(seasonal)/real(m,dp)
        if (method=='mul') then
            if (abs(avg)>tiny(avg)) seasonal=seasonal/avg
        else
            seasonal=seasonal-avg
        end if
    end subroutine decompose_periodic

    subroutine ses_filter(y,alpha,fitted,resid,level,one_step,sse)
        real(dp), intent(in) :: y(:)      !! observations, n>=3
        real(dp), intent(in) :: alpha     !! SES smoothing 0..1
        real(dp), intent(out) :: fitted(:) !! one-step predictions (n)
        real(dp), intent(out) :: resid(:) !! one-step SES errors (n)
        real(dp), intent(out) :: level(:) !! filtered levels (n)
        real(dp), intent(out) :: one_step !! first forecast outside sample
        real(dp), intent(out) :: sse      !! sum squared one-step errors
        real(dp) :: state
        integer :: i
        state=y(1)
        sse=0.0_dp
        do i=1,size(y)
            fitted(i)=state
            resid(i)=y(i)-state
            sse=sse+resid(i)**2
            state=state+alpha*resid(i)
            level(i)=state
        end do
        one_step=state
    end subroutine ses_filter

    real(dp) function ses_objective(y,alpha) result(sse)
        real(dp), intent(in) :: y(:) !! data, n
        real(dp), intent(in) :: alpha !! smoothing coefficient
        real(dp) :: state,err
        integer :: i
        state=y(1)
        sse=0.0_dp
        do i=2,size(y)
            err=y(i)-state
            sse=sse+err*err
            state=state+alpha*err
        end do
    end function ses_objective

    subroutine fit_alpha(y,limit,tol,alpha,iterations,converged)
        !! Golden-section search constrained to statsmodels' [1e-4,1-1e-4].
        real(dp), intent(in) :: y(:)  !! observations
        integer, intent(in) :: limit !! maximum iterations
        real(dp), intent(in) :: tol  !! absolute tolerance
        real(dp), intent(out) :: alpha !! bounded minimizer
        integer, intent(out) :: iterations !! iterations used
        logical, intent(out) :: converged  !! stopped by tolerance
        real(dp), parameter :: frac=0.6180339887498948482_dp
        real(dp) :: a,b,c,d,fc,fd
        a=0.0001_dp
        b=0.9999_dp
        c=b-frac*(b-a)
        d=a+frac*(b-a)
        fc=ses_objective(y,c)
        fd=ses_objective(y,d)
        converged=.false.
        iterations=0
        do iterations=1,limit
            if (b-a<=tol*(1.0_dp+abs(a)+abs(b))) then
                converged=.true.
                exit
            end if
            if (fc<=fd) then
                b=d
                d=c
                fd=fc
                c=b-frac*(b-a)
                fc=ses_objective(y,c)
            else
                a=c
                c=d
                fc=fd
                d=a+frac*(b-a)
                fd=ses_objective(y,d)
            end if
        end do
        if (iterations>limit) iterations=limit
        alpha=0.5_dp*(a+b)
    end subroutine fit_alpha

end module statsmodels_theta
