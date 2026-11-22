! SPDX-License-Identifier: MIT
! Holt-Winters recursions and ETS innovations state-space models.
! Independent portable Fortran 2008 implementation; no Python runtime needed.
module statsmodels_exponential_smoothing
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: min_positive=1.0e-12_dp
    public :: holt_winters_fit, holt_winters_results, ets_fit, ets_results
    public :: smoothing_results

    type :: smoothing_results
        !! Common results for Holt-Winters and innovations ETS models.
        real(dp), allocatable :: fittedvalues(:) !! in-sample one-step predictions (n)
        real(dp), allocatable :: resid(:)        !! HW: y-fitted; ETS: innovations (n)
        real(dp), allocatable :: level(:)        !! filtered level after each observation (n)
        real(dp), allocatable :: trend(:)        !! filtered trend (n), zero if absent
        real(dp), allocatable :: seasonal(:)     !! filtered seasonal effect (n), zero if absent
        real(dp), allocatable :: initial_seasonal(:) !! initial seasonal effects (m)
        real(dp), allocatable :: final_seasonal(:) !! seasonal state for next m forecasts (m)
        real(dp) :: smoothing_level=0.0_dp      !! alpha
        real(dp) :: smoothing_trend=0.0_dp      !! beta: HW level-change weight, ETS innovation weight
        real(dp) :: smoothing_seasonal=0.0_dp   !! gamma
        real(dp) :: damping_trend=1.0_dp       !! phi
        real(dp) :: initial_level=0.0_dp       !! initial level, preceding first observation
        real(dp) :: initial_trend=0.0_dp       !! initial trend, preceding first observation
        real(dp) :: sse=0.0_dp                 !! sum of squared innovations
        real(dp) :: sigma2=0.0_dp              !! ML innovation variance (SSE / n)
        real(dp) :: llf=0.0_dp                 !! concentrated Gaussian log likelihood
        real(dp) :: aic=0.0_dp                 !! see model-specific definition
        real(dp) :: bic=0.0_dp                 !! see model-specific definition
        real(dp) :: aicc=0.0_dp                !! corrected information criterion
        integer :: nobs=0                     !! number of observations
        integer :: seasonal_periods=0         !! 0 if nonseasonal; otherwise m >= 2
        integer :: n_params=0                 !! effective parameter count used for IC
        integer :: iterations=0               !! optimizer iterations
        integer :: status=1                   !! 0 success, 1 invalid, 2 iteration limit
        logical :: converged=.false.          !! optimizer convergence, or fixed-parameter evaluation
        logical :: optimized=.false.          !! at least one parameter was estimated numerically
        logical :: ets=.false.                !! ETS innovation model vs Holt-Winters
        logical :: damped_trend=.false.       !! whether phi is active
        character(len=3) :: error_type='add'  !! 'add' or 'mul' (ETS only)
        character(len=3) :: trend_type='non'  !! 'non', 'add', 'mul'
        character(len=3) :: seasonal_type='non' !! 'non', 'add', 'mul'
        character(len=200) :: message='Not fitted' !! status explanation
    contains
        procedure :: forecast => smoothing_forecast
    end type smoothing_results

    type, extends(smoothing_results) :: holt_winters_results
    end type holt_winters_results

    type, extends(smoothing_results) :: ets_results
    end type ets_results

contains

    function holt_winters_fit(y,trend,seasonal,seasonal_periods,damped_trend, &
                             smoothing_level,smoothing_trend,smoothing_seasonal, &
                             damping_trend,initialization_method,initial_level, &
                             initial_trend,initial_seasonal,optimized,max_iter,tol) result(res)
        !! Fit the Holt-Winters error-minimizing recursions, including SES/Holt.
        real(dp), intent(in) :: y(:)                  !! finite, univariate data (n)
        character(len=*), intent(in), optional :: trend !! 'none','add','mul'
        character(len=*), intent(in), optional :: seasonal !! 'none','add','mul'
        integer, intent(in), optional :: seasonal_periods !! observations per cycle
        logical, intent(in), optional :: damped_trend    !! use a damped trend (default F)
        real(dp), intent(in), optional :: smoothing_level !! fixed alpha, 0..1
        real(dp), intent(in), optional :: smoothing_trend !! fixed HW beta, 0..1
        real(dp), intent(in), optional :: smoothing_seasonal !! fixed gamma, 0..1
        real(dp), intent(in), optional :: damping_trend  !! fixed phi, >0..1
        character(len=*), intent(in), optional :: initialization_method !! 'estimated','heuristic','known'
        real(dp), intent(in), optional :: initial_level !! required if initialization='known'
        real(dp), intent(in), optional :: initial_trend !! required with trend and 'known'
        real(dp), intent(in), optional :: initial_seasonal(:) !! length m for 'known'
        logical, intent(in), optional :: optimized      !! estimate unspecified parameters (default T)
        integer, intent(in), optional :: max_iter       !! optimizer iteration cap
        real(dp), intent(in), optional :: tol           !! optimizer stopping tolerance
        type(holt_winters_results) :: res
        call fit_engine(y,.false.,'add',res,trend,seasonal,seasonal_periods,damped_trend, &
            smoothing_level,smoothing_trend,smoothing_seasonal,damping_trend,initialization_method, &
            initial_level,initial_trend,initial_seasonal,optimized,max_iter,tol)
    end function holt_winters_fit

    function ets_fit(y,error,trend,seasonal,seasonal_periods,damped_trend, &
                     smoothing_level,smoothing_trend,smoothing_seasonal, &
                     damping_trend,initialization_method,initial_level, &
                     initial_trend,initial_seasonal,optimized,max_iter,tol) result(res)
        !! Fit an ETS innovations state-space model by concentrated Gaussian ML.
        !! ETS beta and gamma are innovations weights, unlike Holt-Winters beta.
        real(dp), intent(in) :: y(:)                  !! finite, univariate observations (n)
        character(len=*), intent(in), optional :: error !! 'add' (default) or 'mul'
        character(len=*), intent(in), optional :: trend !! 'none','add','mul'
        character(len=*), intent(in), optional :: seasonal !! 'none','add','mul'
        integer, intent(in), optional :: seasonal_periods !! observations per cycle
        logical, intent(in), optional :: damped_trend    !! use a damped trend (default F)
        real(dp), intent(in), optional :: smoothing_level !! fixed alpha, 0..1
        real(dp), intent(in), optional :: smoothing_trend !! fixed ETS beta, 0..alpha
        real(dp), intent(in), optional :: smoothing_seasonal !! fixed gamma, 0..1-alpha
        real(dp), intent(in), optional :: damping_trend  !! fixed phi, >0..1
        character(len=*), intent(in), optional :: initialization_method !! 'estimated','heuristic','known'
        real(dp), intent(in), optional :: initial_level !! required if initialization='known'
        real(dp), intent(in), optional :: initial_trend !! required with trend and 'known'
        real(dp), intent(in), optional :: initial_seasonal(:) !! length m for 'known'
        logical, intent(in), optional :: optimized      !! estimate unspecified parameters (default T)
        integer, intent(in), optional :: max_iter       !! optimizer iteration cap
        real(dp), intent(in), optional :: tol           !! optimizer stopping tolerance
        type(ets_results) :: res
        character(len=3) :: err
        err='add'
        if (present(error)) err=component_name(error)
        call fit_engine(y,.true.,err,res,trend,seasonal,seasonal_periods,damped_trend, &
            smoothing_level,smoothing_trend,smoothing_seasonal,damping_trend,initialization_method, &
            initial_level,initial_trend,initial_seasonal,optimized,max_iter,tol)
    end function ets_fit

    subroutine fit_engine(y,is_ets,error,res,trend,seasonal,seasonal_periods,damped_trend, &
                          smoothing_level,smoothing_trend,smoothing_seasonal,damping_trend, &
                          initialization_method,initial_level,initial_trend,initial_seasonal, &
                          optimized,max_iter,tol)
        real(dp), intent(in) :: y(:)                   !! input series (n)
        logical, intent(in) :: is_ets                  !! use ETS innovation equations
        character(len=*), intent(in) :: error          !! 'add' or 'mul'
        class(smoothing_results), intent(out) :: res  !! fully initialized result
        character(len=*), intent(in), optional :: trend !! trend specification
        character(len=*), intent(in), optional :: seasonal !! seasonal specification
        integer, intent(in), optional :: seasonal_periods !! seasonal period m
        logical, intent(in), optional :: damped_trend   !! damping enabled
        real(dp), intent(in), optional :: smoothing_level !! alpha if fixed
        real(dp), intent(in), optional :: smoothing_trend !! beta if fixed
        real(dp), intent(in), optional :: smoothing_seasonal !! gamma if fixed
        real(dp), intent(in), optional :: damping_trend !! phi if fixed
        character(len=*), intent(in), optional :: initialization_method !! start strategy
        real(dp), intent(in), optional :: initial_level !! initial level
        real(dp), intent(in), optional :: initial_trend !! initial trend
        real(dp), intent(in), optional :: initial_seasonal(:) !! initial seasonal states
        logical, intent(in), optional :: optimized       !! numerical fit requested
        integer, intent(in), optional :: max_iter        !! max optimizer steps
        real(dp), intent(in), optional :: tol            !! numerical stopping tolerance
        real(dp), allocatable :: par(:), best(:)
        integer, allocatable :: indices(:)
        logical, allocatable :: free_param(:)
        integer :: n,m,k,nt,j,limit,iter
        logical :: need_opt,ok,converged,init_est,has_trend,has_season
        real(dp) :: l0,b0,likelihood,sse,tolerance,spread_scale,lower,upper
        real(dp), allocatable :: s0(:)
        character(len=3) :: tkind,skind,ekind
        character(len=20) :: init_method
        n=size(y)
        res%nobs=n
        res%ets=is_ets
        if (n<3) then
            res%message='At least 3 observations are required'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            res%message='All observations must be finite'
            return
        end if
        tkind='non'; skind='non'; ekind=error
        if (present(trend)) tkind=component_name(trend)
        if (present(seasonal)) skind=component_name(seasonal)
        if ((tkind/='non'.and.tkind/='add'.and.tkind/='mul') .or. &
            (skind/='non'.and.skind/='add'.and.skind/='mul') .or. &
            (ekind/='add'.and.ekind/='mul')) then
            res%message='error/trend/seasonal must be none, add or mul as applicable'
            return
        end if
        has_trend=tkind/='non'; has_season=skind/='non'
        res%trend_type=tkind; res%seasonal_type=skind; res%error_type=ekind
        res%damped_trend=.false.
        if (present(damped_trend)) res%damped_trend=damped_trend
        if (res%damped_trend.and..not.has_trend) then
            res%message='A damped trend requires a trend component'
            return
        end if
        m=0
        if (has_season) then
            if (.not.present(seasonal_periods)) then
                res%message='seasonal_periods must be supplied with seasonality'
                return
            end if
            m=seasonal_periods
            if (m<2.or.n<2*m) then
                res%message='Seasonality requires m >= 2 and at least two complete cycles'
                return
            end if
        end if
        res%seasonal_periods=m
        if ((tkind=='mul'.or.skind=='mul'.or.ekind=='mul') .and. any(y<=0.0_dp)) then
            res%message='Multiplicative components require positive observations'
            return
        end if
        init_method='estimated'
        if (present(initialization_method)) init_method=trim(initialization_method)
        if (init_method/='estimated'.and.init_method/='heuristic'.and.init_method/='known') then
            res%message='initialization_method must be estimated, heuristic or known'
            return
        end if
        init_est=init_method=='estimated'
        if (init_method=='known') then
            if (.not.present(initial_level)) then
                res%message='known initialization requires initial_level'
                return
            end if
            if (has_trend.and..not.present(initial_trend)) then
                res%message='known initialization requires initial_trend'
                return
            end if
            if (.not.has_trend.and.present(initial_trend)) then
                res%message='initial_trend supplied without a trend component'
                return
            end if
            if (has_season.and..not.present(initial_seasonal)) then
                res%message='known initialization requires initial_seasonal'
                return
            end if
            if (present(initial_seasonal)) then
                if (size(initial_seasonal)/=m .or. .not.has_season) then
                    res%message='initial_seasonal has wrong size or no seasonal model'
                    return
                end if
            end if
            l0=initial_level; b0=0.0_dp
            if (has_trend) b0=initial_trend
            allocate(s0(m))
            if (has_season) s0=initial_seasonal
        else
            if (present(initial_level).or.present(initial_trend).or.present(initial_seasonal)) then
                res%message='Initial states can be supplied only with known initialization'
                return
            end if
            call initial_states(y,tkind,skind,m,l0,b0,s0)
        end if
        if (.not.ieee_is_finite(l0).or..not.ieee_is_finite(b0)) then
            res%message='Initial level and trend must be finite'
            return
        end if
        if (.not.all(ieee_is_finite(s0))) then
            res%message='Initial seasonal states must be finite'
            return
        end if
        if (tkind=='mul'.and.(l0<=0.0_dp.or.b0<=0.0_dp)) then
            res%message='Multiplicative trend requires positive initial level and trend'
            return
        end if
        if (skind=='mul'.and.(l0<=0.0_dp.or.any(s0<=0.0_dp))) then
            res%message='Multiplicative season requires positive initial level and seasonals'
            return
        end if
        k=6+m
        allocate(par(k),free_param(k))
        par=0.0_dp
        par(1)=0.3_dp
        if (present(smoothing_level)) par(1)=smoothing_level
        if (is_ets.and..not.present(smoothing_level)) then
            lower=0.0001_dp; upper=0.9999_dp
            if (present(smoothing_trend)) lower=max(lower,smoothing_trend+1.0e-4_dp)
            if (present(smoothing_seasonal)) upper=min(upper,1.0_dp-smoothing_seasonal-1.0e-4_dp)
            if (lower>upper) then
                res%message='Fixed ETS beta and gamma leave no feasible alpha'
                return
            end if
            par(1)=max(lower,min(upper,par(1)))
        end if
        par(2)=0.1_dp*par(1)
        if (is_ets) par(2)=0.05_dp*par(1)
        par(3)=0.05_dp*(1.0_dp-par(1))
        par(4)=0.9_dp
        par(5)=l0; par(6)=b0
        if (m>0) par(7:)=s0
        ! ETS fixes one initial seasonal state to remove an unidentified
        ! level/seasonal translation or scaling direction during estimation.
        if (is_ets.and.init_est.and.has_season) then
            par(k)=0.0_dp
            if (skind=='mul') par(k)=1.0_dp
        end if
        free_param=.false.
        need_opt=.true.
        if (present(optimized)) need_opt=optimized
        if (need_opt) then
            free_param(1)=.not.present(smoothing_level)
            free_param(2)=has_trend.and..not.present(smoothing_trend)
            free_param(3)=has_season.and..not.present(smoothing_seasonal)
            free_param(4)=res%damped_trend.and..not.present(damping_trend)
            free_param(5)=init_est
            free_param(6)=init_est.and.has_trend
            if (init_est.and.has_season) then
                free_param(7:)=.true.
                if (is_ets) free_param(k)=.false.
            end if
        end if
        if (.not.has_trend) par(2)=0.0_dp
        if (.not.has_season) par(3)=0.0_dp
        if (.not.res%damped_trend) par(4)=1.0_dp
        if (present(smoothing_trend)) then
            if (.not.has_trend) then
                res%message='smoothing_trend supplied without a trend'
                return
            end if
            par(2)=smoothing_trend
        end if
        if (present(smoothing_seasonal)) then
            if (.not.has_season) then
                res%message='smoothing_seasonal supplied without seasonality'
                return
            end if
            par(3)=smoothing_seasonal
        end if
        if (present(damping_trend)) then
            if (.not.res%damped_trend) then
                res%message='damping_trend supplied without a damped trend'
                return
            end if
            par(4)=damping_trend
        end if
        if (.not.all(ieee_is_finite(par))) then
            res%message='Model parameters must all be finite'
            return
        end if
        if (.not.valid_params(par,tkind,skind,res%damped_trend,is_ets)) then
            res%message='Invalid parameters or initial states (ETS requires beta<=alpha, gamma<=1-alpha)'
            return
        end if
        nt=count(free_param)
        res%optimized=nt>0
        limit=2500
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (limit<1.or..not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp) then
            res%message='max_iter must be positive and tol finite and positive'
            return
        end if
        if (nt>0) then
            allocate(indices(nt))
            indices=pack([(j,j=1,k)],free_param)
            spread_scale=max(1.0_dp,sqrt(sum((y-sum(y)/real(n,dp))**2)/real(n,dp)))
            call nelder_mead(y,is_ets,ekind,tkind,skind,m,res%damped_trend,par,indices, &
                limit,tolerance,spread_scale,best,iter,converged)
            par=best
            res%iterations=iter
        else
            converged=.true.
        end if
        allocate(res%fittedvalues(n),res%resid(n),res%level(n),res%trend(n),res%seasonal(n), &
                 res%initial_seasonal(m),res%final_seasonal(m))
        call filter_series(y,par,is_ets,ekind,tkind,skind,m,res%damped_trend, &
            sse,likelihood,ok,res%fittedvalues,res%resid,res%level,res%trend, &
            res%seasonal,res%final_seasonal)
        if (.not.ok) then
            res%message='Smoothing recursions failed; check initial states and parameter bounds'
            return
        end if
        res%initial_seasonal=par(7:)
        res%initial_level=par(5); res%initial_trend=par(6)
        res%smoothing_level=par(1); res%smoothing_trend=par(2)
        res%smoothing_seasonal=par(3); res%damping_trend=par(4)
        res%sse=sse; res%sigma2=sse/real(n,dp); res%llf=likelihood
        res%converged=converged
        ! Count effective parameters, including the Gaussian innovation variance for ETS.
        if (is_ets) then
            ! Model degrees of freedom include specified smoothing parameters
            ! even in known-parameter evaluation, plus innovation variance.
            res%n_params=2+merge(1,0,has_trend)+merge(1,0,has_season)+ &
                merge(1,0,res%damped_trend)
            if (init_est) res%n_params=res%n_params+1+merge(1,0,has_trend)+ &
                merge(m-1,0,has_season)
            res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
            res%bic=-2.0_dp*res%llf+real(res%n_params,dp)*log(real(n,dp))
            res%aicc=huge(1.0_dp)
            if (n>res%n_params+1) res%aicc=res%aic + &
                2.0_dp*real(res%n_params*(res%n_params+1),dp)/real(n-res%n_params-1,dp)
        else
            res%n_params=m+2+2*merge(1,0,has_trend)+merge(1,0,res%damped_trend)
            res%aic=real(n,dp)*log(max(res%sigma2,tiny(1.0_dp))) + 2.0_dp*real(res%n_params,dp)
            res%bic=real(n,dp)*log(max(res%sigma2,tiny(1.0_dp))) + &
                real(res%n_params,dp)*log(real(n,dp))
            res%aicc=huge(1.0_dp)
            if (n>res%n_params+3) res%aicc=res%aic + &
                2.0_dp*real((res%n_params+2)*(res%n_params+3),dp)/real(n-res%n_params-3,dp)
        end if
        res%status=0
        res%message='OK'
        if (.not.converged) then
            res%status=2
            res%message='Optimizer reached max_iter; fit and states are available'
        end if
    end subroutine fit_engine

    pure function component_name(name) result(short)
        character(len=*), intent(in) :: name   !! 'add', 'mul', or 'none'
        character(len=3) :: short
        integer :: j,c
        character(len=len(name)) :: lower
        lower=name
        do j=1,len(name)
            c=iachar(name(j:j))
            if (c>=65.and.c<=90) lower(j:j)=achar(c+32)
        end do
        short='???'
        select case(trim(adjustl(lower)))
        case('none','non','')
            short='non'
        case('add','additive')
            short='add'
        case('mul','multiplicative')
            short='mul'
        end select
    end function component_name

    subroutine initial_states(y,trend,season,m,l0,b0,s0)
        !! A deterministic simple/heuristic initialization from the first cycles.
        real(dp), intent(in) :: y(:)        !! training observations (n)
        character(len=3), intent(in) :: trend !! trend model
        character(len=3), intent(in) :: season !! season model
        integer, intent(in) :: m           !! seasonal period (zero for none)
        real(dp), intent(out) :: l0         !! initial level
        real(dp), intent(out) :: b0         !! initial trend
        real(dp), allocatable, intent(out) :: s0(:) !! initial seasonal states (m)
        real(dp) :: slope,z,mean_t,mean_y,spread
        integer :: i,k
        allocate(s0(m))
        if (m>0) then
            l0=sum(y(1:m))/real(m,dp)
            slope=sum(y(m+1:2*m)-y(1:m))/real(m*m,dp)
            if (season=='add') then
                s0=y(1:m)-l0
            else
                s0=y(1:m)/l0
            end if
        else
            k=min(10,size(y))
            mean_t=0.5_dp*real(k+1,dp)
            mean_y=sum(y(1:k))/real(k,dp)
            spread=0.0_dp; slope=0.0_dp
            do i=1,k
                z=real(i,dp)-mean_t
                spread=spread+z*z
                slope=slope+z*(y(i)-mean_y)
            end do
            slope=slope/spread
            l0=mean_y-slope*mean_t
            if (l0<=0.0_dp) l0=y(1)
        end if
        b0=0.0_dp
        if (trend=='add') b0=slope
        if (trend=='mul') b0=max(0.01_dp,1.0_dp+slope/max(l0,min_positive))
    end subroutine initial_states

    pure logical function valid_params(p,trend,season,damped,is_ets) result(valid)
        real(dp), intent(in) :: p(:)         !! full parameter vector (6+m)
        character(len=3), intent(in) :: trend !! trend model
        character(len=3), intent(in) :: season !! season model
        logical, intent(in) :: damped          !! use phi
        logical, intent(in) :: is_ets          !! enforce ETS beta/gamma constraints
        valid=.false.
        if (.not.all(ieee_is_finite(p))) return
        if (p(1)<0.0_dp.or.p(1)>1.0_dp) return
        if (trend/='non') then
            if (p(2)<0.0_dp.or.p(2)>1.0_dp) return
            if (is_ets.and.p(2)>p(1)) return
        end if
        if (season/='non') then
            if (p(3)<0.0_dp.or.p(3)>1.0_dp) return
            if (is_ets.and.p(3)>1.0_dp-p(1)) return
        end if
        if (damped) then
            if (p(4)<=0.0_dp.or.p(4)>1.0_dp) return
        end if
        if (trend=='mul'.and.(p(5)<=0.0_dp.or.p(6)<=0.0_dp)) return
        if (season=='mul'.and.(p(5)<=0.0_dp.or.any(p(7:)<=0.0_dp))) return
        valid=.true.
    end function valid_params

    subroutine filter_series(y,p,is_ets,error,trend,season,m,damped,sse,llf,valid, &
                             fitted,resid,level,trend_states,season_states,final_seasonal)
        !! Run deterministic Holt-Winters smoothing or ETS innovations updates.
        real(dp), intent(in) :: y(:)          !! data (n)
        real(dp), intent(in) :: p(:)          !! alpha,beta,gamma,phi,l0,b0,s0(m)
        logical, intent(in) :: is_ets         !! ETS state-space updates
        character(len=3), intent(in) :: error !! ETS observation error model
        character(len=3), intent(in) :: trend !! trend model
        character(len=3), intent(in) :: season !! seasonal model
        integer, intent(in) :: m             !! seasonal periods (0 if absent)
        logical, intent(in) :: damped         !! trend damped
        real(dp), intent(out) :: sse          !! sum of squared innovations
        real(dp), intent(out) :: llf          !! concentrated Gaussian log likelihood
        logical, intent(out) :: valid         !! true when all states admissible
        real(dp), intent(out), optional :: fitted(:)       !! predicted observations (n)
        real(dp), intent(out), optional :: resid(:)        !! innovations (n)
        real(dp), intent(out), optional :: level(:)        !! updated levels (n)
        real(dp), intent(out), optional :: trend_states(:) !! updated trends (n)
        real(dp), intent(out), optional :: season_states(:) !! updated seasonal factors (n)
        real(dp), intent(out), optional :: final_seasonal(:) !! next m seasonal factors
        real(dp) :: history(size(y)+m)
        real(dp) :: l,b,bl,baseline,forecast,sold,snew,ln,bn,err,kl,kb,ks,me,phi,denom,jacob
        integer :: i,n
        n=size(y)
        valid=.false.;sse=huge(1.0_dp); llf=-huge(1.0_dp)
        if (.not.valid_params(p,trend,season,damped,is_ets)) return
        l=p(5);b=p(6);phi=p(4)
        if (m>0) history(1:m)=p(7:)
        sse=0.0_dp; jacob=0.0_dp
        do i=1,n
            bl=b
            if (trend=='add') then
                if (damped) bl=phi*b
                baseline=l+bl
            else if (trend=='mul') then
                if (damped) bl=b**phi
                baseline=l*bl
            else
                bl=0.0_dp
                baseline=l
            end if
            sold=0.0_dp
            if (m>0) sold=history(i)
            forecast=baseline
            if (season=='add') forecast=baseline+sold
            if (season=='mul') forecast=baseline*sold
            if (.not.ieee_is_finite(forecast).or..not.ieee_is_finite(baseline)) return
            if (error=='mul') then
                if (forecast<=min_positive) return
                err=(y(i)-forecast)/forecast
                jacob=jacob+log(forecast)
            else
                err=y(i)-forecast
            end if
            if (.not.ieee_is_finite(err)) return
            if (is_ets) then
                me=0.0_dp
                if (error=='mul') me=1.0_dp
                if (error=='add') then
                    kl=1.0_dp; ks=1.0_dp
                    if (season=='mul') then
                        if (abs(sold)<=min_positive.or.abs(baseline)<=min_positive) return
                        kl=1.0_dp/sold
                        ks=1.0_dp/baseline
                    end if
                    kb=kl
                    if (trend=='mul') then
                        if (abs(l)<=min_positive) return
                        kb=kl/l
                    end if
                else
                    kl=sold
                    if (season=='mul'.or.season=='non') kl=0.0_dp
                    ks=baseline
                    if (season=='mul') ks=0.0_dp
                    kb=kl+l
                    if (trend=='mul') then
                        if (abs(l)<=min_positive) return
                        kb=kl/l
                    end if
                end if
                ln=baseline+p(1)*(me*baseline+kl)*err
                bn=bl
                if (trend/='non') bn=bl+p(2)*(me*bl+kb)*err
                snew=sold
                ! In statsmodels 0.14.6, the seasonal innovations update
                ! uses the updated level, including for multiplicative error.
                if (season=='add') snew=sold+p(3)*(y(i)-forecast)
                if (season=='mul') then
                    if (abs(ln)<=min_positive) return
                    snew=sold+p(3)*(y(i)-forecast)/ln
                end if
            else
                if (season=='mul') then
                    if (abs(sold)<=min_positive.or.abs(baseline)<=min_positive) return
                    ln=p(1)*y(i)/sold+(1.0_dp-p(1))*baseline
                    snew=p(3)*y(i)/baseline+(1.0_dp-p(3))*sold
                else if (season=='add') then
                    ln=p(1)*(y(i)-sold)+(1.0_dp-p(1))*baseline
                    snew=p(3)*(y(i)-baseline)+(1.0_dp-p(3))*sold
                else
                    ln=p(1)*y(i)+(1.0_dp-p(1))*baseline
                    snew=0.0_dp
                end if
                bn=bl
                if (trend=='add') bn=p(2)*(ln-l)+(1.0_dp-p(2))*bl
                if (trend=='mul') then
                    if (abs(l)<=min_positive) return
                    bn=p(2)*(ln/l)+(1.0_dp-p(2))*bl
                end if
            end if
            if (.not.ieee_is_finite(ln).or..not.ieee_is_finite(bn).or..not.ieee_is_finite(snew)) return
            if (season=='mul'.and.snew<=min_positive) return
            if (trend=='mul'.and.(ln<=min_positive.or.bn<=min_positive)) return
            if (error=='mul'.and.ln<=min_positive) return
            if (m>0) history(i+m)=snew
            sse=sse+err*err
            if (.not.ieee_is_finite(sse).or.sse>=huge(1.0_dp)*1.0e-5_dp) return
            if (present(fitted)) fitted(i)=forecast
            if (present(resid)) resid(i)=err
            if (present(level)) level(i)=ln
            if (present(trend_states)) trend_states(i)=bn
            if (present(season_states)) season_states(i)=snew
            l=ln;b=bn
        end do
        if (m>0.and.present(final_seasonal)) then
            final_seasonal=history(n+1:n+m)
            ! statsmodels 0.14.6 Holt-Winters copies the lagged (not most
            ! recently updated) seasonal state into forecast positions m,2m,...
            ! Preserve that forecasting convention; ETS uses the new state.
            if (.not.is_ets) final_seasonal(m)=history(n)
        end if
        denom=max(sse/real(n,dp),tiny(1.0_dp))
        llf=-0.5_dp*real(n,dp)*(log(2.0_dp*pi*denom)+1.0_dp)-jacob
        if (.not.ieee_is_finite(llf)) return
        valid=.true.
    end subroutine filter_series

    function smoothing_forecast(self,steps) result(values)
        !! Forecast steps observations beyond the estimation sample.
        class(smoothing_results), intent(in) :: self !! fitted model
        integer, intent(in) :: steps             !! positive forecast horizon
        real(dp), allocatable :: values(:)       !! forecast means (steps)
        real(dp) :: accum,level0,trend0,season0,phi_power
        integer :: h,m
        if (steps<0.or.self%status==1.or..not.allocated(self%level)) then
            allocate(values(0))
            return
        end if
        allocate(values(steps))
        if (steps==0) return
        m=self%seasonal_periods
        level0=self%level(self%nobs)
        trend0=self%trend(self%nobs)
        accum=0.0_dp
        phi_power=1.0_dp
        do h=1,steps
            phi_power=phi_power*self%damping_trend
            accum=accum+phi_power
            values(h)=level0
            if (self%trend_type=='add') values(h)=level0+trend0*accum
            if (self%trend_type=='mul') values(h)=level0*trend0**accum
            season0=0.0_dp
            if (m>0) season0=self%final_seasonal(mod(h-1,m)+1)
            if (self%seasonal_type=='add') values(h)=values(h)+season0
            if (self%seasonal_type=='mul') values(h)=values(h)*season0
        end do
    end function smoothing_forecast

    subroutine nelder_mead(y,is_ets,error,trend,season,m,damped,base,indices, &
                           max_iter,tol,scale,best,iterations,converged)
        !! Bounded smoothing coefficients use a logit parameterization.
        real(dp), intent(in) :: y(:)          !! time series
        logical, intent(in) :: is_ets         !! objective is Gaussian ETS loglikelihood
        character(len=3), intent(in) :: error !! error model
        character(len=3), intent(in) :: trend !! trend component
        character(len=3), intent(in) :: season !! season component
        integer, intent(in) :: m             !! seasonal period
        logical, intent(in) :: damped         !! trend damping enabled
        real(dp), intent(in) :: base(:)       !! fixed and starting values
        integer, intent(in) :: indices(:)     !! free parameter indices
        integer, intent(in) :: max_iter       !! iteration limit
        real(dp), intent(in) :: tol           !! convergence threshold
        real(dp), intent(in) :: scale         !! scale of observations for steps
        real(dp), allocatable, intent(out) :: best(:) !! optimized full parameters
        integer, intent(out) :: iterations     !! iterations run
        logical, intent(out) :: converged      !! simplex converged
        real(dp) :: x(size(indices),size(indices)+1),val(size(indices)+1)
        real(dp) :: centroid(size(indices)),xr(size(indices)),xe(size(indices)),xc(size(indices))
        real(dp) :: trial,step,lo,hi,ratio,range0,maxspread
        integer :: j,i,k,n,order(size(indices)+1)
        n=size(indices)
        x=0.0_dp
        do j=1,n
            k=indices(j)
            select case(k)
            case(1)
                lo=1.0e-4_dp;hi=0.9999_dp
                if (is_ets) then
                    if (.not.any(indices==2)) lo=max(lo,base(2)+1.0e-8_dp)
                    if (.not.any(indices==3)) hi=min(hi,1.0_dp-base(3)-1.0e-8_dp)
                end if
                ratio=(base(1)-lo)/max(hi-lo,1.0e-12_dp)
                x(j,1)=logit(ratio)
            case(2)
                ratio=base(2)
                if (is_ets) ratio=base(2)/max(base(1),1.0e-10_dp)
                x(j,1)=logit(ratio)
            case(3)
                ratio=base(3)
                if (is_ets) ratio=base(3)/max(1.0_dp-base(1),1.0e-10_dp)
                x(j,1)=logit(ratio)
            case(4)
                x(j,1)=logit((base(4)-0.8_dp)/0.18_dp)
            case default
                x(j,1)=base(k)
            end select
        end do
        do j=1,n
            x(:,j+1)=x(:,1)
            if (indices(j)<=4) then
                step=0.6_dp
            else
                step=max(0.1_dp*abs(x(j,1)),0.1_dp*scale)
                if (indices(j)==6) step=max(0.02_dp*abs(x(j,1)),0.03_dp*scale)
                if (indices(j)>=7.and.season=='mul') step=0.08_dp
            end if
            x(j,j+1)=x(j,j+1)+step
        end do
        do j=1,n+1
            val(j)=evaluate(x(:,j))
        end do
        converged=.false.
        do iterations=1,max_iter
            ! n+1 is at most a few dozen; stable insertion sort suffices.
            do j=1,n+1
                order(j)=j
            end do
            do i=2,n+1
                k=order(i)
                j=i-1
                do while(j>=1)
                    if (val(order(j))<=val(k)) exit
                    order(j+1)=order(j)
                    j=j-1
                end do
                order(j+1)=k
            end do
            range0=max(1.0_dp,abs(val(order(1))))
            maxspread=0.0_dp
            do j=2,n+1
                maxspread=max(maxspread,maxval(abs(x(:,order(j))-x(:,order(1)))))
            end do
            if (abs(val(order(n+1))-val(order(1)))<=tol*range0 .and. &
                maxspread<=sqrt(tol)*max(1.0_dp,maxval(abs(x(:,order(1)))))) then
                converged=.true.
                exit
            end if
            centroid=0.0_dp
            do j=1,n
                centroid=centroid+x(:,order(j))
            end do
            centroid=centroid/real(n,dp)
            xr=centroid+(centroid-x(:,order(n+1)))
            trial=evaluate(xr)
            if (trial<val(order(1))) then
                xe=centroid+2.0_dp*(xr-centroid)
                if (evaluate(xe)<trial) then
                    x(:,order(n+1))=xe
                else
                    x(:,order(n+1))=xr
                end if
            else if (trial<val(order(n))) then
                x(:,order(n+1))=xr
            else
                if (trial<val(order(n+1))) then
                    xc=centroid+0.5_dp*(xr-centroid)
                    if (evaluate(xc)<=trial) then
                        x(:,order(n+1))=xc
                    else
                        call shrink()
                    end if
                else
                    xc=centroid+0.5_dp*(x(:,order(n+1))-centroid)
                    if (evaluate(xc)<val(order(n+1))) then
                        x(:,order(n+1))=xc
                    else
                        call shrink()
                    end if
                end if
            end if
            val(order(n+1))=evaluate(x(:,order(n+1)))
        end do
        if (iterations>max_iter) iterations=max_iter
        j=minloc(val,dim=1)
        allocate(best(size(base)))
        call unpack(x(:,j),best)
    contains
        subroutine unpack(q,p)
            real(dp), intent(in) :: q(:)       !! unconstrained free parameters
            real(dp), intent(out) :: p(:)      !! full model parameter vector
            integer :: a,k
            real(dp) :: lb,ub
            p=base
            a=find_index(1)
            if (a>0) then
                lb=1.0e-4_dp;ub=0.9999_dp
                if (is_ets) then
                    if (find_index(2)==0) lb=max(lb,base(2)+1.0e-8_dp)
                    if (find_index(3)==0) ub=min(ub,1.0_dp-base(3)-1.0e-8_dp)
                end if
                p(1)=lb+(ub-lb)*logistic(q(a))
            end if
            a=find_index(2)
            if (a>0) then
                p(2)=logistic(q(a))
                if (is_ets) p(2)=p(2)*p(1)
            end if
            a=find_index(3)
            if (a>0) then
                p(3)=logistic(q(a))
                if (is_ets) p(3)=p(3)*(1.0_dp-p(1))
            end if
            a=find_index(4)
            if (a>0) p(4)=0.8_dp+0.18_dp*logistic(q(a))
            do k=5,size(p)
                a=find_index(k)
                if (a>0) p(k)=q(a)
            end do
        end subroutine unpack

        integer function find_index(parameter) result(position)
            integer, intent(in) :: parameter  !! full parameter array index
            integer :: idx
            position=0
            do idx=1,n
                if (indices(idx)==parameter) then
                    position=idx
                    return
                end if
            end do
        end function find_index

        real(dp) function evaluate(q) result(obj)
            real(dp), intent(in) :: q(:)       !! unconstrained parameters
            real(dp) :: pars(size(base)),ss,ll
            logical :: ok
            call unpack(q,pars)
            call filter_series(y,pars,is_ets,error,trend,season,m,damped,ss,ll,ok)
            obj=huge(1.0_dp)*1.0e-6_dp
            if (.not.ok) return
            if (is_ets) then
                obj=-ll/real(size(y),dp)
            else
                obj=ss/(real(size(y),dp)*max(scale*scale,min_positive))
            end if
        end function evaluate

        subroutine shrink()
            integer :: kk
            do kk=2,n+1
                x(:,order(kk))=x(:,order(1))+0.5_dp*(x(:,order(kk))-x(:,order(1)))
                val(order(kk))=evaluate(x(:,order(kk)))
            end do
        end subroutine shrink
    end subroutine nelder_mead

    pure real(dp) function logistic(x) result(value)
        real(dp), intent(in) :: x            !! unconstrained real input
        if (x>=0.0_dp) then
            value=1.0_dp/(1.0_dp+exp(-min(x,700.0_dp)))
        else
            value=exp(max(x,-700.0_dp))/(1.0_dp+exp(max(x,-700.0_dp)))
        end if
        value=max(1.0e-12_dp,min(1.0_dp-1.0e-12_dp,value))
    end function logistic

    pure real(dp) function logit(x) result(value)
        real(dp), intent(in) :: x            !! proportion 0..1
        real(dp) :: clipped
        clipped=max(1.0e-5_dp,min(1.0_dp-1.0e-5_dp,x))
        value=log(clipped/(1.0_dp-clipped))
    end function logit

end module statsmodels_exponential_smoothing
