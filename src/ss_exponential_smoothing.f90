! SPDX-License-Identifier: MIT
! Linear-Gaussian exponential smoothing in state space (statsmodels.tsa.statespace).
! Independent Fortran 2008 implementation, with exact scalar Kalman filtering,
! information-form smoothing, joint estimation and predictive covariance.
module statsmodels_ss_exponential_smoothing
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: eps=1.0e-8_dp
    real(dp), parameter :: z95=1.959963984540054_dp
    public :: ss_exponential_smoothing_fit, ss_exponential_smoothing_results
    public :: ss_es_forecast_results

    type :: ss_es_forecast_results
        !! Out-of-sample Gaussian forecasts, conditional on fitted parameters.
        real(dp), allocatable :: mean(:)         !! Forecast mean for each horizon
        real(dp), allocatable :: variance(:)     !! Marginal forecast variances
        real(dp), allocatable :: stderr(:)       !! Marginal standard deviations
        real(dp), allocatable :: lower(:)        !! Pointwise mean-z*stderr
        real(dp), allocatable :: upper(:)        !! Pointwise mean+z*stderr
        real(dp), allocatable :: covariance(:,:) !! Joint forecast covariance, h by h
        integer :: status=1                      !! 0 success, 1 invalid request/model
        character(len=160) :: message='Not computed' !! Failure reason or OK
    end type ss_es_forecast_results

    type :: ss_exponential_smoothing_results
        !! Model states ordered [error, level, trend?, seasonal, seasonal.L1, ...].
        real(dp), allocatable :: fittedvalues(:)        !! One-step conditional means
        real(dp), allocatable :: resid(:)               !! Innovations; NaN if missing
        real(dp), allocatable :: forecast_error_variance(:) !! Innovation variances
        real(dp), allocatable :: predicted_state(:,:)   !! States before each observation (k,n)
        real(dp), allocatable :: filtered_state(:,:)    !! States after each observation (k,n)
        real(dp), allocatable :: smoothed_state(:,:)    !! All-observation smoothed states (k,n)
        real(dp), allocatable :: last_covariance(:,:)   !! P(n|n), scaled by sigma2
        real(dp), allocatable :: initial_seasonal(:)    !! Time-zero L0,L1,...,L(m-1)
        real(dp), allocatable :: initial_state(:)       !! Time-zero *filtered* state
        real(dp), allocatable :: transition(:,:)        !! State transition T
        real(dp), allocatable :: design(:)              !! Observation vector Z
        real(dp), allocatable :: selection(:)           !! Disturbance loading R
        real(dp) :: smoothing_level=0.0_dp              !! alpha
        real(dp) :: smoothing_trend=0.0_dp              !! beta, innovation weight
        real(dp) :: smoothing_seasonal=0.0_dp           !! gamma, innovation weight
        real(dp) :: damping_trend=1.0_dp                !! phi
        real(dp) :: initial_level=0.0_dp                !! Level before the first observation
        real(dp) :: initial_trend=0.0_dp                !! Trend before the first observation
        real(dp) :: sse=0.0_dp                          !! Sum of normalized innovations squared
        real(dp) :: sigma2=0.0_dp                       !! Concentrated Gaussian ML scale
        real(dp) :: llf=0.0_dp                          !! Gaussian log-likelihood
        real(dp) :: aic=0.0_dp                          !! Akaike information criterion
        real(dp) :: bic=0.0_dp                          !! Bayesian information criterion
        real(dp) :: aicc=0.0_dp                         !! Corrected AIC, huge if undefined
        integer :: nobs=0                              !! Total time points
        integer :: nvalid=0                            !! Observed nonmissing time points
        integer :: k_states=0                          !! Number of model states
        integer :: seasonal_periods=0                  !! Seasonal period; 0 means none
        integer :: n_params=0                          !! Parameter count including variance
        integer :: iterations=0                        !! Optimizer iterations
        integer :: status=1                            !! 0 success, 1 invalid, 2 iteration limit
        logical :: trend=.false.                       !! Additive linear trend enabled
        logical :: damped_trend=.false.                !! Trend damping enabled
        logical :: optimized=.false.                   !! Some parameters estimated
        logical :: converged=.false.                   !! Optimizer convergence
        character(len=20) :: initialization_method='estimated' !! Initial state selection
        character(len=200) :: message='Not fitted'       !! Validation/fit message
    contains
        procedure :: forecast => ss_es_forecast
    end type ss_exponential_smoothing_results
contains
    function ss_exponential_smoothing_fit(y,trend,damped_trend,seasonal_periods, &
        smoothing_level,smoothing_trend,smoothing_seasonal,damping_trend, &
        initialization_method,initial_level,initial_trend,initial_seasonal, &
        optimized,max_iter,tol) result(res)
        !! Linear additive exponential smoothing with Kalman filtering and smoothing.
        real(dp), intent(in) :: y(:)                        !! Data; NaN denotes missing
        logical, intent(in), optional :: trend                !! Include additive trend (default false)
        logical, intent(in), optional :: damped_trend         !! Damped additive trend (default false)
        integer, intent(in), optional :: seasonal_periods    !! Additive seasonal period >=2
        real(dp), intent(in), optional :: smoothing_level    !! Fixed alpha in [0,1]
        real(dp), intent(in), optional :: smoothing_trend    !! Fixed beta in [0,alpha]
        real(dp), intent(in), optional :: smoothing_seasonal !! Fixed gamma in [0,1-alpha]
        real(dp), intent(in), optional :: damping_trend      !! Fixed phi in (0,1]
        character(len=*), intent(in), optional :: initialization_method !! 'estimated','simple','known'
        real(dp), intent(in), optional :: initial_level      !! Known initialization level
        real(dp), intent(in), optional :: initial_trend      !! Known initialization trend
        real(dp), intent(in), optional :: initial_seasonal(:) !! Known L0,L1,...,L(m-1)
        logical, intent(in), optional :: optimized            !! Estimate free parameters (default true)
        integer, intent(in), optional :: max_iter            !! Nelder-Mead iteration limit
        real(dp), intent(in), optional :: tol                !! Search relative tolerance
        type(ss_exponential_smoothing_results) :: res
        real(dp), allocatable :: p(:), best(:), seasonal0(:), last_unit(:,:)
        integer, allocatable :: free_ids(:)
        logical, allocatable :: free(:)
        real(dp) :: l0,b0,spread,tolerance,like,scale
        integer :: n,m,nf,i,limit
        logical :: do_opt,ok,converged,has_season,est_init
        character(len=20) :: init

        n=size(y)
        res%nobs=n
        if (n<1) then
            res%message='At least one observation is required'
            return
        end if
        if (any(.not.ieee_is_finite(y).and..not.ieee_is_nan(y))) then
            res%message='Observations may be finite or NaN, but not infinite'
            return
        end if
        res%nvalid=count(.not.ieee_is_nan(y))
        if (res%nvalid<1) then
            res%message='At least one observed, finite value is required'
            return
        end if
        if (present(trend)) res%trend=trend
        if (present(damped_trend)) res%damped_trend=damped_trend
        if (res%damped_trend.and..not.res%trend) then
            res%message='damped_trend requires trend=true'
            return
        end if
        m=0
        if (present(seasonal_periods)) then
            if (seasonal_periods<2) then
                res%message='seasonal_periods must be >=2'
                return
            end if
            m=seasonal_periods
        end if
        has_season=m>0
        if (m>500) then
            res%message='seasonal_periods >500 not supported'
            return
        end if
        res%seasonal_periods=m
        res%k_states=2+merge(1,0,res%trend)+m
        init='estimated'
        if (present(initialization_method)) init=trim(adjustl(initialization_method))
        if (init/='known'.and.init/='simple'.and.init/='estimated') then
            res%message='initialization_method must be known, simple or estimated'
            return
        end if
        res%initialization_method=init
        est_init=init=='estimated'
        if (init/='known') then
            if (present(initial_level).or.present(initial_trend).or.present(initial_seasonal)) then
                res%message='Initial states can be provided only with known initialization'
                return
            end if
            call simple_initialization(y,res%trend,m,l0,b0,seasonal0,ok)
            if (.not.ok) then
                res%message='Simple/estimated initialization requires finite first cycles'
                return
            end if
        else
            if (.not.present(initial_level)) then
                res%message='Known initialization requires initial_level'
                return
            end if
            if (res%trend.and..not.present(initial_trend)) then
                res%message='Known initialization with trend requires initial_trend'
                return
            end if
            if (has_season.and..not.present(initial_seasonal)) then
                res%message='Known initialization with seasonality requires initial_seasonal'
                return
            end if
            if ((.not.res%trend).and.present(initial_trend)) then
                res%message='initial_trend provided without trend'
                return
            end if
            if ((.not.has_season).and.present(initial_seasonal)) then
                res%message='initial_seasonal provided without seasonality'
                return
            end if
            l0=initial_level
            b0=0.0_dp
            if (present(initial_trend)) b0=initial_trend
            allocate(seasonal0(m))
            if (has_season) then
                if (size(initial_seasonal)/=m.and.size(initial_seasonal)/=m-1) then
                    res%message='Known seasonal vector requires m or m-1 values'
                    return
                end if
                seasonal0(1:size(initial_seasonal))=initial_seasonal
                if (size(initial_seasonal)==m-1) seasonal0(m)=-sum(initial_seasonal)
            end if
        end if
        if (.not.ieee_is_finite(l0).or..not.ieee_is_finite(b0)) then
            res%message='Initial level/trend must be finite'
            return
        end if
        if (.not.all(ieee_is_finite(seasonal0))) then
            res%message='Initial seasonal states must be finite'
            return
        end if
        allocate(p(6+m),free(6+m))
        p=0.0_dp
        free=.false.
        p(1)=0.2_dp
        p(2)=0.01_dp
        p(3)=0.01_dp
        p(4)=1.0_dp
        if (res%damped_trend) p(4)=0.9_dp
        p(5)=l0
        p(6)=b0
        if (has_season) p(7:6+m)=seasonal0
        do_opt=.true.
        if (present(optimized)) do_opt=optimized
        if (present(smoothing_level)) p(1)=smoothing_level
        if (present(smoothing_trend)) then
            if (.not.res%trend) then
                res%message='smoothing_trend requires a trend'
                return
            end if
            p(2)=smoothing_trend
        end if
        if (present(smoothing_seasonal)) then
            if (.not.has_season) then
                res%message='smoothing_seasonal requires a seasonal model'
                return
            end if
            p(3)=smoothing_seasonal
        end if
        if (present(damping_trend)) then
            if (.not.res%damped_trend) then
                res%message='damping_trend requires damped_trend=true'
                return
            end if
            p(4)=damping_trend
        end if
        ! Make usable starting values when one coefficient is fixed near a
        ! constraint boundary and another is free. The constraints apply to
        ! the final parameters, not to arbitrary initialization guesses.
        if (.not.present(smoothing_level)) then
            if (res%trend.and.present(smoothing_trend)) p(1)=max(p(1),p(2)+eps)
            if (has_season.and.present(smoothing_seasonal)) p(1)=min(p(1),1.0_dp-p(3)-eps)
        end if
        if (res%trend.and..not.present(smoothing_trend)) p(2)=max(0.0_dp,min(p(2),0.25_dp*p(1)))
        if (has_season.and..not.present(smoothing_seasonal)) &
            p(3)=max(0.0_dp,min(p(3),0.25_dp*(1.0_dp-p(1))))
        if (.not.all(ieee_is_finite(p))) then
            res%message='All supplied model parameters must be finite'
            return
        end if
        if (.not.valid_parameters(p,res%trend,has_season,res%damped_trend)) then
            res%message='Parameters must satisfy beta<=alpha, gamma<=1-alpha and phi in (0,1]'
            return
        end if
        limit=3000
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (limit<1.or..not.ieee_is_finite(tolerance)) then
            res%message='max_iter and tol must be positive, tol finite'
            return
        end if
        if (tolerance<=0.0_dp) then
            res%message='tol must be positive'
            return
        end if
        if (do_opt) then
            free(1)=.not.present(smoothing_level)
            if (res%trend) free(2)=.not.present(smoothing_trend)
            if (has_season) free(3)=.not.present(smoothing_seasonal)
            if (res%damped_trend) free(4)=.not.present(damping_trend)
            if (est_init) then
                free(5)=.true.
                free(6)=res%trend
                if (m>1) free(7:5+m)=.true.
            end if
        end if
        nf=count(free)
        res%optimized=nf>0
        converged=.true.
        if (nf>0) then
            allocate(free_ids(nf))
            free_ids=pack([(i,i=1,size(p))],free)
            spread=0.0_dp
            do i=1,n
                if (.not.ieee_is_nan(y(i))) spread=spread+(y(i))**2
            end do
            spread=max(sqrt(spread/real(res%nvalid,dp)),1.0e-3_dp)
            call fit_parameters(y,res%trend,res%damped_trend,m,p,free_ids,spread, &
                limit,tolerance,best,res%iterations,converged)
            p=best
        end if
        call run_filter(y,p,res%trend,m,like,scale,ok, &
            res%fittedvalues,res%resid,res%forecast_error_variance, &
            res%predicted_state,res%filtered_state,res%smoothed_state,last_unit)
        if (.not.ok) then
            res%message='Kalman filter failed with selected parameters'
            return
        end if
        res%smoothing_level=p(1)
        res%smoothing_trend=p(2)
        res%smoothing_seasonal=p(3)
        res%damping_trend=p(4)
        res%initial_level=p(5)
        res%initial_trend=p(6)
        res%initial_seasonal=p(7:)
        res%sigma2=scale
        res%llf=like
        res%sse=scale*real(res%nvalid,dp)
        allocate(res%initial_state(res%k_states),res%last_covariance(res%k_states,res%k_states))
        res%initial_state=0.0_dp
        res%initial_state(2)=p(5)
        if (res%trend) res%initial_state(3)=p(6)
        if (m>0) res%initial_state(3+merge(1,0,res%trend):)=p(7:)
        res%last_covariance=last_unit*scale
        call build_matrices(p,res%trend,m,res%transition,res%design,res%selection)
        res%n_params=2+merge(1,0,res%trend)+merge(1,0,has_season)+ &
            merge(1,0,res%damped_trend)
        if (est_init) res%n_params=res%n_params+1+merge(1,0,res%trend)+max(0,m-1)
        res%aic=-2.0_dp*like+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*like+log(real(res%nvalid,dp))*real(res%n_params,dp)
        res%aicc=huge(1.0_dp)
        if (res%nvalid>res%n_params+1) res%aicc=res%aic + &
            2.0_dp*real(res%n_params*(res%n_params+1),dp)/real(res%nvalid-res%n_params-1,dp)
        res%converged=converged
        res%status=0
        res%message='OK'
        if (.not.converged) then
            res%status=2
            res%message='Optimizer reached iteration limit; model and forecasts are available'
        end if
    end function ss_exponential_smoothing_fit

    subroutine simple_initialization(y,trend,m,l0,b0,seasonal,ok)
        real(dp), intent(in) :: y(:)                !! Univariate data (first cycles finite)
        logical, intent(in) :: trend                !! Whether to initialize trend
        integer, intent(in) :: m                    !! Seasonal period, or zero
        real(dp), intent(out) :: l0                 !! Initialized level at time zero
        real(dp), intent(out) :: b0                 !! Initialized trend at time zero
        real(dp), allocatable, intent(out) :: seasonal(:) !! L0..L(m-1) time-zero states
        logical, intent(out) :: ok                   !! Initialization available
        integer :: j,n
        n=size(y)
        ok=.false.
        allocate(seasonal(m))
        seasonal=0.0_dp
        l0=0.0_dp
        b0=0.0_dp
        if (m==0) then
            if (n<1) return
            if (.not.ieee_is_finite(y(1))) return
            if (trend) then
                if (n<2) return
                if (.not.ieee_is_finite(y(2))) return
                b0=y(2)-y(1)
            end if
            l0=y(1)
        else
            if (n<2*m) return
            if (.not.all(ieee_is_finite(y(1:2*m)))) return
            l0=sum(y(1:m))/real(m,dp)
            if (trend) b0=sum(y(m+1:2*m)-y(1:m))/real(m*m,dp)
            do j=1,m
                seasonal(j)=y(m-j+1)-l0
            end do
        end if
        ok=.true.
    end subroutine simple_initialization

    pure logical function valid_parameters(p,trend,season,damped) result(ok)
        real(dp), intent(in) :: p(:)       !! Model parameters
        logical, intent(in) :: trend      !! Trend present
        logical, intent(in) :: season     !! Season present
        logical, intent(in) :: damped     !! Damped trend present
        ok=.false.
        if (.not.all(ieee_is_finite(p))) return
        if (p(1)<0.0_dp.or.p(1)>1.0_dp) return
        if (trend) then
            if (p(2)<0.0_dp.or.p(2)>p(1)) return
        end if
        if (season) then
            if (p(3)<0.0_dp.or.p(3)>1.0_dp-p(1)+1.0e-14_dp) return
        end if
        if (damped) then
            if (p(4)<=0.0_dp.or.p(4)>1.0_dp) return
        end if
        ok=.true.
    end function valid_parameters

    subroutine build_matrices(p,trend,m,tmat,z,r)
        !! Construct the time-invariant Kalman system with *one* state shock.
        real(dp), intent(in) :: p(:)                !! alpha,beta,gamma,phi,level,...
        logical, intent(in) :: trend                !! Include trend state
        integer, intent(in) :: m                    !! Seasonal cycle length
        real(dp), allocatable, intent(out) :: tmat(:,:) !! Transition matrix (k,k)
        real(dp), allocatable, intent(out) :: z(:) !! Observation design (k)
        real(dp), allocatable, intent(out) :: r(:) !! State disturbance loading (k)
        integer :: k,j,s
        k=2+merge(1,0,trend)+m
        allocate(tmat(k,k),z(k),r(k))
        tmat=0.0_dp
        z=0.0_dp
        r=0.0_dp
        z(1)=1.0_dp
        z(2)=1.0_dp
        tmat(2,2)=1.0_dp
        r(1)=1.0_dp-p(1)
        r(2)=p(1)
        if (trend) then
            tmat(2,3)=p(4)
            tmat(3,3)=p(4)
            r(3)=p(2)
        end if
        if (m>0) then
            s=3+merge(1,0,trend)
            z(s)=1.0_dp
            r(1)=r(1)-p(3)
            r(s)=p(3)
            tmat(s,s+m-1)=1.0_dp
            do j=1,m-1
                tmat(s+j,s+j-1)=1.0_dp
            end do
        end if
    end subroutine build_matrices

    subroutine run_filter(y,p,trend,m,llf,scale,ok,fitted,resid,fvar, &
        predicted,filtered,smoothed,last_unit)
        !! Scalar Kalman filter with concentrated scale; backward information smoother.
        !! With no missing data, the measured innovation completely determines the
        !! single state shock, so smoothed and filtered states coincide exactly.
        real(dp), intent(in) :: y(:)                !! Data; NaN means missing
        real(dp), intent(in) :: p(:)                !! Full parameter vector
        logical, intent(in) :: trend               !! Additive trend enabled
        integer, intent(in) :: m                   !! Seasonal period (0 if absent)
        real(dp), intent(out) :: llf                !! Concentrated log likelihood
        real(dp), intent(out) :: scale              !! ML state disturbance variance
        logical, intent(out) :: ok                  !! Successful filter
        real(dp), allocatable, intent(out), optional :: fitted(:) !! Prediction (n)
        real(dp), allocatable, intent(out), optional :: resid(:) !! Residual (n)
        real(dp), allocatable, intent(out), optional :: fvar(:) !! Prediction variance (n)
        real(dp), allocatable, intent(out), optional :: predicted(:,:) !! Predicted state (k,n)
        real(dp), allocatable, intent(out), optional :: filtered(:,:) !! Filtered state (k,n)
        real(dp), allocatable, intent(out), optional :: smoothed(:,:) !! Smoothed state (k,n)
        real(dp), allocatable, intent(out), optional :: last_unit(:,:) !! Final unit-scaled P(n|n)
        real(dp), allocatable :: tmat(:,:),z(:),r(:),pt(:,:,:),xp(:,:),xf(:,:), &
            means(:),errors(:),funit(:), pf(:,:), pprior(:,:), prior(:), gain(:), &
            covz(:), after(:), rback(:), future(:), rnow(:), trans_gain(:)
        real(dp) :: f,innov,sse,logdet
        integer :: n,k,j,i,nvalid,idx
        logical :: obs
        n=size(y)
        k=2+merge(1,0,trend)+m
        ok=.false.
        llf=-huge(1.0_dp)
        scale=0.0_dp
        if (.not.valid_parameters(p,trend,m>0,.true.)) return
        call build_matrices(p,trend,m,tmat,z,r)
        allocate(pt(k,k,n),xp(k,n),xf(k,n),means(n),errors(n),funit(n), &
            pf(k,k),pprior(k,k),prior(k),gain(k),covz(k),after(k),rback(k),future(k),rnow(k),trans_gain(k))
        prior=0.0_dp
        prior(2)=p(5)
        idx=3
        if (trend) then
            prior(3)=p(6)
            idx=4
        end if
        if (m>0) prior(idx:idx+m-1)=p(7:6+m)
        pf=0.0_dp
        sse=0.0_dp
        logdet=0.0_dp
        nvalid=0
        do i=1,n
            after=matmul(tmat,prior)
            if (i==1) then
                pprior=0.0_dp
            else
                pprior=matmul(tmat,matmul(pf,transpose(tmat)))
            end if
            do j=1,k
                pprior(:,j)=pprior(:,j)+r*r(j)
            end do
            pprior=0.5_dp*(pprior+transpose(pprior))
            covz=matmul(pprior,z)
            f=dot_product(z,covz)
            if (.not.ieee_is_finite(f)) return
            if (f<1.0e-12_dp) return
            xp(:,i)=after
            pt(:,:,i)=pprior
            means(i)=dot_product(z,after)
            funit(i)=f
            obs=.not.ieee_is_nan(y(i))
            if (obs) then
                innov=y(i)-means(i)
                errors(i)=innov
                gain=covz/f
                after=after+gain*innov
                do j=1,k
                    pprior(:,j)=pprior(:,j)-gain*covz(j)
                end do
                pf=0.5_dp*(pprior+transpose(pprior))
                nvalid=nvalid+1
                sse=sse+innov*innov/f
                logdet=logdet+log(f)
            else
                errors(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                pf=pprior
            end if
            xf(:,i)=after
            prior=after
            if (.not.all(ieee_is_finite(after))) return
            if (.not.all(ieee_is_finite(pf))) return
        end do
        if (nvalid==0) return
        scale=sse/real(nvalid,dp)
        llf=-0.5_dp*(real(nvalid,dp)*(log(2.0_dp*pi*max(scale,tiny(1.0_dp)))+1.0_dp)+logdet)
        if (.not.ieee_is_finite(llf)) return
        if (present(fitted)) fitted=means
        if (present(resid)) resid=errors
        if (present(fvar)) fvar=funit*scale
        if (present(predicted)) predicted=xp
        if (present(filtered)) filtered=xf
        if (present(last_unit)) last_unit=pf
        if (present(smoothed)) then
            allocate(smoothed(k,n))
            future=0.0_dp
            do i=n,1,-1
                if (.not.ieee_is_nan(y(i))) then
                    covz=matmul(pt(:,:,i),z)
                    gain=covz/funit(i)
                    trans_gain=matmul(tmat,gain)
                    rnow=z*(errors(i)/funit(i)) + matmul(transpose(tmat),future) &
                        - z*dot_product(trans_gain,future)
                else
                    rnow=matmul(transpose(tmat),future)
                end if
                smoothed(:,i)=xp(:,i)+matmul(pt(:,:,i),rnow)
                future=rnow
            end do
        end if
        ok=.true.
    end subroutine run_filter

    function ss_es_forecast(self,steps,z_score) result(fc)
        !! Predict next 'steps' and Gaussian uncertainty, conditional on model params.
        class(ss_exponential_smoothing_results), intent(in) :: self !! Filtered model
        integer, intent(in) :: steps             !! Number of steps, >=1
        real(dp), intent(in), optional :: z_score !! Normal critical value; default 1.96
        type(ss_es_forecast_results) :: fc
        real(dp), allocatable :: p(:,:),a(:),rr(:,:),forecast_p(:,:,:),cross(:,:)
        real(dp) :: zcrit
        integer :: i,j,k,h
        if (steps<=0) then
            fc%message='steps must be positive'
            return
        end if
        if (self%status/=0.and.self%status/=2) then
            fc%message='A valid fitted model is required'
            return
        end if
        zcrit=z95
        if (present(z_score)) zcrit=z_score
        if (.not.ieee_is_finite(zcrit)) then
            fc%message='z_score must be finite'
            return
        end if
        if (zcrit<0.0_dp) then
            fc%message='z_score must be nonnegative'
            return
        end if
        k=self%k_states
        allocate(fc%mean(steps),fc%variance(steps),fc%stderr(steps), &
            fc%lower(steps),fc%upper(steps),fc%covariance(steps,steps))
        allocate(forecast_p(k,k,steps),p(k,k),a(k),rr(k,k),cross(k,k))
        a=self%filtered_state(:,self%nobs)
        p=self%last_covariance
        do i=1,k
            rr(:,i)=self%selection*self%selection(i)*self%sigma2
        end do
        do h=1,steps
            a=matmul(self%transition,a)
            p=matmul(self%transition,matmul(p,transpose(self%transition)))+rr
            p=0.5_dp*(p+transpose(p))
            fc%mean(h)=dot_product(self%design,a)
            fc%variance(h)=max(0.0_dp,dot_product(self%design,matmul(p,self%design)))
            forecast_p(:,:,h)=p
        end do
        do i=1,steps
            fc%covariance(i,i)=fc%variance(i)
            cross=forecast_p(:,:,i)
            do j=i+1,steps
                cross=matmul(cross,transpose(self%transition))
                fc%covariance(i,j)=dot_product(self%design,matmul(cross,self%design))
                fc%covariance(j,i)=fc%covariance(i,j)
            end do
        end do
        fc%stderr=sqrt(fc%variance)
        fc%lower=fc%mean-zcrit*fc%stderr
        fc%upper=fc%mean+zcrit*fc%stderr
        fc%status=0
        fc%message='OK'
    end function ss_es_forecast

    subroutine fit_parameters(y,trend,damped,m,base,indices,scale,max_iter,tol,best,iterations,converged)
        !! Nelder-Mead in unconstrained coordinates; no external optimizer required.
        real(dp), intent(in) :: y(:)                  !! Time-series observations
        logical, intent(in) :: trend                 !! Additive trend active
        logical, intent(in) :: damped                !! Damping active
        integer, intent(in) :: m                     !! Seasonal period
        real(dp), intent(in) :: base(:)              !! Initial/fixed parameters
        integer, intent(in) :: indices(:)            !! Free indices in full vector
        real(dp), intent(in) :: scale                !! Scale for unconstrained states
        integer, intent(in) :: max_iter              !! Iteration budget
        real(dp), intent(in) :: tol                  !! Convergence tolerance
        real(dp), allocatable, intent(out) :: best(:) !! Best fitted full vector
        integer, intent(out) :: iterations           !! Actual iterations
        logical, intent(out) :: converged            !! Simplex converged
        real(dp), allocatable :: x(:,:),val(:),ctr(:),xr(:),xe(:),xc(:)
        integer, allocatable :: ord(:)
        real(dp) :: fr,fe,fc,spread,rangeval
        integer :: n,j,k,tmp
        n=size(indices)
        allocate(x(n,n+1),val(n+1),ord(n+1),ctr(n),xr(n),xe(n),xc(n))
        x=0.0_dp
        do j=1,n
            k=indices(j)
            select case(k)
            case(1)
                x(j,1)=inverse_logit_map(base(1),alpha_min(),alpha_max())
            case(2)
                x(j,1)=inverse_logit_map(base(2),eps,max(eps*2.0_dp,base(1)-eps))
            case(3)
                x(j,1)=inverse_logit_map(base(3),eps,max(eps*2.0_dp,1.0_dp-base(1)-eps))
            case(4)
                x(j,1)=inverse_logit_map(base(4),0.8_dp,0.98_dp)
            case default
                x(j,1)=base(k)/scale
            end select
        end do
        do j=2,n+1
            x(:,j)=x(:,1)
            x(j-1,j)=x(j-1,j)+max(0.1_dp,0.05_dp*abs(x(j-1,j)))
        end do
        do j=1,n+1
            val(j)=evaluate(x(:,j))
        end do
        converged=.false.
        do iterations=1,max_iter
            ord=[(j,j=1,n+1)]
            do j=1,n
                do k=j+1,n+1
                    if (val(ord(k))<val(ord(j))) then
                        tmp=ord(j)
                        ord(j)=ord(k)
                        ord(k)=tmp
                    end if
                end do
            end do
            spread=0.0_dp
            do j=2,n+1
                spread=max(spread,maxval(abs(x(:,ord(j))-x(:,ord(1)))))
            end do
            rangeval=maxval(abs(val-val(ord(1))))
            if (spread<tol*(1.0_dp+maxval(abs(x(:,ord(1))))).and. &
                rangeval<tol*(1.0_dp+abs(val(ord(1))))) then
                converged=.true.
                exit
            end if
            ctr=0.0_dp
            do j=1,n
                ctr=ctr+x(:,ord(j))
            end do
            ctr=ctr/real(n,dp)
            xr=2.0_dp*ctr-x(:,ord(n+1))
            fr=evaluate(xr)
            if (fr<val(ord(1))) then
                xe=ctr+2.0_dp*(xr-ctr)
                fe=evaluate(xe)
                if (fe<fr) then
                    x(:,ord(n+1))=xe
                    val(ord(n+1))=fe
                else
                    x(:,ord(n+1))=xr
                    val(ord(n+1))=fr
                end if
            else if (fr<val(ord(n))) then
                x(:,ord(n+1))=xr
                val(ord(n+1))=fr
            else
                if (fr<val(ord(n+1))) then
                    xc=ctr+0.5_dp*(xr-ctr)
                    fc=evaluate(xc)
                    if (fc<=fr) then
                        x(:,ord(n+1))=xc
                        val(ord(n+1))=fc
                    else
                        call shrink()
                    end if
                else
                    xc=ctr+0.5_dp*(x(:,ord(n+1))-ctr)
                    fc=evaluate(xc)
                    if (fc<val(ord(n+1))) then
                        x(:,ord(n+1))=xc
                        val(ord(n+1))=fc
                    else
                        call shrink()
                    end if
                end if
            end if
        end do
        if (iterations>max_iter) iterations=max_iter
        j=minloc(val,dim=1)
        allocate(best(size(base)))
        call unpack(x(:,j),best)
    contains
        real(dp) function alpha_min() result(lb)
            lb=eps
            if (find_index(2)==0.and.trend) lb=max(lb,base(2)+eps)
        end function alpha_min

        real(dp) function alpha_max() result(ub)
            ub=1.0_dp-eps
            if (find_index(3)==0.and.m>0) ub=min(ub,1.0_dp-base(3)-eps)
        end function alpha_max

        integer function find_index(parid) result(position)
            integer, intent(in) :: parid       !! Index in full parameter array
            integer :: u
            position=0
            do u=1,n
                if (indices(u)==parid) then
                    position=u
                    return
                end if
            end do
        end function find_index

        subroutine unpack(q,p)
            real(dp), intent(in) :: q(:)        !! Free unconstrained coefficients
            real(dp), intent(out) :: p(:)       !! Full model vector
            integer :: j,jj
            p=base
            jj=find_index(1)
            if (jj>0) p(1)=alpha_min()+(alpha_max()-alpha_min())*logistic(q(jj))
            jj=find_index(2)
            if (jj>0) p(2)=eps+(max(2.0_dp*eps,p(1)-eps)-eps)*logistic(q(jj))
            jj=find_index(3)
            if (jj>0) p(3)=eps+(max(2.0_dp*eps,1.0_dp-p(1)-eps)-eps)*logistic(q(jj))
            jj=find_index(4)
            if (jj>0) p(4)=0.8_dp+0.18_dp*logistic(q(jj))
            do j=5,size(p)
                jj=find_index(j)
                if (jj>0) p(j)=q(jj)*scale
            end do
            if (m>0.and.find_index(7)>0) p(6+m)=-sum(p(7:5+m))
        end subroutine unpack

        real(dp) function evaluate(q) result(score)
            real(dp), intent(in) :: q(:)       !! Unconstrained optimizer point
            real(dp) :: trial(size(base)),llf,sigma2
            logical :: ok
            call unpack(q,trial)
            score=1.0e100_dp
            if (.not.valid_parameters(trial,trend,m>0,damped)) return
            call run_filter(y,trial,trend,m,llf,sigma2,ok)
            if (.not.ok) return
            score=-llf/real(count(.not.ieee_is_nan(y)),dp)
            if (.not.ieee_is_finite(score)) score=1.0e100_dp
        end function evaluate

        subroutine shrink()
            integer :: h
            do h=2,n+1
                x(:,ord(h))=x(:,ord(1))+0.5_dp*(x(:,ord(h))-x(:,ord(1)))
                val(ord(h))=evaluate(x(:,ord(h)))
            end do
        end subroutine shrink
    end subroutine fit_parameters

    pure real(dp) function logistic(x) result(v)
        real(dp), intent(in) :: x       !! Real unconstrained parameter
        if (x>=0.0_dp) then
            v=1.0_dp/(1.0_dp+exp(-min(x,700.0_dp)))
        else
            v=exp(max(x,-700.0_dp))/(1.0_dp+exp(max(x,-700.0_dp)))
        end if
    end function logistic

    pure real(dp) function inverse_logit_map(v,lo,hi) result(x)
        real(dp), intent(in) :: v       !! Constrained initial coefficient
        real(dp), intent(in) :: lo      !! Minimum allowed value
        real(dp), intent(in) :: hi      !! Maximum allowed value
        real(dp) :: u
        u=max(1.0e-6_dp,min(1.0_dp-1.0e-6_dp,(v-lo)/max(eps,hi-lo)))
        x=log(u/(1.0_dp-u))
    end function inverse_logit_map
end module statsmodels_ss_exponential_smoothing
