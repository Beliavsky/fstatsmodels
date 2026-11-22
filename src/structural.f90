! SPDX-License-Identifier: MIT
! Independent linear-Gaussian structural time-series models corresponding to
! statsmodels.tsa.statespace.structural.UnobservedComponents (selected models).
module statsmodels_structural
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: z95=1.959963984540054_dp
    real(dp), parameter :: huge_cost=huge(1.0_dp)/100.0_dp
    public :: unobserved_components_fit, unobserved_components_results, uc_forecast_results

    type :: uc_forecast_results
        !! Forecasts conditional on the fitted parameters and observed data.
        integer :: status=1                        !! 0 success, 1 invalid input
        character(len=180) :: message='Not computed' !! Reason or OK
        real(dp), allocatable :: mean(:)            !! Forecast mean, h steps
        real(dp), allocatable :: variance(:)        !! Forecast observation variance, h steps
        real(dp), allocatable :: stderr(:)          !! Forecast standard deviation, h steps
        real(dp), allocatable :: lower(:)           !! Pointwise lower normal interval, h steps
        real(dp), allocatable :: upper(:)           !! Pointwise upper normal interval, h steps
        real(dp), allocatable :: covariance(:,:)    !! Joint horizon-by-horizon forecast covariance
    end type uc_forecast_results

    type :: unobserved_components_results
        !! State order: level, optional trend, then seasonal, seasonal.L1, ... .
        integer :: status=1                         !! 0 success; 1 invalid; 2 optimizer iteration limit
        character(len=200) :: message='Not fitted'  !! Diagnostic message
        character(len=32) :: model='local level'      !! Structural level/trend specification
        integer :: nobs=0                           !! Total observations
        integer :: nvalid=0                         !! Nonmissing observations
        integer :: k_states=0                       !! Kalman state dimension
        integer :: seasonal_periods=0               !! Dummy seasonal period, or zero
        integer :: freq_seasonal_periods=0          !! Fourier seasonal period, or zero
        integer :: freq_seasonal_harmonics=0        !! Number of sine/cosine state pairs
        logical :: stochastic_freq_seasonal=.false. !! Fourier seasonal disturbances
        logical :: cycle=.false.                    !! Two-dimensional rotating cycle
        logical :: stochastic_cycle=.false.         !! Gaussian cycle disturbances
        logical :: damped_cycle=.false.             !! Damped cycle transition
        integer :: loglikelihood_burn=0              !! Discarded initial diffuse contributions
        integer :: n_likelihood=0                    !! Observed points after burn
        integer :: n_params=0                        !! Number of stochastic variances
        integer :: iterations=0                      !! Nelder-Mead iterations
        logical :: irregular=.true.                  !! Irregular/measurement-noise component
        logical :: stochastic_level=.true.           !! White-noise level disturbance
        logical :: trend=.false.                     !! Additive slope state
        logical :: stochastic_trend=.false.          !! White-noise slope disturbance
        logical :: stochastic_seasonal=.false.       !! White-noise seasonal disturbance
        logical :: optimized=.false.                 !! Unspecified variances were fitted
        logical :: converged=.false.                 !! Optimization terminated by tolerance
        real(dp) :: sigma2_irregular=0.0_dp          !! Observation/irregular noise variance
        real(dp) :: sigma2_level=0.0_dp              !! Level disturbance variance
        real(dp) :: sigma2_trend=0.0_dp              !! Slope disturbance variance
        real(dp) :: sigma2_seasonal=0.0_dp           !! Dummy seasonal disturbance variance
        real(dp) :: sigma2_freq_seasonal=0.0_dp      !! Common variance per Fourier state
        real(dp) :: sigma2_cycle=0.0_dp              !! Common cycle-state variance
        real(dp) :: cycle_frequency=0.0_dp          !! Rotation frequency, radians/observation
        real(dp) :: cycle_damping=1.0_dp             !! Cycle amplitude damping (0,1]
        real(dp) :: llf=0.0_dp                       !! Gaussian log-likelihood after burn
        real(dp) :: aic=0.0_dp                       !! AIC using active variance count
        real(dp) :: bic=0.0_dp                       !! BIC using active variance count
        real(dp), allocatable :: fittedvalues(:)     !! One-step observation predictions
        real(dp), allocatable :: resid(:)            !! Innovations, NaN if missing
        real(dp), allocatable :: forecast_error_variance(:) !! One-step innovation variance
        real(dp), allocatable :: loglikeobs(:)       !! Log likelihood contribution, zero during burn / missing
        real(dp), allocatable :: predicted_state(:,:) !! States prior to each observation, (k,n)
        real(dp), allocatable :: filtered_state(:,:)  !! States using data through observation, (k,n)
        real(dp), allocatable :: smoothed_state(:,:)  !! States conditioned on all data, (k,n)
        real(dp), allocatable :: last_covariance(:,:) !! Final filtered covariance P(n|n)
        real(dp), allocatable :: transition(:,:)      !! Structural transition matrix T, (k,k)
        real(dp), allocatable :: design(:)            !! Observation design Z, (k)
        real(dp), allocatable :: state_covariance(:,:) !! State disturbance covariance Q, (k,k)
        real(dp), allocatable :: initial_state(:)     !! First-period predicted mean, (k)
        real(dp), allocatable :: initial_covariance(:,:) !! First-period covariance, (k,k)
    contains
        procedure :: forecast => uc_forecast
    end type unobserved_components_results

    type :: structural_system
        integer :: k=0, m=0, seasonal_index=0, freq_index=0, cycle_index=0
        integer :: freq_period=0, harmonics=0
        logical :: irregular=.true., level_noise=.true., trend=.false.
        logical :: trend_noise=.false., seasonal_noise=.false., freq_noise=.false.
        logical :: cycle=.false., cycle_noise=.false., damped_cycle=.false.
        real(dp) :: v(6)=0.0_dp
        real(dp) :: cycle_frequency=0.5_dp*pi, cycle_damping=1.0_dp
        real(dp) :: cycle_freq_lower=0.0_dp, cycle_freq_upper=pi
        real(dp), allocatable :: t(:,:), z(:), q(:,:)
    end type structural_system
contains
    function unobserved_components_fit(y,model,seasonal_periods,stochastic_seasonal, &
        sigma2_irregular,sigma2_level,sigma2_trend,sigma2_seasonal,irregular, &
        initial_state,initial_covariance,diffuse_variance,loglikelihood_burn, &
        optimized,max_iter,tol,frequency_seasonal_periods,frequency_seasonal_harmonics, &
        stochastic_frequency_seasonal,sigma2_frequency_seasonal,cycle,stochastic_cycle, &
        damped_cycle,sigma2_cycle,cycle_frequency,cycle_damping,cycle_frequency_bounds) result(res)
        !! Fit selected structural unobserved-components state-space models.
        !! With fixed variances, evaluate the exact scalar Kalman likelihood.
        real(dp), intent(in) :: y(:)                    !! Series; NaN is a missing observation
        character(len=*), intent(in), optional :: model !! 'local level', 'local linear trend', 'smooth trend', 'random walk'
        integer, intent(in), optional :: seasonal_periods !! Dummy seasonal period >=2
        logical, intent(in), optional :: stochastic_seasonal !! Seasonal disturbances; default false
        real(dp), intent(in), optional :: sigma2_irregular !! Known irregular variance >=0
        real(dp), intent(in), optional :: sigma2_level    !! Known level variance >=0
        real(dp), intent(in), optional :: sigma2_trend    !! Known slope variance >=0
        real(dp), intent(in), optional :: sigma2_seasonal !! Known seasonal variance >=0
        logical, intent(in), optional :: irregular       !! Include measurement noise (except random walk)
        real(dp), intent(in), optional :: initial_state(:) !! Known first-period state mean, (k)
        real(dp), intent(in), optional :: initial_covariance(:,:) !! Known first-period covariance, (k,k)
        real(dp), intent(in), optional :: diffuse_variance !! Default approximate diffuse P0 diagonal=1e6
        integer, intent(in), optional :: loglikelihood_burn !! Discard initial observations from likelihood
        logical, intent(in), optional :: optimized       !! Fit unspecified variances, default true
        integer, intent(in), optional :: max_iter        !! Nelder-Mead iterations, default 1400
        real(dp), intent(in), optional :: tol            !! Search convergence tolerance, default 1e-8
        integer, intent(in), optional :: frequency_seasonal_periods !! Trigonometric seasonal period >=2
        integer, intent(in), optional :: frequency_seasonal_harmonics !! Fourier pairs; default floor(period/2)
        logical, intent(in), optional :: stochastic_frequency_seasonal !! Default true if Fourier component exists
        real(dp), intent(in), optional :: sigma2_frequency_seasonal !! Variance of each Fourier state innovation
        logical, intent(in), optional :: cycle          !! Add two rotating cycle states
        logical, intent(in), optional :: stochastic_cycle !! Gaussian cycle state noise; default false
        logical, intent(in), optional :: damped_cycle   !! Estimate / include damping; default false
        real(dp), intent(in), optional :: sigma2_cycle  !! Variance shared by two cycle state disturbances
        real(dp), intent(in), optional :: cycle_frequency !! Known cycle angular frequency (0,pi); fit if absent
        real(dp), intent(in), optional :: cycle_damping !! Known attenuation factor in (0,1], fit if absent
        real(dp), intent(in), optional :: cycle_frequency_bounds(2) !! Positive fitting frequency bounds in radians
        type(unobserved_components_results) :: res
        type(structural_system) :: sys
        real(dp), allocatable :: a0(:), p0(:,:), x(:)
        integer :: n,i,j,nburn,nfree,ids(8),iter,limit
        real(dp) :: scale,diffuse,tolerance,cost
        logical :: active(8), fixed(8), do_opt,ok,converged
        character(len=32) :: name

        n=size(y)
        res%nobs=n
        if (n==0) then
            res%message='At least one observation is required'
            return
        end if
        if (any(.not.ieee_is_finite(y).and..not.ieee_is_nan(y))) then
            res%message='Input may contain finite observations or NaN, but not infinity'
            return
        end if
        res%nvalid=count(.not.ieee_is_nan(y))
        if (res%nvalid==0) then
            res%message='At least one observed value is required'
            return
        end if
        name='local level'
        if (present(model)) name=trim(adjustl(model))
        res%model=name
        select case (name)
        case ('local level')
            sys%level_noise=.true.
        case ('local linear trend')
            sys%trend=.true.
            sys%trend_noise=.true.
        case ('smooth trend')
            sys%level_noise=.false.
            sys%trend=.true.
            sys%trend_noise=.true.
        case ('random walk')
            sys%irregular=.false.
        case default
            res%message='model must be local level, local linear trend, smooth trend, or random walk'
            return
        end select
        if (present(irregular)) then
            if (name=='random walk'.and.irregular) then
                res%message='random walk requires irregular=false'
                return
            end if
            sys%irregular=irregular
        end if
        if (present(seasonal_periods)) then
            if (seasonal_periods<2.or.seasonal_periods>120) then
                res%message='seasonal_periods must be from 2 to 120'
                return
            end if
            sys%m=seasonal_periods
        end if
        if (present(stochastic_seasonal)) sys%seasonal_noise=stochastic_seasonal
        if (sys%seasonal_noise.and.sys%m==0) then
            res%message='stochastic_seasonal requires seasonal_periods'
            return
        end if
        if (present(frequency_seasonal_periods)) then
            if (frequency_seasonal_periods<2.or.frequency_seasonal_periods>120) then
                res%message='frequency_seasonal_periods must be from 2 to 120'
                return
            end if
            sys%freq_period=frequency_seasonal_periods
            sys%harmonics=frequency_seasonal_periods/2
            sys%freq_noise=.true.
        end if
        if (present(frequency_seasonal_harmonics)) then
            if (sys%freq_period==0) then
                res%message='frequency_seasonal_harmonics requires frequency_seasonal_periods'
                return
            end if
            sys%harmonics=frequency_seasonal_harmonics
        end if
        if (sys%freq_period>0) then
            if (sys%harmonics<1.or.sys%harmonics>sys%freq_period/2) then
                res%message='frequency_seasonal_harmonics must be 1..floor(period/2)'
                return
            end if
        end if
        if (present(stochastic_frequency_seasonal)) then
            if (sys%freq_period==0.and.stochastic_frequency_seasonal) then
                res%message='stochastic_frequency_seasonal requires frequency_seasonal_periods'
                return
            end if
            sys%freq_noise=stochastic_frequency_seasonal
        end if
        if (present(cycle)) sys%cycle=cycle
        if (present(stochastic_cycle)) sys%cycle_noise=stochastic_cycle
        if (present(damped_cycle)) sys%damped_cycle=damped_cycle
        if (.not.sys%cycle.and.(sys%cycle_noise.or.sys%damped_cycle)) then
            res%message='stochastic_cycle and damped_cycle require cycle=true'
            return
        end if
        if (present(cycle_frequency_bounds)) then
            if (.not.sys%cycle) then
                res%message='cycle_frequency_bounds requires cycle=true'
                return
            end if
            if (any(.not.ieee_is_finite(cycle_frequency_bounds))) then
                res%message='cycle_frequency_bounds must be finite'
                return
            end if
            if (cycle_frequency_bounds(1)<0.0_dp.or.cycle_frequency_bounds(2)>pi.or. &
                cycle_frequency_bounds(2)<=cycle_frequency_bounds(1)) then
                res%message='cycle_frequency_bounds must satisfy 0<=lower<upper<=pi'
                return
            end if
            sys%cycle_freq_lower=cycle_frequency_bounds(1)
            sys%cycle_freq_upper=cycle_frequency_bounds(2)
        end if
        sys%k=1+merge(1,0,sys%trend)+max(0,sys%m-1)+2*sys%harmonics+merge(2,0,sys%cycle)
        if (sys%m>0) sys%seasonal_index=2+merge(1,0,sys%trend)
        if (sys%freq_period>0) sys%freq_index=2+merge(1,0,sys%trend)+max(0,sys%m-1)
        if (sys%cycle) sys%cycle_index=sys%k-1
        res%k_states=sys%k
        res%seasonal_periods=sys%m
        res%freq_seasonal_periods=sys%freq_period
        res%freq_seasonal_harmonics=sys%harmonics
        res%stochastic_freq_seasonal=sys%freq_noise
        res%cycle=sys%cycle
        res%stochastic_cycle=sys%cycle_noise
        res%damped_cycle=sys%damped_cycle
        res%irregular=sys%irregular
        res%stochastic_level=sys%level_noise
        res%trend=sys%trend
        res%stochastic_trend=sys%trend_noise
        res%stochastic_seasonal=sys%seasonal_noise
        call setup_structure(sys)
        active=[sys%irregular,sys%level_noise,sys%trend_noise,sys%seasonal_noise, &
            sys%freq_noise,sys%cycle_noise,sys%cycle,sys%damped_cycle]
        fixed=.false.
        if (present(sigma2_irregular)) then
            if (.not.sys%irregular) then
                res%message='sigma2_irregular is incompatible with the requested model'
                return
            end if
            if (.not.valid_variance(sigma2_irregular)) then
                res%message='sigma2_irregular must be finite and nonnegative'
                return
            end if
            sys%v(1)=sigma2_irregular
            fixed(1)=.true.
        end if
        if (present(sigma2_level)) then
            if (.not.sys%level_noise) then
                res%message='sigma2_level is incompatible with the requested model'
                return
            end if
            if (.not.valid_variance(sigma2_level)) then
                res%message='sigma2_level must be finite and nonnegative'
                return
            end if
            sys%v(2)=sigma2_level
            fixed(2)=.true.
        end if
        if (present(sigma2_trend)) then
            if (.not.sys%trend_noise) then
                res%message='sigma2_trend is incompatible with the requested model'
                return
            end if
            if (.not.valid_variance(sigma2_trend)) then
                res%message='sigma2_trend must be finite and nonnegative'
                return
            end if
            sys%v(3)=sigma2_trend
            fixed(3)=.true.
        end if
        if (present(sigma2_seasonal)) then
            if (.not.sys%seasonal_noise) then
                res%message='sigma2_seasonal is incompatible with the requested model'
                return
            end if
            if (.not.valid_variance(sigma2_seasonal)) then
                res%message='sigma2_seasonal must be finite and nonnegative'
                return
            end if
            sys%v(4)=sigma2_seasonal
            fixed(4)=.true.
        end if
        if (present(sigma2_frequency_seasonal)) then
            if (.not.sys%freq_noise) then
                res%message='sigma2_frequency_seasonal requires stochastic Fourier seasonal component'
                return
            end if
            if (.not.valid_variance(sigma2_frequency_seasonal)) then
                res%message='sigma2_frequency_seasonal must be finite and nonnegative'
                return
            end if
            sys%v(5)=sigma2_frequency_seasonal
            fixed(5)=.true.
        end if
        if (present(sigma2_cycle)) then
            if (.not.sys%cycle_noise) then
                res%message='sigma2_cycle requires stochastic_cycle=true'
                return
            end if
            if (.not.valid_variance(sigma2_cycle)) then
                res%message='sigma2_cycle must be finite and nonnegative'
                return
            end if
            sys%v(6)=sigma2_cycle
            fixed(6)=.true.
        end if
        if (present(cycle_frequency)) then
            if (.not.sys%cycle) then
                res%message='cycle_frequency requires cycle=true'
                return
            end if
            if (.not.ieee_is_finite(cycle_frequency)) then
                res%message='cycle_frequency must be finite'
                return
            end if
            if (cycle_frequency<=sys%cycle_freq_lower.or.cycle_frequency>=sys%cycle_freq_upper) then
                res%message='cycle_frequency must be strictly inside frequency bounds'
                return
            end if
            sys%cycle_frequency=cycle_frequency
            fixed(7)=.true.
        end if
        if (present(cycle_damping)) then
            if (.not.sys%cycle.or..not.sys%damped_cycle) then
                res%message='cycle_damping requires cycle=true and damped_cycle=true'
                return
            end if
            if (.not.ieee_is_finite(cycle_damping)) then
                res%message='cycle_damping must be finite'
                return
            end if
            if (cycle_damping<=0.0_dp.or.cycle_damping>1.0_dp) then
                res%message='cycle_damping must be in (0,1]'
                return
            end if
            sys%cycle_damping=cycle_damping
            fixed(8)=.true.
        end if
        diffuse=1.0e6_dp
        if (present(diffuse_variance)) diffuse=diffuse_variance
        if (.not.ieee_is_finite(diffuse)) then
            res%message='diffuse_variance must be finite and positive'
            return
        end if
        if (diffuse<=0.0_dp) then
            res%message='diffuse_variance must be positive'
            return
        end if
        allocate(a0(sys%k),p0(sys%k,sys%k))
        a0=0.0_dp
        p0=0.0_dp
        if (present(initial_state)) then
            if (size(initial_state)/=sys%k) then
                res%message='initial_state must have k_states entries'
                return
            end if
            if (any(.not.ieee_is_finite(initial_state))) then
                res%message='initial_state must be finite'
                return
            end if
            a0=initial_state
        else
            do i=1,sys%k
                p0(i,i)=diffuse
            end do
        end if
        if (present(initial_covariance)) then
            if (.not.present(initial_state)) then
                res%message='initial_covariance requires initial_state'
                return
            end if
            if (any(shape(initial_covariance)/=[sys%k,sys%k])) then
                res%message='initial_covariance must be (k_states,k_states)'
                return
            end if
            if (any(.not.ieee_is_finite(initial_covariance))) then
                res%message='initial_covariance must be finite'
                return
            end if
            if (maxval(abs(initial_covariance-transpose(initial_covariance)))>1.0e-10_dp* &
                max(1.0_dp,maxval(abs(initial_covariance)))) then
                res%message='initial_covariance must be symmetric'
                return
            end if
            do i=1,sys%k
                if (initial_covariance(i,i)<0.0_dp) then
                    res%message='initial_covariance diagonal must be nonnegative'
                    return
                end if
            end do
            p0=0.5_dp*(initial_covariance+transpose(initial_covariance))
            if (.not.covariance_is_psd(p0)) then
                res%message='initial_covariance must be positive semidefinite'
                return
            end if
        end if
        nburn=sys%k
        if (present(initial_state)) nburn=0
        if (present(loglikelihood_burn)) nburn=loglikelihood_burn
        if (nburn<0.or.nburn>=n) then
            res%message='loglikelihood_burn must be between 0 and nobs-1'
            return
        end if
        if (count(.not.ieee_is_nan(y(nburn+1:)))==0) then
            res%message='At least one observed point is needed after likelihood burn'
            return
        end if
        res%loglikelihood_burn=nburn
        res%initial_state=a0
        res%initial_covariance=p0
        res%design=sys%z
        res%n_params=count(active)
        do_opt=.true.
        if (present(optimized)) do_opt=optimized
        scale=0.0_dp
        do i=1,n
            if (ieee_is_finite(y(i))) scale=scale+y(i)/real(res%nvalid,dp)
        end do
        cost=0.0_dp
        do i=1,n
            if (ieee_is_finite(y(i))) cost=cost+(y(i)-scale)**2/real(res%nvalid,dp)
        end do
        scale=max(1.0e-4_dp,cost)
        if (.not.fixed(1).and.active(1)) sys%v(1)=0.1_dp*scale
        if (.not.fixed(2).and.active(2)) sys%v(2)=0.05_dp*scale
        if (.not.fixed(3).and.active(3)) sys%v(3)=0.002_dp*scale
        if (.not.fixed(4).and.active(4)) sys%v(4)=0.05_dp*scale
        if (.not.fixed(5).and.active(5)) sys%v(5)=0.05_dp*scale
        if (.not.fixed(6).and.active(6)) sys%v(6)=0.05_dp*scale
        if (active(7).and..not.fixed(7)) &
            sys%cycle_frequency=0.5_dp*(sys%cycle_freq_lower+sys%cycle_freq_upper)
        if (active(8).and..not.fixed(8)) sys%cycle_damping=0.9_dp
        nfree=0
        do j=1,8
            if (active(j).and..not.fixed(j).and.do_opt) then
                nfree=nfree+1
                ids(nfree)=j
            end if
        end do
        limit=1400
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (limit<1.or..not.ieee_is_finite(tolerance)) then
            res%message='max_iter must be positive and tol must be finite'
            return
        end if
        if (tolerance<=0.0_dp) then
            res%message='tol must be positive'
            return
        end if
        res%optimized=nfree>0
        res%converged=.true.
        if (nfree>0) then
            call fit_parameters(y,sys,ids(:nfree),a0,p0,nburn,limit,tolerance, &
                x,iter,converged)
            sys%v=x(:6)
            sys%cycle_frequency=x(7)
            sys%cycle_damping=x(8)
            res%iterations=iter
            res%converged=converged
        end if
        call configure_noise(sys)
        call configure_cycle(sys)
        call filter_series(y,sys,a0,p0,nburn,cost,ok,res)
        if (.not.ok) then
            res%message='Kalman likelihood undefined: nonpositive innovation variance'
            return
        end if
        res%sigma2_irregular=sys%v(1)
        res%sigma2_level=sys%v(2)
        res%sigma2_trend=sys%v(3)
        res%sigma2_seasonal=sys%v(4)
        res%sigma2_freq_seasonal=sys%v(5)
        res%sigma2_cycle=sys%v(6)
        res%cycle_frequency=merge(sys%cycle_frequency,0.0_dp,sys%cycle)
        res%cycle_damping=sys%cycle_damping
        res%transition=sys%t
        res%state_covariance=sys%q
        res%llf=-cost
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(res%n_likelihood,dp))*real(res%n_params,dp)
        res%status=0
        res%message='OK'
        if (.not.res%converged) then
            res%status=2
            res%message='Optimizer reached max_iter; fitted states and likelihood available'
        end if
    end function unobserved_components_fit

    pure logical function valid_variance(v)
        real(dp), intent(in) :: v                  !! Candidate nonnegative variance
        valid_variance=ieee_is_finite(v).and.v>=0.0_dp
    end function valid_variance

    logical function covariance_is_psd(cov) result(ok)
        !! Tolerant pivoted-free Schur complement test for semidefinite matrices.
        real(dp), intent(in) :: cov(:,:)     !! Symmetric covariance matrix
        real(dp), allocatable :: a(:,:)
        real(dp) :: threshold,pivot
        integer :: n,i,j,l
        n=size(cov,1)
        a=cov
        threshold=1.0e-10_dp*max(1.0_dp,maxval(abs(cov)))
        ok=.true.
        do i=1,n
            pivot=a(i,i)
            if (pivot<-threshold) then
                ok=.false.
                return
            end if
            if (pivot<=threshold) then
                if (i<n) then
                    if (maxval(abs(a(i,i+1:n)))>threshold) then
                        ok=.false.
                        return
                    end if
                end if
            else
                do j=i+1,n
                    do l=j,n
                        a(j,l)=a(j,l)-a(j,i)*a(l,i)/pivot
                        a(l,j)=a(j,l)
                    end do
                end do
            end if
        end do
    end function covariance_is_psd

    subroutine setup_structure(sys)
        type(structural_system), intent(inout) :: sys !! Structural state model
        integer :: i,s,idx,h
        real(dp) :: angle,c,sn
        allocate(sys%t(sys%k,sys%k),sys%z(sys%k),sys%q(sys%k,sys%k))
        sys%t=0.0_dp
        sys%z=0.0_dp
        sys%q=0.0_dp
        sys%t(1,1)=1.0_dp
        sys%z(1)=1.0_dp
        if (sys%trend) then
            sys%t(1,2)=1.0_dp
            sys%t(2,2)=1.0_dp
        end if
        if (sys%m>0) then
            s=sys%seasonal_index
            sys%z(s)=1.0_dp
            sys%t(s,s:s+sys%m-2)=-1.0_dp
            do i=s+1,s+sys%m-2
                sys%t(i,i-1)=1.0_dp
            end do
        end if
        do h=1,sys%harmonics
            idx=sys%freq_index+2*(h-1)
            sys%z(idx)=1.0_dp
            angle=2.0_dp*pi*real(h,dp)/real(sys%freq_period,dp)
            c=cos(angle)
            sn=sin(angle)
            sys%t(idx,idx)=c
            sys%t(idx,idx+1)=sn
            sys%t(idx+1,idx)=-sn
            sys%t(idx+1,idx+1)=c
        end do
        call configure_cycle(sys)
    end subroutine setup_structure

    subroutine configure_cycle(sys)
        !! The statsmodels rotating cycle uses [cos(w),sin(w); -sin(w),cos(w)]*rho.
        type(structural_system), intent(inout) :: sys !! State system to update
        integer :: i
        real(dp) :: c,sn,rho
        if (.not.sys%cycle) return
        i=sys%cycle_index
        c=cos(sys%cycle_frequency)
        sn=sin(sys%cycle_frequency)
        rho=1.0_dp
        if (sys%damped_cycle) rho=sys%cycle_damping
        sys%t(i,i)=rho*c
        sys%t(i,i+1)=rho*sn
        sys%t(i+1,i)=-rho*sn
        sys%t(i+1,i+1)=rho*c
        sys%z(i)=1.0_dp
    end subroutine configure_cycle

    subroutine configure_noise(sys)
        type(structural_system), intent(inout) :: sys !! Model with variances
        integer :: i
        sys%q=0.0_dp
        if (sys%level_noise) sys%q(1,1)=sys%v(2)
        if (sys%trend_noise) sys%q(2,2)=sys%v(3)
        if (sys%seasonal_noise) sys%q(sys%seasonal_index,sys%seasonal_index)=sys%v(4)
        if (sys%freq_noise) then
            do i=sys%freq_index,sys%freq_index+2*sys%harmonics-1
                sys%q(i,i)=sys%v(5)
            end do
        end if
        if (sys%cycle_noise) then
            sys%q(sys%cycle_index,sys%cycle_index)=sys%v(6)
            sys%q(sys%cycle_index+1,sys%cycle_index+1)=sys%v(6)
        end if
    end subroutine configure_noise

    subroutine filter_series(y,sys,a0,p0,burn,cost,ok,res)
        !! Conventional Kalman filter plus backward information-form state smoother.
        !! Predictor is x_t|t-1 and P_t|t-1, for observation indexed t.
        real(dp), intent(in) :: y(:)                  !! Time series
        type(structural_system), intent(in) :: sys    !! Structural T, Z and noise variances
        real(dp), intent(in) :: a0(:)                 !! Predicted mean at first observation
        real(dp), intent(in) :: p0(:,:)               !! Predicted covariance at first observation
        integer, intent(in) :: burn                  !! Initial likelihood contributions discarded
        real(dp), intent(out) :: cost                 !! Negative Gaussian log likelihood
        logical, intent(out) :: ok                    !! Valid numerical filter
        type(unobserved_components_results), intent(inout), optional :: res !! Full filter/smoother output
        real(dp), allocatable :: a(:),p(:,:),pf(:,:),kvec(:),pz(:),a_filtered(:)
        real(dp), allocatable :: prior_cov(:,:,:),k_history(:,:),innov(:),innov_var(:),r(:),l(:,:),rprev(:)
        real(dp) :: f,v,mean
        integer :: i,n,k,j,nlike
        n=size(y)
        k=sys%k
        allocate(a(k),p(k,k),pf(k,k),kvec(k),pz(k),a_filtered(k))
        a=a0
        p=p0
        cost=0.0_dp
        nlike=0
        ok=.false.
        ! Allocate zero-length scratch histories for likelihood-only calls. This
        ! keeps optimizer evaluations small and eliminates uninitialized arrays.
        allocate(prior_cov(k,k,merge(n,0,present(res))),k_history(k,merge(n,0,present(res))), &
            innov(merge(n,0,present(res))),innov_var(merge(n,0,present(res))))
        if (present(res)) then
            allocate(res%fittedvalues(n),res%resid(n),res%forecast_error_variance(n),res%loglikeobs(n))
            allocate(res%predicted_state(k,n),res%filtered_state(k,n),res%smoothed_state(k,n))
            res%loglikeobs=0.0_dp
        end if
        do i=1,n
            mean=dot_product(sys%z,a)
            pz=matmul(p,sys%z)
            f=dot_product(sys%z,pz)+sys%v(1)
            if (.not.ieee_is_finite(f)) return
            if (f<0.0_dp) return
            ! A missing point does not need a positive innovation variance;
            ! the next transition may inject process noise before observations resume.
            if (.not.ieee_is_nan(y(i)).and.f<=0.0_dp) return
            if (present(res)) then
                res%fittedvalues(i)=mean
                res%forecast_error_variance(i)=f
                res%predicted_state(:,i)=a
                prior_cov(:,:,i)=p
                innov_var(i)=f
            end if
            if (ieee_is_nan(y(i))) then
                kvec=0.0_dp
                v=0.0_dp
                a_filtered=a
                pf=p
                if (present(res)) res%resid(i)=ieee_value(0.0_dp,ieee_quiet_nan)
            else
                v=y(i)-mean
                kvec=pz/f
                a_filtered=a+kvec*v
                pf=p
                do j=1,k
                    pf(:,j)=pf(:,j)-kvec*pz(j)
                end do
                pf=0.5_dp*(pf+transpose(pf))
                if (i>burn) then
                    cost=cost+0.5_dp*(log(2.0_dp*pi)+log(f)+v*v/f)
                    if (present(res)) res%loglikeobs(i)=-0.5_dp*(log(2.0_dp*pi)+log(f)+v*v/f)
                    nlike=nlike+1
                end if
                if (present(res)) res%resid(i)=v
            end if
            if (present(res)) then
                res%filtered_state(:,i)=a_filtered
                k_history(:,i)=kvec
                innov(i)=v
            end if
            a=matmul(sys%t,a_filtered)
            p=matmul(sys%t,matmul(pf,transpose(sys%t)))+sys%q
            p=0.5_dp*(p+transpose(p))
            if (any(.not.ieee_is_finite(a)).or.any(.not.ieee_is_finite(p))) return
        end do
        ok=.true.
        if (present(res)) then
            res%n_likelihood=nlike
            res%last_covariance=pf
            allocate(r(k),rprev(k),l(k,k))
            r=0.0_dp
            do i=n,1,-1
                l=sys%t
                if (.not.ieee_is_nan(y(i))) then
                    do j=1,k
                        l(:,j)=l(:,j)-matmul(sys%t,k_history(:,i))*sys%z(j)
                    end do
                    rprev=sys%z*(innov(i)/innov_var(i))+matmul(transpose(l),r)
                else
                    rprev=matmul(transpose(l),r)
                end if
                res%smoothed_state(:,i)=res%predicted_state(:,i)+matmul(prior_cov(:,:,i),rprev)
                r=rprev
            end do
        end if
    end subroutine filter_series

    function uc_forecast(self,steps,z_score) result(fc)
        class(unobserved_components_results), intent(in) :: self !! Fitted state-space model
        integer, intent(in) :: steps                  !! Forecast horizon, >=1
        real(dp), intent(in), optional :: z_score    !! Normal quantile, default 1.95996
        type(uc_forecast_results) :: fc
        real(dp), allocatable :: a(:),p(:,:),hist(:,:,:),cross(:,:)
        real(dp) :: zcrit
        integer :: h,j,k
        if (steps<1) then
            fc%message='steps must be positive'
            return
        end if
        if (self%status/=0.and.self%status/=2) then
            fc%message='Forecast requires a fitted structural model'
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
        allocate(a(k),p(k,k),hist(k,k,steps),cross(k,k))
        allocate(fc%mean(steps),fc%variance(steps),fc%stderr(steps), &
            fc%lower(steps),fc%upper(steps),fc%covariance(steps,steps))
        a=self%filtered_state(:,self%nobs)
        p=self%last_covariance
        do h=1,steps
            a=matmul(self%transition,a)
            p=matmul(self%transition,matmul(p,transpose(self%transition)))+self%state_covariance
            p=0.5_dp*(p+transpose(p))
            hist(:,:,h)=p
            fc%mean(h)=dot_product(self%design,a)
            fc%variance(h)=max(0.0_dp,dot_product(self%design,matmul(p,self%design))+self%sigma2_irregular)
        end do
        fc%covariance=0.0_dp
        do h=1,steps
            fc%covariance(h,h)=fc%variance(h)
            cross=hist(:,:,h)
            do j=h+1,steps
                cross=matmul(cross,transpose(self%transition))
                fc%covariance(h,j)=dot_product(self%design,matmul(cross,self%design))
                fc%covariance(j,h)=fc%covariance(h,j)
            end do
        end do
        fc%stderr=sqrt(fc%variance)
        fc%lower=fc%mean-zcrit*fc%stderr
        fc%upper=fc%mean+zcrit*fc%stderr
        fc%status=0
        fc%message='OK'
    end function uc_forecast

    subroutine fit_parameters(y,base,ids,a0,p0,burn,limit,tol,best,iterations,converged)
        !! Nelder-Mead optimizing log variances and bounded cycle parameters.
        real(dp), intent(in) :: y(:)                   !! Time-series observations
        type(structural_system), intent(in) :: base   !! Structural model, including fixed variances
        integer, intent(in) :: ids(:)                  !! Free parameter indices, 1:8
        real(dp), intent(in) :: a0(:)                  !! First-period predicted mean
        real(dp), intent(in) :: p0(:,:)                !! First-period predicted covariance
        integer, intent(in) :: burn                   !! Likelihood burn-in
        integer, intent(in) :: limit                  !! Maximum simplex iterations
        real(dp), intent(in) :: tol                   !! Convergence tolerance
        real(dp), allocatable, intent(out) :: best(:) !! Six variances, angular frequency, damping
        integer, intent(out) :: iterations           !! Iterations executed
        logical, intent(out) :: converged            !! Converged by tolerance
        real(dp), allocatable :: x(:,:),value(:),center(:),xr(:),xe(:),xc(:)
        integer, allocatable :: order(:)
        integer :: n,j,i,tmp
        real(dp) :: fr,fe,fc,spread,rangeval
        n=size(ids)
        allocate(x(n,n+1),value(n+1),center(n),xr(n),xe(n),xc(n),order(n+1))
        do j=1,n
            select case (ids(j))
            case (1:6)
                x(j,1)=log(max(base%v(ids(j)),1.0e-12_dp))
            case (7)
                x(j,1)=log((base%cycle_frequency-base%cycle_freq_lower)/ &
                    (base%cycle_freq_upper-base%cycle_frequency))
            case (8)
                x(j,1)=log(base%cycle_damping/(1.0_dp-base%cycle_damping))
            end select
        end do
        do j=2,n+1
            x(:,j)=x(:,1)
            x(j-1,j)=x(j-1,j)+0.5_dp
        end do
        do j=1,n+1
            value(j)=evaluate(x(:,j))
        end do
        converged=.false.
        do iterations=1,limit
            order=[(i,i=1,n+1)]
            do i=1,n
                do j=i+1,n+1
                    if (value(order(j))<value(order(i))) then
                        tmp=order(i)
                        order(i)=order(j)
                        order(j)=tmp
                    end if
                end do
            end do
            spread=0.0_dp
            do j=2,n+1
                spread=max(spread,maxval(abs(x(:,order(j))-x(:,order(1)))))
            end do
            rangeval=maxval(abs(value-value(order(1))))
            if (spread<tol*(1.0_dp+maxval(abs(x(:,order(1))))).and. &
                rangeval<tol*(1.0_dp+abs(value(order(1))))) then
                converged=.true.
                exit
            end if
            center=0.0_dp
            do j=1,n
                center=center+x(:,order(j))
            end do
            center=center/real(n,dp)
            xr=2.0_dp*center-x(:,order(n+1))
            fr=evaluate(xr)
            if (fr<value(order(1))) then
                xe=center+2.0_dp*(xr-center)
                fe=evaluate(xe)
                if (fe<fr) then
                    x(:,order(n+1))=xe
                    value(order(n+1))=fe
                else
                    x(:,order(n+1))=xr
                    value(order(n+1))=fr
                end if
            else if (fr<value(order(n))) then
                x(:,order(n+1))=xr
                value(order(n+1))=fr
            else if (fr<value(order(n+1))) then
                xc=center+0.5_dp*(xr-center)
                fc=evaluate(xc)
                if (fc<=fr) then
                    x(:,order(n+1))=xc
                    value(order(n+1))=fc
                else
                    call shrink()
                end if
            else
                xc=center+0.5_dp*(x(:,order(n+1))-center)
                fc=evaluate(xc)
                if (fc<value(order(n+1))) then
                    x(:,order(n+1))=xc
                    value(order(n+1))=fc
                else
                    call shrink()
                end if
            end if
        end do
        if (iterations>limit) iterations=limit
        i=minloc(value,dim=1)
        allocate(best(8))
        call unpack(x(:,i),best)
    contains
        subroutine unpack(q,v)
            real(dp), intent(in) :: q(:)  !! Unrestricted optimizer coordinates
            real(dp), intent(out) :: v(8) !! Variances, frequency, damping
            integer :: ii,id
            real(dp) :: logistic
            v(:6)=base%v
            v(7)=base%cycle_frequency
            v(8)=base%cycle_damping
            do ii=1,n
                id=ids(ii)
                select case (id)
                case (1:6)
                    v(id)=exp(max(-38.0_dp,min(38.0_dp,q(ii))))
                case (7)
                    logistic=1.0_dp/(1.0_dp+exp(-max(-38.0_dp,min(38.0_dp,q(ii)))))
                    v(7)=base%cycle_freq_lower+(base%cycle_freq_upper-base%cycle_freq_lower)*logistic
                case (8)
                    v(8)=1.0_dp/(1.0_dp+exp(-max(-38.0_dp,min(38.0_dp,q(ii)))))
                end select
            end do
        end subroutine unpack

        real(dp) function evaluate(q) result(cost)
            real(dp), intent(in) :: q(:) !! Candidate unrestricted parameters
            real(dp) :: v(8)
            type(structural_system) :: s
            logical :: ok
            s=base
            call unpack(q,v)
            s%v=v(:6)
            s%cycle_frequency=v(7)
            s%cycle_damping=v(8)
            call configure_noise(s)
            call configure_cycle(s)
            call filter_series(y,s,a0,p0,burn,cost,ok)
            if (.not.ok.or..not.ieee_is_finite(cost)) cost=huge_cost
        end function evaluate

        subroutine shrink()
            integer :: ii,jj
            do jj=2,n+1
                ii=order(jj)
                x(:,ii)=x(:,order(1))+0.5_dp*(x(:,ii)-x(:,order(1)))
                value(ii)=evaluate(x(:,ii))
            end do
        end subroutine shrink
    end subroutine fit_parameters
end module statsmodels_structural
