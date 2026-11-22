! SPDX-License-Identifier: MIT
! VARMAX multivariate Gaussian vector ARMA models (statsmodels.tsa.statespace.varmax).
! Independent Fortran 2008 implementation with partial-missing multivariate
! Kalman filtering, information smoothing, likelihood, estimation and forecasts.
module statsmodels_varmax
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: log2pi=log(2.0_dp*pi)
    real(dp), parameter :: z95=1.959963984540054_dp
    real(dp), parameter :: huge_cost=1.0e90_dp
    public :: varmax_fit, varmax_results, varmax_forecast_results

    type :: varmax_forecast_results
        real(dp), allocatable :: mean(:,:)           !! (steps,n) future observation means
        real(dp), allocatable :: variance(:,:)       !! (steps,n) future marginal variances
        real(dp), allocatable :: lower(:,:)          !! Pointwise Gaussian 95 percent lower bounds
        real(dp), allocatable :: upper(:,:)          !! Pointwise Gaussian 95 percent upper bounds
        real(dp), allocatable :: covariance(:,:,:,:) !! (n,n,steps,steps) full cross-horizon covariance
        integer :: status=1                          !! Zero on success
        character(len=200) :: message='Not computed' !! Status information
    end type varmax_forecast_results

    type :: varmax_results
        real(dp), allocatable :: ar(:,:,:)          !! (n,n,p) vector autoregression lag matrices
        real(dp), allocatable :: ma(:,:,:)          !! (n,n,q) moving average lag matrices
        real(dp), allocatable :: trend_coeff(:,:)  !! (n,ktrend) constant/slope parameters
        real(dp), allocatable :: beta(:,:)         !! (n,kexog) exogenous coefficients
        real(dp), allocatable :: error_cov(:,:)    !! (n,n) innovation covariance
        real(dp), allocatable :: measurement_variance(:) !! (n) independent measurement variance
        real(dp), allocatable :: design(:,:)       !! (n,states) Kalman design Z
        real(dp), allocatable :: transition(:,:)   !! (states,states) Kalman T
        real(dp), allocatable :: state_noise(:,:)  !! (states,states) R Q R' covariance
        real(dp), allocatable :: obs_noise(:,:)    !! (n,n) diagonal measurement covariance
        real(dp), allocatable :: predicted_state(:,:) !! (states,nobs) a(t|t-1)
        real(dp), allocatable :: filtered_state(:,:)  !! (states,nobs) a(t|t)
        real(dp), allocatable :: smoothed_state(:,:)  !! (states,nobs) a(t|all data)
        real(dp), allocatable :: predicted_cov(:,:,:) !! (states,states,nobs)
        real(dp), allocatable :: filtered_cov(:,:,:)  !! (states,states,nobs)
        real(dp), allocatable :: smoothed_cov(:,:,:)  !! (states,states,nobs)
        real(dp), allocatable :: fittedvalues(:,:)    !! (nobs,n) predicted observations
        real(dp), allocatable :: resid(:,:)           !! (nobs,n) NaNs retained
        real(dp), allocatable :: forecast_error_cov(:,:,:) !! (n,n,nobs) F_t
        real(dp), allocatable :: loglikeobs(:)        !! (nobs) innovation log density
        real(dp), allocatable :: last_state(:)       !! (states) final filtered state
        real(dp), allocatable :: last_covariance(:,:) !! (states,states) filtered covariance
        real(dp) :: llf=-huge_cost
        real(dp) :: aic=huge_cost
        real(dp) :: bic=huge_cost
        integer :: nobs=0, nvalid=0, k_endog=0
        integer :: ar_order=0, ma_order=0, k_exog=0, k_states=0, n_params=0
        integer :: k_trend=0, trend_offset=1, iterations=0, status=1
        logical :: measurement_error=.false., optimized=.false., converged=.false.
        character(len=2) :: trend='c'
        character(len=20) :: error_cov_type='unstructured'
        character(len=200) :: message='Not fitted'
    contains
        procedure :: forecast => varmax_forecast
    end type varmax_results

    type :: varmax_system
        integer :: n=0,p=0,q=0,nx=0,kt=0,s=0,trend_offset=1
        real(dp), allocatable :: ar(:,:,:),ma(:,:,:),beta(:,:),coef(:,:),cov(:,:),measurement(:)
        real(dp), allocatable :: z(:,:),t(:,:),w(:,:),h(:,:),a0(:),p0(:,:)
        character(len=2) :: trend='c'
        character(len=20) :: ctype='unstructured'
        logical :: known_init=.false.,with_measurement=.false.
    end type varmax_system
contains
    function varmax_fit(y,ar_order,ma_order,ar,ma,trend,trend_coeff,exog,beta, &
        error_cov,error_cov_type,measurement_error,measurement_variance, &
        optimized,max_iter,tol,initial_state,initial_covariance,trend_offset) result(res)
        !! Evaluate or estimate a Gaussian VARMAX(p,q) via stationary Kalman MLE.
        real(dp), intent(in) :: y(:,:)               !! Observations (nobs,n), NaN denotes missing
        integer, intent(in) :: ar_order               !! Number of AR lags 0..3
        integer, intent(in) :: ma_order               !! Number of MA lags 0..3; at least one lag overall
        real(dp), intent(in), optional :: ar(:,:,:)  !! Fixed AR matrices (n,n,p)
        real(dp), intent(in), optional :: ma(:,:,:)  !! Fixed MA matrices (n,n,q)
        character(len=*), intent(in), optional :: trend !! n,c,t,ct (default c)
        real(dp), intent(in), optional :: trend_coeff(:,:) !! (n,ktrend) fixed trend coefficients
        real(dp), intent(in), optional :: exog(:,:)  !! (nobs,kexog) exogenous regressors
        real(dp), intent(in), optional :: beta(:,:)  !! (n,kexog) regression coefficients
        real(dp), intent(in), optional :: error_cov(:,:) !! (n,n) Gaussian innovation covariance
        character(len=*), intent(in), optional :: error_cov_type !! diagonal or unstructured
        logical, intent(in), optional :: measurement_error !! Include diagonal measurement covariance
        real(dp), intent(in), optional :: measurement_variance(:) !! (n) diagonal H, nonnegative
        logical, intent(in), optional :: optimized     !! Estimate absent blocks (default true if absent)
        integer, intent(in), optional :: max_iter     !! Nelder-Mead iterations, default 1200
        real(dp), intent(in), optional :: tol         !! Relative likelihood tolerance, default 1e-7
        real(dp), intent(in), optional :: initial_state(:) !! Known first-period predicted state (s)
        real(dp), intent(in), optional :: initial_covariance(:,:) !! Known first-period P (s,s)
        integer, intent(in), optional :: trend_offset !! Time index for first t term, default 1
        type(varmax_results) :: res
        type(varmax_system) :: sys
        integer :: nobs,n,p,q,nx,kt,ns,i,j,k,nfree,limit
        real(dp) :: variance,total,sumsq,meanv,tolerance
        logical :: free(6),do_opt,ok,converged
        nobs=size(y,1)
        n=size(y,2)
        p=ar_order
        q=ma_order
        nx=0
        if (present(exog)) nx=size(exog,2)
        res%nobs=nobs; res%k_endog=n; res%ar_order=p; res%ma_order=q; res%k_exog=nx
        if (nobs<3.or.n<2.or.p<0.or.p>3.or.q<0.or.q>3.or.p+q<1) then
            res%message='Require nobs>=3, k_endog>=2, 0<=p,q<=3, p+q>=1'
            return
        end if
        if (any(.not.ieee_is_finite(y).and..not.ieee_is_nan(y))) then
            res%message='Observations can contain finite values or NaN, but not infinity'
            return
        end if
        res%nvalid=count(.not.ieee_is_nan(y))
        if (res%nvalid<2) then
            res%message='At least two observed scalar values are required'
            return
        end if
        if (present(exog)) then
            if (size(exog,1)/=nobs.or.any(.not.ieee_is_finite(exog))) then
                res%message='exog must have nobs rows and finite entries'
                return
            end if
        end if
        if (present(beta).and..not.present(exog)) then
            res%message='beta requires exog'
            return
        end if
        sys%trend='c'
        if (present(trend)) sys%trend=trim(adjustl(trend))
        select case (sys%trend)
        case ('n'); kt=0
        case ('c','t'); kt=1
        case ('ct'); kt=2
        case default
            res%message='trend must be n, c, t or ct'
            return
        end select
        sys%kt=kt
        sys%trend_offset=1
        if (present(trend_offset)) sys%trend_offset=trend_offset
        res%k_trend=kt; res%trend=sys%trend; res%trend_offset=sys%trend_offset
        sys%ctype='unstructured'
        if (present(error_cov_type)) sys%ctype=trim(adjustl(error_cov_type))
        if (sys%ctype/='diagonal'.and.sys%ctype/='unstructured') then
            res%message='error_cov_type must be diagonal or unstructured'
            return
        end if
        res%error_cov_type=sys%ctype
        if (present(measurement_error)) sys%with_measurement=measurement_error
        if (present(measurement_variance)) then
            if (.not.sys%with_measurement) then
                res%message='measurement_variance requires measurement_error=true'
                return
            end if
        end if
        res%measurement_error=sys%with_measurement
        ns=n*(max(p,1)+q)
        res%k_states=ns
        if (ns>64) then
            res%message='State dimension greater than 64; reduce number of series or lags'
            return
        end if
        sys%n=n; sys%p=p; sys%q=q; sys%nx=nx; sys%s=ns
        allocate(sys%ar(n,n,p),sys%ma(n,n,q),sys%coef(n,kt),sys%beta(n,nx), &
            sys%cov(n,n),sys%measurement(n),sys%z(n,ns),sys%t(ns,ns), &
            sys%w(ns,ns),sys%h(n,n),sys%a0(ns),sys%p0(ns,ns))
        sys%ar=0.0_dp; sys%ma=0.0_dp; sys%coef=0.0_dp; sys%beta=0.0_dp
        sys%cov=0.0_dp; sys%measurement=0.0_dp
        if (p>0) then
            do i=1,n
                sys%ar(i,i,1)=0.2_dp
            end do
        end if
        do j=1,n
            total=0.0_dp; sumsq=0.0_dp; k=0
            do i=1,nobs
                if (ieee_is_nan(y(i,j))) cycle
                total=total+y(i,j)
                sumsq=sumsq+y(i,j)**2
                k=k+1
            end do
            meanv=0.0_dp
            if (k>0) meanv=total/real(k,dp)
            variance=0.0_dp
            if (k>0) variance=max(0.0_dp,sumsq/real(k,dp)-meanv*meanv)
            sys%cov(j,j)=max(0.03_dp,0.6_dp*variance)
            if (sys%trend=='c'.or.sys%trend=='ct') sys%coef(j,1)=0.8_dp*meanv
            if (sys%with_measurement) sys%measurement(j)=max(1.0e-4_dp,0.1_dp*sys%cov(j,j))
        end do
        if (present(ar)) then
            if (any(shape(ar)/=[n,n,p])) then
                res%message='ar shape must be (k_endog,k_endog,ar_order)'
                return
            end if
            sys%ar=ar
        end if
        if (present(ma)) then
            if (any(shape(ma)/=[n,n,q])) then
                res%message='ma shape must be (k_endog,k_endog,ma_order)'
                return
            end if
            sys%ma=ma
        end if
        if (present(trend_coeff)) then
            if (any(shape(trend_coeff)/=[n,kt])) then
                res%message='trend_coeff shape must be (k_endog,k_trend)'
                return
            end if
            sys%coef=trend_coeff
        end if
        if (present(beta)) then
            if (any(shape(beta)/=[n,nx])) then
                res%message='beta shape must be (k_endog,k_exog)'
                return
            end if
            sys%beta=beta
        end if
        if (present(error_cov)) then
            if (any(shape(error_cov)/=[n,n])) then
                res%message='error_cov shape must be (k_endog,k_endog)'
                return
            end if
            sys%cov=error_cov
        end if
        if (present(measurement_variance)) then
            if (size(measurement_variance)/=n) then
                res%message='measurement_variance size must match k_endog'
                return
            end if
            sys%measurement=measurement_variance
        end if
        if (any(.not.ieee_is_finite(sys%ar)).or.any(.not.ieee_is_finite(sys%ma)).or. &
            any(.not.ieee_is_finite(sys%coef)).or.any(.not.ieee_is_finite(sys%beta)).or. &
            any(.not.ieee_is_finite(sys%cov)).or.any(.not.ieee_is_finite(sys%measurement))) then
            res%message='Every supplied parameter must be finite'
            return
        end if
        if (.not.valid_covariance(sys%cov,sys%ctype)) then
            res%message='Innovation covariance must be symmetric positive definite and satisfy error_cov_type'
            return
        end if
        if (any(sys%measurement<0.0_dp)) then
            res%message='Measurement variances must be nonnegative'
            return
        end if
        if (present(initial_state).neqv.present(initial_covariance)) then
            res%message='initial_state and initial_covariance must both be provided'
            return
        end if
        if (present(initial_state)) then
            if (size(initial_state)/=ns.or.any(shape(initial_covariance)/=[ns,ns])) then
                res%message='Known initialization dimensions must match number of states'
                return
            end if
            if (any(.not.ieee_is_finite(initial_state)).or. &
                any(.not.ieee_is_finite(initial_covariance))) then
                res%message='Known initialization values must be finite'
                return
            end if
            if (maxval(abs(initial_covariance-transpose(initial_covariance)))>1.0e-8_dp) then
                res%message='Known initialization covariance must be symmetric'
                return
            end if
            sys%known_init=.true.
            sys%a0=initial_state; sys%p0=initial_covariance
        end if
        free=[p>0.and..not.present(ar),q>0.and..not.present(ma), &
            kt>0.and..not.present(trend_coeff),nx>0.and..not.present(beta), &
            .not.present(error_cov),sys%with_measurement.and..not.present(measurement_variance)]
        do_opt=any(free)
        if (present(optimized)) do_opt=optimized
        if (do_opt) then
            if (.not.any(free)) then
                res%message='No parameter group left to estimate'
                return
            end if
            nfree=merge(n*n*p,0,free(1))+merge(n*n*q,0,free(2))+ &
                merge(n*kt,0,free(3))+merge(n*nx,0,free(4))+ &
                merge(merge(n,n*(n+1)/2,sys%ctype=='diagonal'),0,free(5))+ &
                merge(n,0,free(6))
            if (nfree>50) then
                res%message='More than 50 free parameters; specify some fixed parameter groups'
                return
            end if
            limit=1200
            if (present(max_iter)) limit=max_iter
            tolerance=1.0e-7_dp
            if (present(tol)) tolerance=tol
            if (limit<1.or.tolerance<=0.0_dp) then
                res%message='max_iter and tol must be positive'
                return
            end if
            call optimize_model(y,exog,sys,free,limit,tolerance,res%iterations,converged)
            res%optimized=.true.; res%converged=converged
        else
            res%converged=.true.
        end if
        call configure_system(sys,exog,ok)
        if (.not.ok) then
            res%message='Unstable transition or invalid stationary/known initialization'
            return
        end if
        call gaussian_filter(y,exog,sys,.true.,res,ok)
        if (.not.ok) then
            res%message='Kalman filter failed (innovation covariance not positive definite)'
            return
        end if
        call gaussian_smooth(y,sys,res,ok)
        if (.not.ok) then
            res%message='Kalman smoother failed'
            return
        end if
        res%ar=sys%ar; res%ma=sys%ma; res%trend_coeff=sys%coef; res%beta=sys%beta
        res%error_cov=sys%cov; res%measurement_variance=sys%measurement
        res%design=sys%z; res%transition=sys%t
        res%state_noise=sys%w; res%obs_noise=sys%h
        res%n_params=n*n*(p+q)+n*(kt+nx)+merge(n,n*(n+1)/2,sys%ctype=='diagonal') &
            +merge(n,0,sys%with_measurement)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(nobs,dp))*real(res%n_params,dp)
        res%status=0; res%message='OK'
        if (do_opt.and..not.res%converged) res%message='OK: optimizer iteration cap reached'
    end function varmax_fit

    function deterministic(s,t,x) result(c)
        !! State intercept at observation index t (1-based), includes trend and exog.
        type(varmax_system), intent(in) :: s  !! Model coefficients and time trend
        integer, intent(in) :: t             !! Observation time index, first observation=1
        real(dp), intent(in), optional :: x(:) !! One exogenous row (k_exog)
        real(dp) :: c(s%s)
        c=0.0_dp
        select case (s%trend)
        case ('c')
            c(1:s%n)=s%coef(:,1)
        case ('t')
            c(1:s%n)=s%coef(:,1)*real(s%trend_offset+t-1,dp)
        case ('ct')
            c(1:s%n)=s%coef(:,1)+s%coef(:,2)*real(s%trend_offset+t-1,dp)
        end select
        if (present(x)) c(1:s%n)=c(1:s%n)+matmul(s%beta,x)
    end function deterministic

    logical function valid_covariance(cov,ctype) result(ok)
        real(dp), intent(in) :: cov(:,:) !! Candidate error covariance
        character(len=*), intent(in) :: ctype !! Covariance restrictions
        real(dp), allocatable :: inv(:,:)
        real(dp) :: logdet, scale
        logical :: spd
        integer :: n,i,j
        n=size(cov,1)
        ok=.false.
        if (any(.not.ieee_is_finite(cov))) return
        scale=max(1.0_dp,maxval(abs(cov)))
        if (maxval(abs(cov-transpose(cov)))>1.0e-9_dp*scale) return
        if (ctype=='scalar'.or.ctype=='diagonal') then
            do i=1,n
                do j=1,n
                    if (j/=i.and.abs(cov(i,j))>1.0e-9_dp*scale) return
                end do
                if (ctype=='scalar'.and.abs(cov(i,i)-cov(1,1))>1.0e-9_dp*scale) return
            end do
        end if
        call spd_inverse(cov,inv,logdet,spd)
        if (.not.spd) return
        ok=.true.
    end function valid_covariance

    subroutine configure_system(s,exog,ok)
        !! Construct states: [y_t,...,y_(t-p+1), eps_t,...,eps_(t-q+1)].
        !! statsmodels stationary mean uses the FIRST state_intercept column,
        !! which is the deterministic component for observation t=2.
        type(varmax_system), intent(inout) :: s !! Model to configure
        real(dp), intent(in), optional :: exog(:,:) !! Known exogenous rows
        logical, intent(out) :: ok         !! False when stationarity is not established
        integer :: n,p,q,ns,i,l,start
        real(dp), allocatable :: power(:,:),update(:,:),newp(:,:),mean_step(:)
        real(dp) :: scale
        n=s%n; p=s%p; q=s%q; ns=s%s
        ok=.false.
        s%t=0.0_dp; s%z=0.0_dp; s%w=0.0_dp; s%h=0.0_dp
        do i=1,n
            s%z(i,i)=1.0_dp
        end do
        do l=1,p
            s%t(1:n,(l-1)*n+1:l*n)=s%ar(:,:,l)
        end do
        do l=2,p
            do i=1,n
                s%t((l-1)*n+i,(l-2)*n+i)=1.0_dp
            end do
        end do
        start=n*max(1,p)
        do l=1,q
            s%t(1:n,start+(l-1)*n+1:start+l*n)=s%ma(:,:,l)
        end do
        do l=2,q
            do i=1,n
                s%t(start+(l-1)*n+i,start+(l-2)*n+i)=1.0_dp
            end do
        end do
        ! R Q R': identical contemporaneous shocks enter the y and MA state.
        s%w(1:n,1:n)=s%cov
        if (q>0) then
            s%w(1:n,start+1:start+n)=s%cov
            s%w(start+1:start+n,1:n)=s%cov
            s%w(start+1:start+n,start+1:start+n)=s%cov
        end if
        if (s%with_measurement) then
            do i=1,n
                s%h(i,i)=s%measurement(i)
            end do
        end if
        if (.not.s%known_init) then
            if (present(exog)) then
                s%a0=deterministic(s,2,exog(2,:))
            else
                s%a0=deterministic(s,2)
            end if
            s%p0=s%w
            power=s%t
            do i=1,70
                mean_step=matmul(power,s%a0)
                update=matmul(power,matmul(s%p0,transpose(power)))
                if (any(.not.ieee_is_finite(update)).or.any(.not.ieee_is_finite(mean_step))) return
                scale=max(1.0_dp,maxval(abs(s%p0)),maxval(abs(s%a0)))
                newp=s%p0+update
                if (any(abs(newp)>1.0e25_dp).or.any(abs(s%a0+mean_step)>1.0e25_dp)) return
                s%p0=0.5_dp*(newp+transpose(newp))
                s%a0=s%a0+mean_step
                if (max(maxval(abs(update)),maxval(abs(mean_step)))<=1.0e-12_dp*scale) exit
                power=matmul(power,power)
                if (any(.not.ieee_is_finite(power))) return
            end do
            if (i>70) return
        end if
        ok=.true.
    end subroutine configure_system

    subroutine cholesky_lower(a,l,ok)
        !! Triangular factor a=L*transpose(L) for positive-definite covariance.
        real(dp), intent(in) :: a(:,:) !! SPD covariance matrix
        real(dp), allocatable, intent(out) :: l(:,:) !! Lower factor
        logical, intent(out) :: ok       !! True for positive-definite a
        real(dp) :: pivot
        integer :: n,i,j,k
        n=size(a,1)
        allocate(l(n,n))
        l=0.0_dp
        ok=.false.
        do i=1,n
            do j=1,i
                pivot=a(i,j)
                do k=1,j-1
                    pivot=pivot-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (.not.ieee_is_finite(pivot).or.pivot<=1.0e-14_dp) return
                    l(i,j)=sqrt(pivot)
                else
                    l(i,j)=pivot/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_lower

    subroutine spd_inverse(a,inv,logdet,ok)
        !! Cholesky-based SPD inverse and log determinant (no external BLAS/LAPACK).
        real(dp), intent(in) :: a(:,:)       !! Symmetric positive-definite matrix
        real(dp), allocatable, intent(out) :: inv(:,:) !! Inverse, if success
        real(dp), intent(out) :: logdet     !! Natural log determinant
        logical, intent(out) :: ok         !! True on positive definite input
        real(dp), allocatable :: l(:,:),rhs(:),v(:)
        real(dp) :: pivot
        integer :: n,i,j,k
        n=size(a,1)
        allocate(l(n,n),inv(n,n),rhs(n),v(n))
        l=0.0_dp
        inv=0.0_dp
        ok=.false.
        logdet=0.0_dp
        do i=1,n
            do j=1,i
                pivot=a(i,j)
                do k=1,j-1
                    pivot=pivot-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (.not.ieee_is_finite(pivot).or.pivot<=1.0e-14_dp) return
                    l(i,j)=sqrt(pivot)
                    logdet=logdet+2.0_dp*log(l(i,j))
                else
                    l(i,j)=pivot/l(j,j)
                end if
            end do
        end do
        do j=1,n
            rhs=0.0_dp
            rhs(j)=1.0_dp
            do i=1,n
                v(i)=(rhs(i)-dot_product(l(i,1:i-1),v(1:i-1)))/l(i,i)
            end do
            do i=n,1,-1
                inv(i,j)=(v(i)-dot_product(l(i+1:n,i),inv(i+1:n,j)))/l(i,i)
            end do
        end do
        inv=0.5_dp*(inv+transpose(inv))
        ok=all(ieee_is_finite(inv))
    end subroutine spd_inverse

    subroutine gaussian_filter(y,exog,s,store,res,ok)
        !! Multivariate Gaussian Kalman filter; drop only missing observed components.
        real(dp), intent(in) :: y(:,:)               !! (nobs,k_endog), NaN denotes missing
        real(dp), intent(in), optional :: exog(:,:)  !! Exogenous design (nobs,k_exog)
        type(varmax_system), intent(in) :: s          !! Fully configured state matrices
        logical, intent(in) :: store                 !! Save filtering states and residuals
        type(varmax_results), intent(inout) :: res !! Result arrays when store=true
        logical, intent(out) :: ok                    !! All innovation covariances were SPD
        real(dp), allocatable :: ap(:),pf(:,:),an(:),pn(:,:),zobs(:,:),hobs(:,:),f(:,:),finv(:,:)
        real(dp), allocatable :: mean(:),v(:),gain(:,:),vfull(:),u(:,:)
        integer, allocatable :: ids(:)
        real(dp) :: logdet,one_ll
        integer :: nobs,n,ns,j,t,nseen,k
        logical :: spd
        nobs=size(y,1)
        n=s%n
        ns=s%s
        allocate(ap(ns),pf(ns,ns),an(ns),pn(ns,ns),mean(n),vfull(n))
        ap=s%a0
        pf=s%p0
        res%llf=0.0_dp
        ok=.false.
        if (store) then
            allocate(res%predicted_state(ns,nobs),res%filtered_state(ns,nobs), &
                res%smoothed_state(ns,nobs),res%predicted_cov(ns,ns,nobs), &
                res%filtered_cov(ns,ns,nobs),res%smoothed_cov(ns,ns,nobs), &
                res%fittedvalues(nobs,n),res%resid(nobs,n), &
                res%forecast_error_cov(n,n,nobs),res%loglikeobs(nobs))
            res%resid=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        do t=1,nobs
            if (any(.not.ieee_is_finite(ap)).or.any(.not.ieee_is_finite(pf))) return
            mean=matmul(s%z,ap)
            if (store) then
                res%predicted_state(:,t)=ap
                res%predicted_cov(:,:,t)=pf
                res%fittedvalues(t,:)=mean
                res%forecast_error_cov(:,:,t)=matmul(s%z,matmul(pf,transpose(s%z)))+s%h
            end if
            nseen=count(.not.ieee_is_nan(y(t,:)))
            one_ll=0.0_dp
            an=ap
            pn=pf
            if (nseen>0) then
                allocate(ids(nseen),zobs(nseen,ns),hobs(nseen,nseen),f(nseen,nseen), &
                    finv(nseen,nseen),v(nseen),gain(ns,nseen),u(ns,nseen))
                k=0
                do j=1,n
                    if (ieee_is_nan(y(t,j))) cycle
                    k=k+1
                    ids(k)=j
                    zobs(k,:)=s%z(j,:)
                    v(k)=y(t,j)-mean(j)
                    if (store) res%resid(t,j)=v(k)
                end do
                hobs=s%h(ids,ids)
                u=matmul(pf,transpose(zobs))
                f=matmul(zobs,u)+hobs
                call spd_inverse(f,finv,logdet,spd)
                if (.not.spd) return
                gain=matmul(u,finv)
                an=ap+matmul(gain,v)
                pn=pf-matmul(gain,transpose(u))
                pn=0.5_dp*(pn+transpose(pn))
                one_ll=-0.5_dp*(real(nseen,dp)*log2pi+logdet+dot_product(v,matmul(finv,v)))
                deallocate(ids,zobs,hobs,f,finv,v,gain,u)
            end if
            if (.not.ieee_is_finite(one_ll)) return
            res%llf=res%llf+one_ll
            if (store) then
                res%filtered_state(:,t)=an
                res%filtered_cov(:,:,t)=pn
                res%loglikeobs(t)=one_ll
            end if
            if (t<nobs) then
                if (present(exog)) then
                    ap=matmul(s%t,an)+deterministic(s,t+1,exog(t+1,:))
                else
                    ap=matmul(s%t,an)+deterministic(s,t+1)
                end if
            end if
            pf=matmul(s%t,matmul(pn,transpose(s%t)))+s%w
            pf=0.5_dp*(pf+transpose(pf))
        end do
        if (store) then
            res%last_state=an
            res%last_covariance=pn
        end if
        ok=.true.
    end subroutine gaussian_filter

    subroutine gaussian_smooth(y,s,res,ok)
        !! Durbin--Koopman information smoother avoids inverses of singular
        !! filtered covariances when observation noise lives in latent states.
        real(dp), intent(in) :: y(:,:)               !! Observed multivariate series
        type(varmax_system), intent(in) :: s          !! State-space representation
        type(varmax_results), intent(inout) :: res !! Filter results updated with smoothing
        logical, intent(out) :: ok                    !! Computation success flag
        real(dp), allocatable :: r(:),nmat(:,:),zobs(:,:),f(:,:),finv(:,:),v(:),u(:,:),kmat(:,:),lmat(:,:)
        real(dp), allocatable :: tmp(:,:),newn(:,:),rnew(:)
        integer, allocatable :: ids(:)
        real(dp) :: logdet
        integer :: ns,n,k,t,i,j
        logical :: spd
        ns=s%s
        n=s%n
        allocate(r(ns),nmat(ns,ns),lmat(ns,ns))
        r=0.0_dp
        nmat=0.0_dp
        ok=.false.
        do t=size(y,1),1,-1
            k=count(.not.ieee_is_nan(y(t,:)))
            lmat=s%t
            if (k>0) then
                allocate(ids(k),zobs(k,ns),f(k,k),v(k),u(ns,k),kmat(ns,k))
                j=0
                do i=1,n
                    if (ieee_is_nan(y(t,i))) cycle
                    j=j+1
                    ids(j)=i
                    zobs(j,:)=s%z(i,:)
                    v(j)=res%resid(t,i)
                end do
                u=matmul(res%predicted_cov(:,:,t),transpose(zobs))
                f=matmul(zobs,u)+s%h(ids,ids)
                call spd_inverse(f,finv,logdet,spd)
                if (.not.spd) return
                kmat=matmul(s%t,matmul(u,finv))
                lmat=s%t-matmul(kmat,zobs)
                rnew=matmul(transpose(zobs),matmul(finv,v))+matmul(transpose(lmat),r)
                newn=matmul(transpose(zobs),matmul(finv,zobs))+ &
                    matmul(transpose(lmat),matmul(nmat,lmat))
                r=rnew
                nmat=newn
                deallocate(ids,zobs,f,finv,v,u,kmat)
            else
                r=matmul(transpose(s%t),r)
                nmat=matmul(transpose(s%t),matmul(nmat,s%t))
            end if
            res%smoothed_state(:,t)=res%predicted_state(:,t)+matmul(res%predicted_cov(:,:,t),r)
            tmp=matmul(res%predicted_cov(:,:,t),matmul(nmat,res%predicted_cov(:,:,t)))
            res%smoothed_cov(:,:,t)=res%predicted_cov(:,:,t)-tmp
            res%smoothed_cov(:,:,t)=0.5_dp*(res%smoothed_cov(:,:,t)+transpose(res%smoothed_cov(:,:,t)))
            if (any(.not.ieee_is_finite(res%smoothed_state(:,t)))) return
        end do
        ok=.true.
    end subroutine gaussian_smooth

    function varmax_forecast(self,steps,exog_future) result(fc)
        !! Conditional forecast and joint cross-horizon covariance for all series.
        class(varmax_results), intent(in) :: self  !! Previous filtered model
        integer, intent(in) :: steps                     !! Horizons >0
        real(dp), intent(in), optional :: exog_future(:,:) !! Future exog (steps,k_exog)
        type(varmax_forecast_results) :: fc
        real(dp), allocatable :: ap(:),p(:,:),offset(:),powers(:,:,:),state_cov(:,:,:)
        type(varmax_system) :: ds
        real(dp), allocatable :: cross(:,:),cov(:,:)
        integer :: ns,n,h,g,i
        if (self%status/=0.or.steps<1) then
            fc%message='A valid fitted model and positive steps are required'
            return
        end if
        n=self%k_endog
        ns=self%k_states
        if (self%k_exog>0) then
            if (.not.present(exog_future)) then
                fc%message='exog_future required for a model containing exogenous regressors'
                return
            end if
            if (size(exog_future,1)/=steps.or.size(exog_future,2)/=self%k_exog) then
                fc%message='exog_future must have (steps,k_exog) shape'
                return
            end if
            if (any(.not.ieee_is_finite(exog_future))) then
                fc%message='exog_future must be finite'
                return
            end if
        else if (present(exog_future)) then
            fc%message='exog_future supplied but model has no exogenous variables'
            return
        end if
        allocate(fc%mean(steps,n),fc%variance(steps,n),fc%lower(steps,n),fc%upper(steps,n), &
            fc%covariance(n,n,steps,steps),ap(ns),p(ns,ns), &
            powers(ns,ns,0:steps),state_cov(ns,ns,steps))
        powers=0.0_dp
        do i=1,ns
            powers(i,i,0)=1.0_dp
        end do
        do h=1,steps
            powers(:,:,h)=matmul(self%transition,powers(:,:,h-1))
        end do
        ds%n=n; ds%s=ns; ds%trend=self%trend; ds%trend_offset=self%trend_offset
        ds%beta=self%beta; ds%coef=self%trend_coeff
        ap=self%last_state
        p=self%last_covariance
        do h=1,steps
            if (present(exog_future)) then
                offset=deterministic(ds,self%nobs+h,exog_future(h,:))
            else
                offset=deterministic(ds,self%nobs+h)
            end if
            ap=matmul(self%transition,ap)+offset
            p=matmul(self%transition,matmul(p,transpose(self%transition)))+self%state_noise
            p=0.5_dp*(p+transpose(p))
            state_cov(:,:,h)=p
            fc%mean(h,:)=matmul(self%design,ap)
            cov=matmul(self%design,matmul(p,transpose(self%design)))+self%obs_noise
            fc%variance(h,:)=[(max(0.0_dp,cov(i,i)),i=1,n)]
            fc%lower(h,:)=fc%mean(h,:)-z95*sqrt(fc%variance(h,:))
            fc%upper(h,:)=fc%mean(h,:)+z95*sqrt(fc%variance(h,:))
        end do
        do g=1,steps
            do h=1,steps
                if (h>=g) then
                    cross=matmul(powers(:,:,h-g),state_cov(:,:,g))
                else
                    cross=matmul(state_cov(:,:,h),transpose(powers(:,:,g-h)))
                end if
                fc%covariance(:,:,h,g)=matmul(self%design,matmul(cross,transpose(self%design)))
                if (h==g) fc%covariance(:,:,h,g)=fc%covariance(:,:,h,g)+self%obs_noise
            end do
        end do
        fc%status=0
        fc%message='OK'
    end function varmax_forecast

    subroutine optimize_model(y,exog,sys,free,limit,tolerance,iterations,converged)
        !! Nelder--Mead concentrated on unspecified parameter groups. A complete
        !! state-space likelihood is evaluated for each candidate (no Python runtime).
        real(dp), intent(in) :: y(:,:)               !! Observed series
        real(dp), intent(in), optional :: exog(:,:)  !! Exogenous variables
        type(varmax_system), intent(inout) :: sys   !! Parameter values optimized in place
        logical, intent(in) :: free(6)              !! Free groups: Z, beta, covariance, factor AR, error AR
        integer, intent(in) :: limit                !! Maximum optimizer iterations
        real(dp), intent(in) :: tolerance           !! Termination threshold
        integer, intent(out) :: iterations          !! Completed iterations
        logical, intent(out) :: converged           !! True if converged
        type(varmax_system) :: trial
        type(varmax_results) :: empty
        real(dp), allocatable :: simplex(:,:),values(:),center(:),xr(:),xe(:),xc(:),x0(:)
        integer, allocatable :: idx(:)
        real(dp) :: fr,fe,fc
        integer :: d,i,j,tmp,which
        call pack_params(sys,free,x0)
        d=size(x0)
        allocate(simplex(d,d+1),values(d+1),center(d),xr(d),xe(d),xc(d),idx(d+1))
        simplex(:,1)=x0
        do j=2,d+1
            simplex(:,j)=x0
            simplex(j-1,j)=simplex(j-1,j)+0.18_dp+0.06_dp*abs(x0(j-1))
        end do
        do j=1,d+1
            values(j)=evaluate(simplex(:,j))
        end do
        converged=.false.
        do iterations=1,limit
            idx=[(i,i=1,d+1)]
            do i=1,d
                do j=i+1,d+1
                    if (values(idx(j))<values(idx(i))) then
                        tmp=idx(i)
                        idx(i)=idx(j)
                        idx(j)=tmp
                    end if
                end do
            end do
            if (maxval(abs(values-values(idx(1))))<=tolerance*(1.0_dp+abs(values(idx(1)))).and. &
                maxval(abs(simplex-spread(simplex(:,idx(1)),2,d+1)))<=sqrt(tolerance)* &
                (1.0_dp+maxval(abs(simplex(:,idx(1)))))) then
                converged=.true.
                exit
            end if
            center=0.0_dp
            do j=1,d
                center=center+simplex(:,idx(j))
            end do
            center=center/real(d,dp)
            xr=2.0_dp*center-simplex(:,idx(d+1))
            fr=evaluate(xr)
            if (fr<values(idx(1))) then
                xe=center+2.0_dp*(xr-center)
                fe=evaluate(xe)
                if (fe<fr) then
                    simplex(:,idx(d+1))=xe
                    values(idx(d+1))=fe
                else
                    simplex(:,idx(d+1))=xr
                    values(idx(d+1))=fr
                end if
            else if (fr<values(idx(d))) then
                simplex(:,idx(d+1))=xr
                values(idx(d+1))=fr
            else if (fr<values(idx(d+1))) then
                xc=center+0.5_dp*(xr-center)
                fc=evaluate(xc)
                if (fc<=fr) then
                    simplex(:,idx(d+1))=xc
                    values(idx(d+1))=fc
                else
                    call shrink_simplex()
                end if
            else
                xc=center+0.5_dp*(simplex(:,idx(d+1))-center)
                fc=evaluate(xc)
                if (fc<values(idx(d+1))) then
                    simplex(:,idx(d+1))=xc
                    values(idx(d+1))=fc
                else
                    call shrink_simplex()
                end if
            end if
        end do
        if (iterations>limit) iterations=limit
        which=minloc(values,dim=1)
        call unpack_params(simplex(:,which),sys,free)
    contains
        real(dp) function evaluate(x) result(cost)
            real(dp), intent(in) :: x(:)          !! Candidate unrestricted parameter vector
            logical :: ok
            trial=sys
            call unpack_params(x,trial,free)
            cost=huge_cost
            if (.not.valid_covariance(trial%cov,trial%ctype)) return
            call configure_system(trial,exog,ok)
            if (.not.ok) return
            call gaussian_filter(y,exog,trial,.false.,empty,ok)
            if (.not.ok) return
            cost=-empty%llf
        end function evaluate

        subroutine shrink_simplex()
            integer :: jj,ii
            do jj=2,d+1
                ii=idx(jj)
                simplex(:,ii)=simplex(:,idx(1))+0.5_dp*(simplex(:,ii)-simplex(:,idx(1)))
                values(ii)=evaluate(simplex(:,ii))
            end do
        end subroutine shrink_simplex
    end subroutine optimize_model

    subroutine pack_params(s,free,x)
        !! Map unknown blocks onto unconstrained optimizer coordinates.
        type(varmax_system), intent(in) :: s   !! Model parameters
        logical, intent(in) :: free(6)         !! Free blocks AR,MA,trend,beta,Q,H
        real(dp), allocatable, intent(out) :: x(:) !! Optimizer coordinates
        real(dp), allocatable :: lower(:,:)
        integer :: d,i,j,l,k
        logical :: ok
        d=merge(s%n*s%n*s%p,0,free(1))+merge(s%n*s%n*s%q,0,free(2)) &
            +merge(s%n*s%kt,0,free(3))+merge(s%n*s%nx,0,free(4)) &
            +merge(merge(s%n,s%n*(s%n+1)/2,s%ctype=='diagonal'),0,free(5)) &
            +merge(s%n,0,free(6))
        allocate(x(d))
        k=0
        if (free(1)) then
            do l=1,s%p
                do j=1,s%n
                    do i=1,s%n
                        k=k+1; x(k)=atanh(max(-0.999_dp,min(0.999_dp,s%ar(i,j,l)/0.95_dp)))
                    end do
                end do
            end do
        end if
        if (free(2)) then
            do l=1,s%q
                do j=1,s%n
                    do i=1,s%n
                        k=k+1; x(k)=atanh(max(-0.999_dp,min(0.999_dp,s%ma(i,j,l)/0.95_dp)))
                    end do
                end do
            end do
        end if
        if (free(3)) then
            do j=1,s%kt
                do i=1,s%n
                    k=k+1; x(k)=s%coef(i,j)
                end do
            end do
        end if
        if (free(4)) then
            do j=1,s%nx
                do i=1,s%n
                    k=k+1; x(k)=s%beta(i,j)
                end do
            end do
        end if
        if (free(5)) then
            if (s%ctype=='unstructured') then
                call cholesky_lower(s%cov,lower,ok)
                if (.not.ok) error stop 'Internal non-SPD VARMAX starting covariance'
                do j=1,s%n
                    do i=j,s%n
                        k=k+1
                        if (i==j) then
                            x(k)=log(max(1.0e-8_dp,lower(i,j)))
                        else
                            x(k)=lower(i,j)
                        end if
                    end do
                end do
            else
                do i=1,s%n
                    k=k+1; x(k)=log(max(1.0e-8_dp,s%cov(i,i)))
                end do
            end if
        end if
        if (free(6)) then
            do i=1,s%n
                k=k+1; x(k)=log(max(1.0e-6_dp,s%measurement(i)))
            end do
        end if
    end subroutine pack_params

    subroutine unpack_params(x,s,free)
        !! Decode unknown blocks, preserving all externally fixed groups.
        real(dp), intent(in) :: x(:)          !! Unrestricted optimizer coordinates
        type(varmax_system), intent(inout) :: s !! Mutable model parameters
        logical, intent(in) :: free(6)        !! Which blocks to decode
        real(dp), allocatable :: lower(:,:)
        integer :: i,j,l,k
        k=0
        if (free(1)) then
            do l=1,s%p
                do j=1,s%n
                    do i=1,s%n
                        k=k+1; s%ar(i,j,l)=0.95_dp*tanh(x(k))
                    end do
                end do
            end do
        end if
        if (free(2)) then
            do l=1,s%q
                do j=1,s%n
                    do i=1,s%n
                        k=k+1; s%ma(i,j,l)=0.95_dp*tanh(x(k))
                    end do
                end do
            end do
        end if
        if (free(3)) then
            do j=1,s%kt
                do i=1,s%n
                    k=k+1; s%coef(i,j)=x(k)
                end do
            end do
        end if
        if (free(4)) then
            do j=1,s%nx
                do i=1,s%n
                    k=k+1; s%beta(i,j)=x(k)
                end do
            end do
        end if
        if (free(5)) then
            s%cov=0.0_dp
            if (s%ctype=='unstructured') then
                allocate(lower(s%n,s%n)); lower=0.0_dp
                do j=1,s%n
                    do i=j,s%n
                        k=k+1
                        if (i==j) then
                            lower(i,j)=exp(max(-28.0_dp,min(28.0_dp,x(k))))
                        else
                            lower(i,j)=x(k)
                        end if
                    end do
                end do
                s%cov=matmul(lower,transpose(lower))
            else
                do i=1,s%n
                    k=k+1; s%cov(i,i)=exp(max(-28.0_dp,min(28.0_dp,x(k))))
                end do
            end if
        end if
        if (free(6)) then
            do i=1,s%n
                k=k+1; s%measurement(i)=exp(max(-28.0_dp,min(28.0_dp,x(k))))
            end do
        end if
    end subroutine unpack_params
end module statsmodels_varmax
