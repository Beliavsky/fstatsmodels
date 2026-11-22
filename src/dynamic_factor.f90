! SPDX-License-Identifier: MIT
! Multivariate dynamic factor state-space models (statsmodels.tsa.statespace.dynamic_factor).
! Independent Fortran 2008 implementation. Factor innovations have unit covariance;
! observation errors have scalar, diagonal, or full covariance and optional own AR dynamics.
module statsmodels_dynamic_factor
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: log2pi=log(2.0_dp*pi)
    real(dp), parameter :: z95=1.959963984540054_dp
    real(dp), parameter :: huge_cost=1.0e90_dp
    public :: dynamic_factor_fit, dynamic_factor_results, dynamic_factor_forecast_results

    type :: dynamic_factor_forecast_results
        real(dp), allocatable :: mean(:,:)          !! (steps,k_endog), predicted observations
        real(dp), allocatable :: variance(:,:)      !! (steps,k_endog), forecast variances
        real(dp), allocatable :: lower(:,:)         !! Pointwise normal 95 percent lower bounds
        real(dp), allocatable :: upper(:,:)         !! Pointwise normal 95 percent upper bounds
        real(dp), allocatable :: covariance(:,:,:,:) !! (k_endog,k_endog,steps,steps) joint covariance
        integer :: status=1                         !! 0 success
        character(len=200) :: message='Not computed' !! Diagnostic
    end type dynamic_factor_forecast_results

    type :: dynamic_factor_results
        real(dp), allocatable :: loadings(:,:)          !! (k_endog,k_factors), observation factor loadings
        real(dp), allocatable :: factor_ar(:,:,:)        !! (k_factors,k_factors,factor_order) VAR matrices
        real(dp), allocatable :: error_ar(:,:)          !! (k_endog,error_order), own-series AR coefficients
        real(dp), allocatable :: error_var_ar(:,:,:)     !! (k_endog,k_endog,error_order), joint error VAR
        real(dp), allocatable :: beta(:,:)              !! (k_endog,k_exog), exogenous regression slopes
        real(dp), allocatable :: error_cov(:,:)         !! (k_endog,k_endog), measurement/error innovation covariance
        real(dp), allocatable :: design(:,:)            !! (k_endog,k_states), observation matrix Z
        real(dp), allocatable :: transition(:,:)        !! (k_states,k_states), state transition T
        real(dp), allocatable :: state_noise(:,:)       !! (k_states,k_states), R Q R' (Q has unit factor block)
        real(dp), allocatable :: obs_noise(:,:)         !! (k_endog,k_endog), H
        real(dp), allocatable :: predicted_state(:,:)   !! (k_states,nobs), a(t|t-1)
        real(dp), allocatable :: filtered_state(:,:)    !! (k_states,nobs), a(t|t)
        real(dp), allocatable :: smoothed_state(:,:)    !! (k_states,nobs), a(t|all data)
        real(dp), allocatable :: predicted_cov(:,:,:)   !! (k_states,k_states,nobs), P(t|t-1)
        real(dp), allocatable :: filtered_cov(:,:,:)    !! (k_states,k_states,nobs), P(t|t)
        real(dp), allocatable :: smoothed_cov(:,:,:)    !! (k_states,k_states,nobs), P(t|all data)
        real(dp), allocatable :: fittedvalues(:,:)      !! (nobs,k_endog), one-step conditional means
        real(dp), allocatable :: resid(:,:)             !! (nobs,k_endog), NaN for missing observations
        real(dp), allocatable :: forecast_error_cov(:,:,:) !! (k_endog,k_endog,nobs), one-step covariance
        real(dp), allocatable :: loglikeobs(:)          !! (nobs), Gaussian log-density of observed components
        real(dp), allocatable :: last_state(:)          !! Filtered state following the final observation
        real(dp), allocatable :: last_covariance(:,:)   !! Covariance of last filtered state
        real(dp) :: llf=-huge_cost                     !! Gaussian log likelihood
        real(dp) :: aic=huge_cost                      !! Akaike information criterion
        real(dp) :: bic=huge_cost                      !! Schwarz information criterion
        integer :: nobs=0                             !! Number of time points
        integer :: nvalid=0                           !! Total number of observed scalar values
        integer :: k_endog=0                          !! Number of observed series
        integer :: k_factors=0                        !! Number of latent factors
        integer :: factor_order=0                     !! VAR order of the factors
        integer :: error_order=0                      !! AR order of observation-specific errors
        integer :: k_exog=0                           !! Number of exogenous regressors
        integer :: k_states=0                         !! Number of state variables
        integer :: n_params=0                         !! Number of parameters including fixed inputs
        integer :: iterations=0                       !! Optimization iterations
        integer :: status=1                           !! 0 success; 1 invalid; 2 optimizer limitation
        logical :: optimized=.false.                  !! Some parameters estimated
        logical :: error_var=.false.                  !! Joint VAR errors instead of individual AR errors
        logical :: converged=.false.                  !! Optimizer converged before iteration limit
        character(len=20) :: error_cov_type='diagonal' !! scalar, diagonal or unstructured
        character(len=200) :: message='Not fitted'     !! Status message
    contains
        procedure :: forecast => dynamic_factor_forecast
    end type dynamic_factor_results

    type :: factor_system
        integer :: n=0,m=0,p=0,q=0,nx=0,s=0
        real(dp), allocatable :: load(:,:),ar(:,:,:),ear(:,:),ear_full(:,:,:),beta(:,:),cov(:,:)
        real(dp), allocatable :: z(:,:),t(:,:),w(:,:),h(:,:),a0(:),p0(:,:)
        character(len=20) :: ctype='diagonal'
        logical :: known_init=.false.
        logical :: joint_error=.false.
    end type factor_system
contains
    function dynamic_factor_fit(y,k_factors,factor_order,loadings,factor_ar,error_cov, &
        exog,beta,error_order,error_ar,error_cov_type,optimized,max_iter,tol, &
        initial_state,initial_covariance,error_var,error_var_ar) result(res)
        !! Fit/evaluate a Gaussian multivariate dynamic factor model.
        !! y(t,series) follows statsmodels' conventional nobs-by-k_endog ordering.
        real(dp), intent(in) :: y(:,:)                      !! Observations (nobs,k_endog); NaN is missing
        integer, intent(in) :: k_factors                    !! Number of latent unit-variance factors (may be 0)
        integer, intent(in) :: factor_order                 !! Factor VAR lag order, 0 through 3
        real(dp), intent(in), optional :: loadings(:,:)     !! Fixed observation loadings (k_endog,k_factors)
        real(dp), intent(in), optional :: factor_ar(:,:,:)  !! Fixed factor VAR(k_factors,k_factors,p)
        real(dp), intent(in), optional :: error_cov(:,:)   !! Fixed error covariance (k_endog,k_endog)
        real(dp), intent(in), optional :: exog(:,:)        !! Exogenous design (nobs,k_exog)
        real(dp), intent(in), optional :: beta(:,:)        !! Fixed exogenous slopes (k_endog,k_exog)
        integer, intent(in), optional :: error_order       !! Individual error autoregression order, 0 to 2
        real(dp), intent(in), optional :: error_ar(:,:)    !! Fixed error AR (k_endog,error_order)
        character(len=*), intent(in), optional :: error_cov_type !! 'scalar','diagonal','unstructured'
        logical, intent(in), optional :: optimized         !! Estimate missing parameter groups; default yes
        integer, intent(in), optional :: max_iter         !! Nelder-Mead iteration limit (default 1200)
        real(dp), intent(in), optional :: tol              !! Simplex convergence tolerance (default 1e-7)
        real(dp), intent(in), optional :: initial_state(:) !! Known first-period predicted state, length k_states
        real(dp), intent(in), optional :: initial_covariance(:,:) !! Known first-period P, k_states by k_states
        logical, intent(in), optional :: error_var      !! Joint VAR errors (default false)
        real(dp), intent(in), optional :: error_var_ar(:,:,:) !! Fixed full error VAR (k_endog,k_endog,q)
        type(dynamic_factor_results) :: res
        type(factor_system) :: sys
        integer :: nobs,n,k,m,p,q,nx,s,j,i,countfree,limit
        logical :: do_opt,ok,free(5),converged
        real(dp) :: tolerance,variance

        nobs=size(y,1)
        n=size(y,2)
        m=k_factors
        p=factor_order
        q=0
        if (present(error_order)) q=error_order
        nx=0
        if (present(exog)) nx=size(exog,2)
        res%nobs=nobs
        res%k_endog=n
        res%k_factors=m
        res%factor_order=p
        res%error_order=q
        res%k_exog=nx
        if (n<2.or.nobs<2.or.m<0.or.m>n.or.p<0.or.p>3.or.q<0.or.q>2) then
            res%message='Require nobs>=2, k_endog>=2, 0<=factors<=k_endog, 0<=p<=3, 0<=q<=2'
            return
        end if
        if (m==0.and.q==0) then
            res%message='At least one latent factor or autoregressive error component is required'
            return
        end if
        if (m==0.and.p/=0) then
            res%message='factor_order must be zero when k_factors=0'
            return
        end if
        s=m*max(p,1)+q*n
        res%k_states=s
        if (s>64) then
            res%message='The current multivariate implementation supports no more than 64 states'
            return
        end if
        if (any(.not.ieee_is_finite(y).and..not.ieee_is_nan(y))) then
            res%message='Observed data may contain NaN but not infinity'
            return
        end if
        res%nvalid=count(.not.ieee_is_nan(y))
        if (res%nvalid<2) then
            res%message='At least two observed scalar values are needed'
            return
        end if
        if (present(exog)) then
            if (size(exog,1)/=nobs.or.any(.not.ieee_is_finite(exog))) then
                res%message='exog must have nobs rows and all entries finite'
                return
            end if
        end if
        if (present(beta).and..not.present(exog)) then
            res%message='beta requires exog'
            return
        end if
        sys%n=n
        sys%m=m
        sys%p=p
        sys%q=q
        sys%nx=nx
        sys%s=s
        if (present(error_var)) sys%joint_error=error_var
        res%error_var=sys%joint_error
        if (sys%joint_error.and.q==0) then
            res%message='error_var requires error_order >= 1'
            return
        end if
        if (sys%joint_error.and.present(error_ar)) then
            res%message='Use error_var_ar, not error_ar, with error_var=true'
            return
        end if
        if ((.not.sys%joint_error).and.present(error_var_ar)) then
            res%message='error_var_ar requires error_var=true'
            return
        end if
        if (present(error_cov_type)) sys%ctype=trim(adjustl(error_cov_type))
        if (sys%ctype/='scalar'.and.sys%ctype/='diagonal'.and.sys%ctype/='unstructured') then
            res%message='error_cov_type must be scalar, diagonal or unstructured'
            return
        end if
        res%error_cov_type=sys%ctype
        allocate(sys%load(n,m),sys%ar(m,m,p),sys%ear(n,q),sys%ear_full(n,n,q), &
            sys%beta(n,nx),sys%cov(n,n))
        allocate(sys%z(n,s),sys%t(s,s),sys%w(s,s),sys%h(n,n),sys%a0(s),sys%p0(s,s))
        sys%load=0.0_dp
        sys%ar=0.0_dp
        sys%ear=0.0_dp
        sys%ear_full=0.0_dp
        sys%beta=0.0_dp
        sys%cov=0.0_dp
        do j=1,n
            variance=0.0_dp
            k=0
            do i=1,nobs
                if (.not.ieee_is_nan(y(i,j))) then
                    variance=variance+y(i,j)**2
                    k=k+1
                end if
            end do
            if (k>0) variance=variance/real(k,dp)
            sys%cov(j,j)=max(0.05_dp,0.25_dp*variance)
        end do
        if (sys%ctype=='scalar') then
            variance=sum([(sys%cov(j,j),j=1,n)])/real(n,dp)
            do j=1,n
                sys%cov(j,j)=variance
            end do
        end if
        do j=1,m
            sys%load(mod(j-1,n)+1,j)=0.65_dp*sqrt(max(sys%cov(mod(j-1,n)+1,mod(j-1,n)+1),0.01_dp))
            if (p>0) sys%ar(j,j,1)=0.3_dp
        end do
        if (q>0) sys%ear(:,1)=0.2_dp
        if (present(loadings)) then
            if (size(loadings,1)/=n.or.size(loadings,2)/=m) then
                res%message='loadings shape must be (k_endog,k_factors)'
                return
            end if
            sys%load=loadings
        end if
        if (present(factor_ar)) then
            if (size(factor_ar,1)/=m.or.size(factor_ar,2)/=m.or.size(factor_ar,3)/=p) then
                res%message='factor_ar shape must be (k_factors,k_factors,factor_order)'
                return
            end if
            sys%ar=factor_ar
        end if
        if (present(error_ar)) then
            if (size(error_ar,1)/=n.or.size(error_ar,2)/=q) then
                res%message='error_ar shape must be (k_endog,error_order)'
                return
            end if
            sys%ear=error_ar
        end if
        if (present(error_var_ar)) then
            if (size(error_var_ar,1)/=n.or.size(error_var_ar,2)/=n.or. &
                size(error_var_ar,3)/=q) then
                res%message='error_var_ar shape must be (k_endog,k_endog,error_order)'
                return
            end if
            sys%ear_full=error_var_ar
        end if
        if (present(error_cov)) then
            if (size(error_cov,1)/=n.or.size(error_cov,2)/=n) then
                res%message='error_cov shape must be (k_endog,k_endog)'
                return
            end if
            sys%cov=error_cov
        end if
        if (present(beta)) then
            if (size(beta,1)/=n.or.size(beta,2)/=nx) then
                res%message='beta shape must be (k_endog,k_exog)'
                return
            end if
            sys%beta=beta
        end if
        if (any(.not.ieee_is_finite(sys%load)).or.any(.not.ieee_is_finite(sys%ar)).or. &
            any(.not.ieee_is_finite(sys%ear)).or.any(.not.ieee_is_finite(sys%ear_full)).or. &
            any(.not.ieee_is_finite(sys%cov)).or. &
            any(.not.ieee_is_finite(sys%beta))) then
            res%message='All supplied model parameters must be finite'
            return
        end if
        if (.not.valid_covariance(sys%cov,sys%ctype)) then
            res%message='Error covariance must be symmetric positive definite and satisfy error_cov_type'
            return
        end if
        if (present(initial_state).neqv.present(initial_covariance)) then
            res%message='initial_state and initial_covariance must be supplied together'
            return
        end if
        if (present(initial_state)) then
            if (size(initial_state)/=s.or.size(initial_covariance,1)/=s.or. &
                size(initial_covariance,2)/=s) then
                res%message='Known initial state/covariance dimensions must match k_states'
                return
            end if
            if (any(.not.ieee_is_finite(initial_state)).or. &
                any(.not.ieee_is_finite(initial_covariance))) then
                res%message='Known initialization must be finite'
                return
            end if
            if (maxval(abs(initial_covariance-transpose(initial_covariance)))>1.0e-8_dp) then
                res%message='Known initial covariance must be symmetric'
                return
            end if
            sys%known_init=.true.
            sys%a0=initial_state
            sys%p0=initial_covariance
        end if
        free=[m>0.and..not.present(loadings),nx>0.and..not.present(beta), &
            .not.present(error_cov),m>0.and.p>0.and..not.present(factor_ar), &
            q>0.and.((sys%joint_error.and..not.present(error_var_ar)).or. &
            ((.not.sys%joint_error).and..not.present(error_ar)))]
        do_opt=any(free)
        if (present(optimized)) do_opt=optimized
        if (do_opt) then
            if (.not.any(free)) then
                res%message='Nothing to estimate: every parameter group was supplied'
                return
            end if
            countfree=merge(n*m,0,free(1))+merge(nx*n,0,free(2))+ &
                merge(merge(n*(n+1)/2,merge(1,n,sys%ctype=='scalar'), &
                sys%ctype=='unstructured'),0,free(3))+ &
                merge(m*m*p,0,free(4))+merge(merge(n*n*q,n*q,sys%joint_error),0,free(5))
            if (countfree>50) then
                res%message='More than 50 free parameters: fix selected parameter groups'
                return
            end if
            limit=1200
            if (present(max_iter)) limit=max_iter
            tolerance=1.0e-7_dp
            if (present(tol)) tolerance=tol
            if (limit<1.or.tolerance<=0.0_dp) then
                res%message='max_iter must be positive and tol must be positive'
                return
            end if
            call optimize_model(y,exog,sys,free,limit,tolerance,res%iterations,converged)
            res%optimized=.true.
            res%converged=converged
        else
            res%converged=.true.
        end if
        call configure_system(sys,ok)
        if (.not.ok) then
            res%message='Unstable transition or invalid covariance / stationary initialization'
            return
        end if
        call gaussian_filter(y,exog,sys,.true.,res,ok)
        if (.not.ok) then
            res%message='Numerical failure in Gaussian Kalman filter (innovation covariance not positive definite)'
            return
        end if
        call gaussian_smooth(y,sys,res,ok)
        if (.not.ok) then
            res%message='Numerical failure in backward Kalman smoother'
            return
        end if
        res%loadings=sys%load
        res%factor_ar=sys%ar
        res%error_ar=sys%ear
        res%error_var_ar=sys%ear_full
        res%beta=sys%beta
        res%error_cov=sys%cov
        res%design=sys%z
        res%transition=sys%t
        res%state_noise=sys%w
        res%obs_noise=sys%h
        res%n_params=n*m+n*nx+merge(merge(1,n,sys%ctype=='scalar'),n*(n+1)/2,sys%ctype/='unstructured') &
            +m*m*p+merge(n*n*q,n*q,sys%joint_error)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(nobs,dp))*real(res%n_params,dp)
        res%status=0
        res%message='OK'
        if (res%optimized.and..not.res%converged) res%message='Valid model; optimizer reached iteration limit'
    end function dynamic_factor_fit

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

    subroutine configure_system(s,ok)
        type(factor_system), intent(inout) :: s !! Candidate state-space parameterization
        logical, intent(out) :: ok               !! True when stationary covariance exists
        integer :: n,m,p,q,ns,i,l,start
        real(dp), allocatable :: a(:,:),update(:,:),newp(:,:)
        real(dp) :: scale
        n=s%n
        m=s%m
        p=s%p
        q=s%q
        ns=s%s
        ok=.false.
        s%t=0.0_dp
        s%z=0.0_dp
        s%w=0.0_dp
        s%h=0.0_dp
        if (m>0) then
            s%z(:,1:m)=s%load
            do l=1,p
                s%t(1:m,(l-1)*m+1:l*m)=s%ar(:,:,l)
            end do
            do l=2,p
                do i=1,m
                    s%t((l-1)*m+i,(l-2)*m+i)=1.0_dp
                end do
            end do
            do i=1,m
                s%w(i,i)=1.0_dp
            end do
        end if
        if (q>0) then
            start=m*max(p,1)
            do i=1,n
                s%z(i,start+i)=1.0_dp
            end do
            do l=1,q
                if (s%joint_error) then
                    s%t(start+1:start+n,start+(l-1)*n+1:start+l*n)=s%ear_full(:,:,l)
                else
                    do i=1,n
                        s%t(start+i,start+(l-1)*n+i)=s%ear(i,l)
                    end do
                end if
            end do
            do l=2,q
                do i=1,n
                    s%t(start+(l-1)*n+i,start+(l-2)*n+i)=1.0_dp
                end do
            end do
            s%w(start+1:start+n,start+1:start+n)=s%cov
        else
            s%h=s%cov
        end if
        if (.not.s%known_init) then
            s%a0=0.0_dp
            s%p0=s%w
            a=s%t
            do i=1,70
                update=matmul(a,matmul(s%p0,transpose(a)))
                if (any(.not.ieee_is_finite(update))) return
                scale=max(1.0_dp,maxval(abs(s%p0)))
                newp=s%p0+update
                if (any(abs(newp)>1.0e25_dp)) return
                s%p0=0.5_dp*(newp+transpose(newp))
                if (maxval(abs(update))<=1.0e-12_dp*scale) exit
                a=matmul(a,a)
                if (any(.not.ieee_is_finite(a))) return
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
        type(factor_system), intent(in) :: s          !! Fully configured state matrices
        logical, intent(in) :: store                 !! Save filtering states and residuals
        type(dynamic_factor_results), intent(inout) :: res !! Result arrays when store=true
        logical, intent(out) :: ok                    !! All innovation covariances were SPD
        real(dp), allocatable :: ap(:),pf(:,:),an(:),pn(:,:),zobs(:,:),hobs(:,:),f(:,:),finv(:,:)
        real(dp), allocatable :: offset(:),mean(:),v(:),gain(:,:),vfull(:),u(:,:)
        integer, allocatable :: ids(:)
        real(dp) :: logdet,one_ll
        integer :: nobs,n,ns,j,t,nseen,k
        logical :: spd
        nobs=size(y,1)
        n=s%n
        ns=s%s
        allocate(ap(ns),pf(ns,ns),an(ns),pn(ns,ns),offset(n),mean(n),vfull(n))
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
            offset=0.0_dp
            if (present(exog)) offset=matmul(s%beta,exog(t,:))
            mean=matmul(s%z,ap)+offset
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
            ap=matmul(s%t,an)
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
        type(factor_system), intent(in) :: s          !! State-space representation
        type(dynamic_factor_results), intent(inout) :: res !! Filter results updated with smoothing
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

    function dynamic_factor_forecast(self,steps,exog_future) result(fc)
        !! Conditional forecast and joint cross-horizon covariance for all series.
        class(dynamic_factor_results), intent(in) :: self  !! Previous filtered model
        integer, intent(in) :: steps                     !! Horizons >0
        real(dp), intent(in), optional :: exog_future(:,:) !! Future exog (steps,k_exog)
        type(dynamic_factor_forecast_results) :: fc
        real(dp), allocatable :: ap(:),p(:,:),offset(:),powers(:,:,:),state_cov(:,:,:)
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
            fc%covariance(n,n,steps,steps),ap(ns),p(ns,ns),offset(n), &
            powers(ns,ns,0:steps),state_cov(ns,ns,steps))
        powers=0.0_dp
        do i=1,ns
            powers(i,i,0)=1.0_dp
        end do
        do h=1,steps
            powers(:,:,h)=matmul(self%transition,powers(:,:,h-1))
        end do
        ap=self%last_state
        p=self%last_covariance
        do h=1,steps
            ap=matmul(self%transition,ap)
            p=matmul(self%transition,matmul(p,transpose(self%transition)))+self%state_noise
            p=0.5_dp*(p+transpose(p))
            state_cov(:,:,h)=p
            offset=0.0_dp
            if (present(exog_future)) offset=matmul(self%beta,exog_future(h,:))
            fc%mean(h,:)=matmul(self%design,ap)+offset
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
    end function dynamic_factor_forecast

    subroutine optimize_model(y,exog,sys,free,limit,tolerance,iterations,converged)
        !! Nelder--Mead concentrated on unspecified parameter groups. A complete
        !! state-space likelihood is evaluated for each candidate (no Python runtime).
        real(dp), intent(in) :: y(:,:)               !! Observed series
        real(dp), intent(in), optional :: exog(:,:)  !! Exogenous variables
        type(factor_system), intent(inout) :: sys   !! Parameter values optimized in place
        logical, intent(in) :: free(5)              !! Free groups: Z, beta, covariance, factor AR, error AR
        integer, intent(in) :: limit                !! Maximum optimizer iterations
        real(dp), intent(in) :: tolerance           !! Termination threshold
        integer, intent(out) :: iterations          !! Completed iterations
        logical, intent(out) :: converged           !! True if converged
        type(factor_system) :: trial
        type(dynamic_factor_results) :: empty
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
            call configure_system(trial,ok)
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
        !! Encode arbitrary real slopes, log variances, and bounded AR coefficients.
        type(factor_system), intent(in) :: s !! Model parameter blocks
        logical, intent(in) :: free(5)      !! Groups to optimize
        real(dp), allocatable, intent(out) :: x(:) !! Unrestricted vector
        integer :: d,j,i,l,k
        real(dp), allocatable :: lower(:,:)
        logical :: ok
        d=merge(s%n*s%m,0,free(1))+merge(s%n*s%nx,0,free(2))+ &
            merge(merge(s%n*(s%n+1)/2,merge(1,s%n,s%ctype=='scalar'), &
                s%ctype=='unstructured'),0,free(3))+ &
            merge(s%m*s%m*s%p,0,free(4))+ &
            merge(merge(s%n*s%n*s%q,s%n*s%q,s%joint_error),0,free(5))
        allocate(x(d))
        k=0
        if (free(1)) then
            do j=1,s%m
                do i=1,s%n
                    k=k+1
                    x(k)=s%load(i,j)
                end do
            end do
        end if
        if (free(2)) then
            do j=1,s%nx
                do i=1,s%n
                    k=k+1
                    x(k)=s%beta(i,j)
                end do
            end do
        end if
        if (free(3)) then
            if (s%ctype=='unstructured') then
                call cholesky_lower(s%cov,lower,ok)
                if (.not.ok) error stop 'Non-SPD starting error covariance'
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
                do i=1,merge(1,s%n,s%ctype=='scalar')
                    k=k+1
                    x(k)=log(max(1.0e-8_dp,s%cov(i,i)))
                end do
            end if
        end if
        if (free(4)) then
            do l=1,s%p
                do j=1,s%m
                    do i=1,s%m
                        k=k+1
                        x(k)=atanh(max(-0.999_dp,min(0.999_dp,s%ar(i,j,l)/0.95_dp)))
                    end do
                end do
            end do
        end if
        if (free(5)) then
            do l=1,s%q
                do j=1,merge(s%n,1,s%joint_error)
                    do i=1,s%n
                        k=k+1
                        if (s%joint_error) then
                            x(k)=atanh(max(-0.999_dp,min(0.999_dp,s%ear_full(i,j,l)/0.95_dp)))
                        else
                            x(k)=atanh(max(-0.999_dp,min(0.999_dp,s%ear(i,l)/0.95_dp)))
                        end if
                    end do
                end do
            end do
        end if
    end subroutine pack_params

    subroutine unpack_params(x,s,free)
        !! Decode unrestricted vector and retain all fixed parameter groups.
        real(dp), intent(in) :: x(:)            !! Optimizer coordinates
        type(factor_system), intent(inout) :: s  !! Candidate model parameter blocks
        logical, intent(in) :: free(5)         !! Variable parameter groups
        integer :: i,j,l,k
        real(dp), allocatable :: lower(:,:)
        k=0
        if (free(1)) then
            do j=1,s%m
                do i=1,s%n
                    k=k+1
                    s%load(i,j)=x(k)
                end do
            end do
        end if
        if (free(2)) then
            do j=1,s%nx
                do i=1,s%n
                    k=k+1
                    s%beta(i,j)=x(k)
                end do
            end do
        end if
        if (free(3)) then
            s%cov=0.0_dp
            if (s%ctype=='unstructured') then
                allocate(lower(s%n,s%n))
                lower=0.0_dp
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
                do i=1,merge(1,s%n,s%ctype=='scalar')
                    k=k+1
                    s%cov(i,i)=exp(max(-28.0_dp,min(28.0_dp,x(k))))
                end do
                if (s%ctype=='scalar') then
                    do i=2,s%n
                        s%cov(i,i)=s%cov(1,1)
                    end do
                end if
            end if
        end if
        if (free(4)) then
            do l=1,s%p
                do j=1,s%m
                    do i=1,s%m
                        k=k+1
                        s%ar(i,j,l)=0.95_dp*tanh(x(k))
                    end do
                end do
            end do
        end if
        if (free(5)) then
            do l=1,s%q
                do j=1,merge(s%n,1,s%joint_error)
                    do i=1,s%n
                        k=k+1
                        if (s%joint_error) then
                            s%ear_full(i,j,l)=0.95_dp*tanh(x(k))
                        else
                            s%ear(i,l)=0.95_dp*tanh(x(k))
                        end if
                    end do
                end do
            end do
        end if
    end subroutine unpack_params
end module statsmodels_dynamic_factor
