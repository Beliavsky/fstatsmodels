! SPDX-License-Identifier: MIT
! Independent, self-contained Fortran 2008 implementation of Gaussian
! MarkovRegression and MarkovAutoregression (Hamilton filter / Kim smoother).
module statsmodels_markov_switching
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: max_joint_states=4096
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: markov_regression_fit, markov_autoregression_fit
    public :: markov_switching_results, markov_forecast_results

    type :: markov_forecast_results
        integer :: status=1                       !! 0 on success
        character(len=200) :: message='Not calculated'
        real(dp), allocatable :: mean(:)            !! Unconditional forecast, (steps)
        real(dp), allocatable :: variance(:)        !! Conditional forecast variance, (steps)
        real(dp), allocatable :: regime_probabilities(:,:) !! (k,steps)
    end type markov_forecast_results

    type :: markov_switching_results
        integer :: status=1                       !! 0 success; 1 input error; 2 estimation issue
        character(len=200) :: message='Not fitted'
        character(len=16) :: model='regression'     !! 'regression' or 'autoregression'
        integer :: nobs=0                         !! Number of likelihood observations
        integer :: order=0                        !! Lagged-regime depth
        integer :: k_regimes=0
        integer :: k_exog=0
        integer :: n_params=0
        integer :: iterations=0
        logical :: optimized=.false.
        logical :: converged=.false.
        logical :: switching_variance=.false.
        logical :: switching_intercept=.true.
        logical :: switching_exog=.true.
        logical :: switching_ar=.true.
        logical :: statsmodels_variance_alignment=.true. !! Match statsmodels AR(p>=2) variance broadcast
        real(dp) :: llf=0.0_dp
        real(dp) :: aic=0.0_dp
        real(dp) :: bic=0.0_dp
        real(dp), allocatable :: transition(:,:)   !! P(current, previous), columns sum to 1
        real(dp), allocatable :: initial_probabilities(:) !! Probabilities before the first regime
        real(dp), allocatable :: intercept(:)       !! Regime means, zero when trend='n'
        real(dp), allocatable :: coefficients(:,:)  !! Exogenous coefficients (exog,k)
        real(dp), allocatable :: ar(:,:)            !! Lagged centered-AR coefficients (order,k)
        real(dp), allocatable :: sigma2(:)          !! Observation noise variances, (k)
        real(dp), allocatable :: fittedvalues(:)    !! Expected one-step conditional predictions
        real(dp), allocatable :: resid(:)           !! Observed minus one-step fitted values
        real(dp), allocatable :: loglikeobs(:)      !! Log predictive density at each likelihood time
        real(dp), allocatable :: predicted_probabilities(:,:) !! (k,nobs)
        real(dp), allocatable :: filtered_probabilities(:,:)  !! (k,nobs)
        real(dp), allocatable :: smoothed_probabilities(:,:)  !! (k,nobs)
        real(dp), allocatable :: predicted_joint(:,:) !! (k**(order+1),nobs)
        real(dp), allocatable :: filtered_joint(:,:)  !! (k**(order+1),nobs)
        real(dp), allocatable :: smoothed_joint(:,:)  !! (k**(order+1),nobs)
    contains
        procedure :: forecast => markov_forecast
    end type markov_switching_results

contains

    function markov_regression_fit(y,k_regimes,transition,intercept,sigma2,exog,beta, &
        switching_variance,switching_intercept,switching_exog,initial_probabilities, &
        trend,optimized,max_iter,tol) result(res)
        !! Gaussian MarkovRegression, constant transition probabilities.
        !! Output arrays are Fortran column-major: (regime,observation).
        real(dp), intent(in) :: y(:)                    !! Finite series, n>=3
        integer, intent(in) :: k_regimes                !! Number of regimes, 2..6
        real(dp), intent(in), optional :: transition(:,:) !! Known P(current,previous), (k,k)
        real(dp), intent(in), optional :: intercept(:)   !! Known regime means, (k)
        real(dp), intent(in), optional :: sigma2(:)      !! Known variances, (k), all >0
        real(dp), intent(in), optional :: exog(:,:)      !! Predictors (nobs,k_exog), no constant
        real(dp), intent(in), optional :: beta(:,:)      !! Known exog coefficients, (k_exog,k)
        logical, intent(in), optional :: switching_variance !! If false, common variance (default false)
        logical, intent(in), optional :: switching_intercept !! If false, shared intercept (default true)
        logical, intent(in), optional :: switching_exog !! If false, shared exog coefficients (default true)
        real(dp), intent(in), optional :: initial_probabilities(:) !! Known initial distribution (k)
        character(len=*), intent(in), optional :: trend !! 'c' (default) or 'n' (no intercept)
        logical, intent(in), optional :: optimized     !! EM fit unknown parameters, default if unspecified
        integer, intent(in), optional :: max_iter     !! Maximum EM iterations (default 500)
        real(dp), intent(in), optional :: tol         !! Relative log likelihood tolerance (default 1e-9)
        type(markov_switching_results) :: res
        real(dp), allocatable :: xx(:,:),p(:,:),mu(:),coefs(:,:),v(:),p0(:),cx(:,:)
        real(dp) :: scale,center,tolerance,llprev,llnow
        integer :: n,k,m,it,limit,r
        logical :: fit_p,fit_mu,fit_beta,fit_var,do_opt,ok,has_c,cv,ci,ce,converged

        n=size(y); k=k_regimes
        res%model='regression'; res%k_regimes=k; res%order=0; res%nobs=n
        res%message='markov_regression_fit requires 2..6 regimes, n>=3, and finite data'
        if (k<2.or.k>6.or.n<3) return
        if (.not.all(ieee_is_finite(y))) return
        m=0
        if (present(exog)) then
            res%message='exog must have shape (nobs,k_exog) and finite values'
            if (size(exog,1)/=n.or..not.all(ieee_is_finite(exog))) return
            m=size(exog,2)
        end if
        res%k_exog=m
        allocate(xx(n,m)); if (present(exog)) xx=exog
        if (present(beta)) then
            res%message='beta must have shape (k_exog,k_regimes) and be finite'
            if (size(beta,1)/=m.or.size(beta,2)/=k) return
            if (.not.all(ieee_is_finite(beta))) return
        end if
        has_c=.true.
        if (present(trend)) then
            res%message="Only trend='c' or 'n' is supported"
            if (trend/='c'.and.trend/='n') return
            has_c=trend=='c'
        end if
        ci=.true.;ce=.true.;cv=.false.
        if (present(switching_intercept)) ci=switching_intercept
        if (present(switching_exog)) ce=switching_exog
        if (present(switching_variance)) cv=switching_variance
        res%switching_intercept=ci;res%switching_exog=ce;res%switching_variance=cv
        if (present(intercept)) then
            res%message='intercept must have shape (k_regimes) and be finite'
            if (size(intercept)/=k.or..not.all(ieee_is_finite(intercept))) return
            if (.not.has_c.and.any(abs(intercept)>0.0_dp)) then
                res%message="trend='n' requires zero intercept"
                return
            end if
            if (.not.ci.and.any(abs(intercept-intercept(1))>1.e-9_dp)) then
                res%message='Non-switching intercept must be the same in every regime'
                return
            end if
        end if
        if (present(beta)) then
            if (.not.ce.and.m>0) then
                if (any(abs(beta-spread(beta(:,1),2,k))>1.e-9_dp)) then
                    res%message='Non-switching exog coefficients must agree among regimes'
                    return
                end if
            end if
        end if
        res%message='Invalid transition probabilities or observation variances'
        if (.not.validate_model_inputs(k,transition,sigma2,cv,initial_probabilities)) return
        fit_p=.not.present(transition)
        fit_mu=has_c.and..not.present(intercept)
        fit_beta=m>0.and..not.present(beta)
        fit_var=.not.present(sigma2)
        do_opt=fit_p.or.fit_mu.or.fit_beta.or.fit_var
        if (present(optimized)) do_opt=optimized
        res%optimized=do_opt
        limit=500;if (present(max_iter)) limit=max_iter
        tolerance=1.e-9_dp;if (present(tol)) tolerance=tol
        res%message='max_iter must be positive and tol finite and positive'
        if (limit<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(p(k,k),mu(k),coefs(m,k),v(k),p0(k),cx(m+1,k))
        call initial_transition(k,p)
        if (present(transition)) p=transition
        center=sum(y)/real(n,dp)
        scale=max(sum((y-center)**2)/real(n,dp),1.e-8_dp)
        do r=1,k
            mu(r)=center+sqrt(scale)*real(2*r-k-1,dp)/real(max(1,k-1),dp)
        end do
        if (.not.ci) mu=center
        if (.not.has_c) mu=0.0_dp
        if (present(intercept)) mu=intercept
        coefs=0.0_dp
        if (present(beta)) coefs=beta
        v=max(scale/2.0_dp,1.e-8_dp)
        if (present(sigma2)) v=sigma2
        if (present(initial_probabilities)) then
            p0=initial_probabilities
        else
            call stationary_distribution(p,p0)
        end if
        converged=.not.do_opt
        llprev=-huge(1.0_dp)
        if (do_opt) then
            do it=1,limit
                if (.not.present(initial_probabilities)) call stationary_distribution(p,p0)
                call run_filter(y,xx,p,mu,coefs,reshape([real(dp)::],[0,k]),v,p0,0,res,ok)
                if (.not.ok) then
                    res%message='Numerical failure during Hamilton filtering'
                    return
                end if
                llnow=res%llf
                if (it>1) then
                    if (abs(llnow-llprev)<=tolerance*(1.0_dp+abs(llnow))) then
                        converged=.true.
                        exit
                    end if
                end if
                llprev=llnow
                if (fit_p) call update_transition(p,res)
                cx(1,:)=mu
                if (m>0) cx(2:,:)=coefs
                if (fit_mu.or.fit_beta) call update_regression_coefficients(y,xx,res%smoothed_probabilities, &
                    v,cx,has_c,ci,ce,fit_mu,fit_beta)
                mu=cx(1,:)
                if (m>0) coefs=cx(2:,:)
                if (fit_var) call update_regression_variances(y,xx,res%smoothed_probabilities, &
                    mu,coefs,v,cv,scale)
            end do
            res%iterations=min(it,limit)
        end if
        if (.not.present(initial_probabilities)) call stationary_distribution(p,p0)
        call run_filter(y,xx,p,mu,coefs,reshape([real(dp)::],[0,k]),v,p0,0,res,ok)
        if (.not.ok) then
            res%message='Final Hamilton filter failed'
            return
        end if
        res%converged=converged
        res%transition=p;res%initial_probabilities=p0
        res%intercept=mu;res%coefficients=coefs;res%sigma2=v
        allocate(res%ar(0,k))
        res%n_params=k*(k-1)+merge(k,1,ci)*merge(1,0,has_c)+ &
            m*merge(k,1,ce)+merge(k,1,cv)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(n,dp))*real(res%n_params,dp)
        res%message='OK';res%status=0
        if (do_opt.and..not.converged) res%message='EM maximum iteration count reached; fit usable'
    end function markov_regression_fit

    function markov_autoregression_fit(y,k_regimes,order,transition,intercept,ar,sigma2, &
        switching_variance,switching_intercept,switching_ar,initial_probabilities, &
        trend,optimized,max_iter,tol,statsmodels_variance_alignment) result(res)
        !! Gaussian MarkovAutoregression with conditional likelihood and regime-dependent means.
        !! y_t = mu(S_t) + sum_j phi(j,S_t)*(y_(t-j)-mu(S_(t-j))) + noise(S_t).
        !! Observations 1..order condition the first likelihood contribution, as in statsmodels.
        real(dp), intent(in) :: y(:)                    !! Finite observations, n>order+2
        integer, intent(in) :: k_regimes                !! Number of regimes 2..6
        integer, intent(in) :: order                    !! Autoregression order, 1..4
        real(dp), intent(in), optional :: transition(:,:) !! P(current,previous), (k,k)
        real(dp), intent(in), optional :: intercept(:)   !! Regime means (k), not AR intercepts
        real(dp), intent(in), optional :: ar(:,:)        !! Coefficients (order,k_regimes)
        real(dp), intent(in), optional :: sigma2(:)      !! Regime variances (k), >0
        logical, intent(in), optional :: switching_variance !! Default false
        logical, intent(in), optional :: switching_intercept !! Default true
        logical, intent(in), optional :: switching_ar !! Default true
        real(dp), intent(in), optional :: initial_probabilities(:) !! Probability of initial regime (k)
        character(len=*), intent(in), optional :: trend !! 'c' (default) or 'n'
        logical, intent(in), optional :: optimized     !! EM estimation of unspecified parameters
        integer, intent(in), optional :: max_iter     !! EM outer iterations, default 500
        real(dp), intent(in), optional :: tol         !! Relative likelihood tolerance
        logical, intent(in), optional :: statsmodels_variance_alignment !! Match Python variance broadcasting for AR(2+)
        type(markov_switching_results) :: res
        real(dp), allocatable :: xx(:,:),p(:,:),mu(:),phi(:,:),v(:),p0(:),empty_beta(:,:)
        real(dp) :: scale,center,tolerance,llprev,llnow
        integer :: n,k,lag,it,limit,r,nstate
        logical :: fit_p,fit_mu,fit_ar,fit_var,do_opt,ok,has_c,cv,ci,ca,converged

        n=size(y);k=k_regimes;lag=order
        res%model='autoregression';res%k_regimes=k;res%order=lag;res%nobs=n-lag
        res%message='Autoregression requires 2..6 regimes, order 1..4, finite y, and n>order+2'
        if (k<2.or.k>6.or.lag<1.or.lag>4.or.n<=lag+2) return
        if (.not.all(ieee_is_finite(y))) return
        nstate=k**(lag+1)
        res%message='Number of joint regime states exceeds maximum of 4096'
        if (nstate>max_joint_states) return
        has_c=.true.
        if (present(trend)) then
            res%message="Only trend='c' or 'n' is supported"
            if (trend/='c'.and.trend/='n') return
            has_c=trend=='c'
        end if
        ci=.true.;ca=.true.;cv=.false.
        if (present(switching_intercept)) ci=switching_intercept
        if (present(switching_ar)) ca=switching_ar
        if (present(switching_variance)) cv=switching_variance
        res%switching_intercept=ci;res%switching_ar=ca;res%switching_variance=cv
        res%statsmodels_variance_alignment=.true.
        if (present(statsmodels_variance_alignment)) res%statsmodels_variance_alignment=statsmodels_variance_alignment
        if (present(intercept)) then
            res%message='intercept must have shape (k) and finite values'
            if (size(intercept)/=k.or..not.all(ieee_is_finite(intercept))) return
            if (.not.has_c.and.any(abs(intercept)>0.0_dp)) return
            if (.not.ci.and.any(abs(intercept-intercept(1))>1.e-9_dp)) return
        end if
        if (present(ar)) then
            res%message='ar must be (order,k) and finite'
            if (size(ar,1)/=lag.or.size(ar,2)/=k.or..not.all(ieee_is_finite(ar))) return
            if (.not.ca) then
                if (any(abs(ar-spread(ar(:,1),2,k))>1.e-9_dp)) then
                    res%message='Non-switching AR coefficients must agree among regimes'
                    return
                end if
            end if
        end if
        res%message='Invalid transition probabilities or observation variances'
        if (.not.validate_model_inputs(k,transition,sigma2,cv,initial_probabilities)) return
        fit_p=.not.present(transition)
        fit_mu=has_c.and..not.present(intercept)
        fit_ar=.not.present(ar)
        fit_var=.not.present(sigma2)
        do_opt=fit_p.or.fit_mu.or.fit_ar.or.fit_var
        if (present(optimized)) do_opt=optimized
        res%optimized=do_opt
        limit=500;if (present(max_iter)) limit=max_iter
        tolerance=1.e-9_dp;if (present(tol)) tolerance=tol
        res%message='max_iter must be positive and tol finite and positive'
        if (limit<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(xx(n,0),p(k,k),mu(k),phi(lag,k),v(k),p0(k),empty_beta(0,k))
        call initial_transition(k,p)
        if (present(transition)) p=transition
        center=sum(y)/real(n,dp)
        scale=max(sum((y-center)**2)/real(n,dp),1.e-8_dp)
        do r=1,k
            mu(r)=center+sqrt(scale)*real(2*r-k-1,dp)/real(max(1,k-1),dp)
        end do
        if (.not.ci) mu=center
        if (.not.has_c) mu=0.0_dp
        if (present(intercept)) mu=intercept
        phi=0.0_dp;phi(1,:)=0.3_dp
        if (present(ar)) phi=ar
        v=max(scale/2.0_dp,1.e-8_dp)
        if (present(sigma2)) v=sigma2
        if (present(initial_probabilities)) then
            p0=initial_probabilities
        else
            call stationary_distribution(p,p0)
        end if
        converged=.not.do_opt;llprev=-huge(1.0_dp)
        if (do_opt) then
            do it=1,limit
                if (.not.present(initial_probabilities)) call stationary_distribution(p,p0)
                call run_filter(y,xx,p,mu,empty_beta,phi,v,p0,lag,res,ok, &
                    res%statsmodels_variance_alignment)
                if (.not.ok) then
                    res%message='Numerical failure during autoregression filtering'
                    return
                end if
                llnow=res%llf
                if (it>1) then
                    if (abs(llnow-llprev)<=tolerance*(1.0_dp+abs(llnow))) then
                        converged=.true.
                        exit
                    end if
                end if
                llprev=llnow
                if (fit_p) call update_transition(p,res)
                if (fit_ar.or.fit_mu) call update_ar_coefficients(y,res%smoothed_joint, &
                    mu,phi,v,lag,k,fit_mu,fit_ar,has_c,ci,ca, &
                    res%statsmodels_variance_alignment.and.cv)
                if (fit_var) call update_ar_variances(y,res%smoothed_joint,mu,phi,v, &
                    lag,k,cv,scale,res%statsmodels_variance_alignment)
            end do
            res%iterations=min(it,limit)
        end if
        if (.not.present(initial_probabilities)) call stationary_distribution(p,p0)
        call run_filter(y,xx,p,mu,empty_beta,phi,v,p0,lag,res,ok, &
                    res%statsmodels_variance_alignment)
        if (.not.ok) then
            res%message='Final autoregression Hamilton filter failed'
            return
        end if
        res%converged=converged
        res%transition=p;res%initial_probabilities=p0;res%intercept=mu
        res%ar=phi;res%sigma2=v;allocate(res%coefficients(0,k))
        res%n_params=k*(k-1)+merge(k,1,ci)*merge(1,0,has_c)+ &
            lag*merge(k,1,ca)+merge(k,1,cv)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(n-lag,dp))*real(res%n_params,dp)
        res%message='OK';res%status=0
        if (do_opt.and..not.converged) res%message='EM maximum iteration count reached; fit usable'
    end function markov_autoregression_fit

    logical function validate_model_inputs(k,transition,sigma2,switching_variance,initial_probabilities) result(ok)
        integer, intent(in) :: k                    !! Number of regimes
        real(dp), intent(in), optional :: transition(:,:) !! Optional transition matrix
        real(dp), intent(in), optional :: sigma2(:)  !! Optional regime variance vector
        logical, intent(in) :: switching_variance    !! Whether the variance switches
        real(dp), intent(in), optional :: initial_probabilities(:) !! Initial probabilities
        integer :: j
        ok=.false.
        if (present(transition)) then
            if (size(transition,1)/=k.or.size(transition,2)/=k) return
            if (.not.all(ieee_is_finite(transition))) return
            if (any(transition<0.0_dp).or.any(transition>1.0_dp)) return
            do j=1,k
                if (abs(sum(transition(:,j))-1.0_dp)>1.e-9_dp) return
            end do
        end if
        if (present(sigma2)) then
            if (size(sigma2)/=k) return
            if (.not.all(ieee_is_finite(sigma2))) return
            if (any(sigma2<=0.0_dp)) return
            if (.not.switching_variance) then
                if (any(abs(sigma2-sigma2(1))>1.e-9_dp*max(1.0_dp,sigma2(1)))) return
            end if
        end if
        if (present(initial_probabilities)) then
            if (size(initial_probabilities)/=k) return
            if (.not.all(ieee_is_finite(initial_probabilities))) return
            if (any(initial_probabilities<0.0_dp)) return
            if (abs(sum(initial_probabilities)-1.0_dp)>1.e-9_dp) return
        end if
        ok=.true.
    end function validate_model_inputs

    subroutine initial_transition(k,p)
        integer, intent(in) :: k                !! Regime count
        real(dp), intent(out) :: p(k,k)         !! Transition probabilities (current,previous)
        integer :: j
        p=0.1_dp/real(k-1,dp)
        do j=1,k
            p(j,j)=0.9_dp
        end do
    end subroutine initial_transition

    subroutine stationary_distribution(p,prob)
        !! Left eigenvector of P at eigenvalue one, via Cesaro-regularized power iteration.
        real(dp), intent(in) :: p(:,:)         !! Column-stochastic transition matrix
        real(dp), intent(out) :: prob(:)      !! Initial steady-state probabilities
        real(dp) :: next(size(prob))
        integer :: i,k
        k=size(prob)
        prob=1.0_dp/real(k,dp)
        do i=1,20000
            next=matmul(p,prob)
            next=0.5_dp*(next+prob) ! Helps periodic chains converge.
            if (maxval(abs(next-prob))<1.e-14_dp) exit
            prob=next
        end do
        prob=max(next,0.0_dp)
        prob=prob/sum(prob)
    end subroutine stationary_distribution

    subroutine run_filter(y,x,p,mu,beta,ar,v,init,order,res,ok,compat)
        !! Hamilton log-scaled forward filtering and Kim backward smoothing.
        !! Joint state q = (S_t,S_(t-1),...,S_(t-p)), digit zero changes fastest.
        real(dp), intent(in) :: y(:)            !! Observations, original length
        real(dp), intent(in) :: x(:,:)          !! Exog (n,m), empty for autoregression
        real(dp), intent(in) :: p(:,:)          !! Transition matrix (k,k)
        real(dp), intent(in) :: mu(:)           !! Regime intercepts / means (k)
        real(dp), intent(in) :: beta(:,:)       !! Exogenous coefficients (m,k)
        real(dp), intent(in) :: ar(:,:)         !! Lag coefficients (order,k)
        real(dp), intent(in) :: v(:)            !! Positive variances (k)
        real(dp), intent(in) :: init(:)         !! Initial regime distribution (k)
        integer, intent(in) :: order           !! AR lag order, zero for regression
        type(markov_switching_results), intent(inout) :: res !! Filter results
        logical, intent(out) :: ok             !! Successful numerics
        logical, intent(in), optional :: compat !! Python AR(p>=2) switching-variance alignment
        integer :: k,n,ns,t,q,idx,j,r,varreg,previous,successor,base,tail,origin
        real(dp) :: z,lsum,density,mlog,scale,prob,w
        logical :: compat_var
        real(dp), allocatable :: prior(:),posterior(:),lw(:),means(:)

        ok=.false.
        compat_var=.false.
        if (present(compat)) compat_var=compat
        k=size(p,1);n=size(y)-order;ns=k**(order+1)
        if (n<=0.or.ns>max_joint_states) return
        if (allocated(res%predicted_joint)) deallocate(res%predicted_joint)
        if (allocated(res%filtered_joint)) deallocate(res%filtered_joint)
        if (allocated(res%smoothed_joint)) deallocate(res%smoothed_joint)
        if (allocated(res%predicted_probabilities)) deallocate(res%predicted_probabilities)
        if (allocated(res%filtered_probabilities)) deallocate(res%filtered_probabilities)
        if (allocated(res%smoothed_probabilities)) deallocate(res%smoothed_probabilities)
        if (allocated(res%fittedvalues)) deallocate(res%fittedvalues)
        if (allocated(res%resid)) deallocate(res%resid)
        if (allocated(res%loglikeobs)) deallocate(res%loglikeobs)
        allocate(res%predicted_joint(ns,n),res%filtered_joint(ns,n), &
            res%smoothed_joint(ns,n),res%predicted_probabilities(k,n), &
            res%filtered_probabilities(k,n),res%smoothed_probabilities(k,n), &
            res%fittedvalues(n),res%resid(n),res%loglikeobs(n), &
            prior(ns),posterior(ns),lw(ns),means(ns))
        prior=0.0_dp
        do q=0,ns-1
            previous=mod(q/k**order,k)+1
            prob=init(previous)
            do j=order,1,-1
                successor=mod(q/k**(j-1),k)+1
                prob=prob*p(successor,previous)
                previous=successor
            end do
            prior(q+1)=prob
        end do
        prior=prior/sum(prior)
        res%llf=0.0_dp
        do t=1,n
            origin=t+order
            res%predicted_joint(:,t)=prior
            res%predicted_probabilities(:,t)=0.0_dp
            do q=0,ns-1
                r=mod(q,k)+1
                if (order==0) then
                    z=mu(r)
                    if (size(x,2)>0) z=z+dot_product(x(origin,:),beta(:,r))
                else
                    z=mu(r)
                    do j=1,order
                        previous=mod(q/k**j,k)+1
                        z=z+ar(j,r)*(y(origin-j)-mu(previous))
                    end do
                end if
                means(q+1)=z
                res%predicted_probabilities(r,t)=res%predicted_probabilities(r,t)+prior(q+1)
                if (prior(q+1)>0.0_dp) then
                    varreg=r
                    if (order>=2.and.compat_var) varreg=mod(q/k**(order-1),k)+1
                    density=-0.5_dp*(log(2.0_dp*pi*v(varreg))+(y(origin)-z)**2/v(varreg))
                    lw(q+1)=log(prior(q+1))+density
                else
                    lw(q+1)=-huge(1.0_dp)
                end if
            end do
            mlog=maxval(lw)
            if (.not.ieee_is_finite(mlog).or.mlog<=-huge(1.0_dp)/2.0_dp) return
            posterior=exp(lw-mlog)
            scale=sum(posterior)
            if (scale<=0.0_dp.or..not.ieee_is_finite(scale)) return
            posterior=posterior/scale
            lsum=mlog+log(scale)
            res%loglikeobs(t)=lsum
            res%llf=res%llf+lsum
            res%filtered_joint(:,t)=posterior
            res%filtered_probabilities(:,t)=0.0_dp
            do q=0,ns-1
                r=mod(q,k)+1
                res%filtered_probabilities(r,t)=res%filtered_probabilities(r,t)+posterior(q+1)
            end do
            res%fittedvalues(t)=dot_product(prior,means)
            res%resid(t)=y(origin)-res%fittedvalues(t)
            if (t<n) then
                prior=0.0_dp
                base=k**order
                do q=0,ns-1
                    r=mod(q,k)+1
                    tail=k*mod(q,base)
                    do j=1,k
                        idx=tail+j
                        prior(idx)=prior(idx)+posterior(q+1)*p(j,r)
                    end do
                end do
                prior=prior/sum(prior)
            end if
        end do
        res%smoothed_joint(:,n)=res%filtered_joint(:,n)
        base=k**order
        do t=n-1,1,-1
            do q=0,ns-1
                previous=mod(q,k)+1
                tail=k*mod(q,base)
                w=0.0_dp
                do j=1,k
                    idx=tail+j
                    if (res%predicted_joint(idx,t+1)>0.0_dp) then
                        w=w+p(j,previous)*res%smoothed_joint(idx,t+1)/ &
                            res%predicted_joint(idx,t+1)
                    end if
                end do
                res%smoothed_joint(q+1,t)=res%filtered_joint(q+1,t)*w
            end do
            z=sum(res%smoothed_joint(:,t))
            if (z<=0.0_dp.or..not.ieee_is_finite(z)) return
            res%smoothed_joint(:,t)=res%smoothed_joint(:,t)/z
        end do
        do t=1,n
            res%smoothed_probabilities(:,t)=0.0_dp
            do q=0,ns-1
                r=mod(q,k)+1
                res%smoothed_probabilities(r,t)=res%smoothed_probabilities(r,t)+ &
                    res%smoothed_joint(q+1,t)
            end do
        end do
        ok=.true.
    end subroutine run_filter

    subroutine update_transition(p,res)
        !! Expected transition counts from Kim-smoothed pair probabilities.
        real(dp), intent(inout) :: p(:,:)         !! P(current,previous), overwritten
        type(markov_switching_results), intent(in) :: res !! Filtered/smoothed joint state weights
        real(dp) :: counts(size(p,1),size(p,2)),newp(size(p,1),size(p,2)),den
        integer :: k,lag,base,ns,n,t,q,r,j,tail,idx
        k=size(p,1);lag=res%order;ns=size(res%filtered_joint,1)
        n=size(res%filtered_joint,2);base=k**lag
        counts=0.0_dp
        do t=1,n-1
            do q=0,ns-1
                j=mod(q,k)+1
                tail=k*mod(q,base)
                do r=1,k
                    idx=tail+r
                    den=res%predicted_joint(idx,t+1)
                    if (den>0.0_dp) then
                        counts(r,j)=counts(r,j)+res%filtered_joint(q+1,t)*p(r,j)* &
                            res%smoothed_joint(idx,t+1)/den
                    end if
                end do
            end do
        end do
        newp=p
        do j=1,k
            den=sum(counts(:,j))
            if (den>1.e-8_dp) then
                newp(:,j)=max(counts(:,j),1.e-10_dp)
                newp(:,j)=newp(:,j)/sum(newp(:,j))
            end if
        end do
        p=newp
    end subroutine update_transition

    subroutine update_regression_coefficients(y,x,gamma,var,c,has_c,ci,ce,fit_mu,fit_beta)
        !! Weighted constrained least squares for shared or switching regressors.
        real(dp), intent(in) :: y(:)                 !! Observed series
        real(dp), intent(in) :: x(:,:)               !! Exog (n,m)
        real(dp), intent(in) :: gamma(:,:)           !! Smoothed probabilities (k,n)
        real(dp), intent(in) :: var(:)               !! Fixed variances for this M step
        real(dp), intent(inout) :: c(:,:)            !! Coefficients (1+m,k), first is mean
        logical, intent(in) :: has_c                !! Intercept included in design
        logical, intent(in) :: ci                   !! Switching intercept flag
        logical, intent(in) :: ce                   !! Switching exog flag
        logical, intent(in) :: fit_mu               !! Reestimate intercepts
        logical, intent(in) :: fit_beta             !! Reestimate exog coefficients
        integer :: k,m,cols,map(size(c,1),size(c,2)),r,j,t,nd
        real(dp) :: values(size(c,1)),target,w
        real(dp), allocatable :: a(:,:),b(:),solution(:),d(:)
        logical :: switched,active,ok
        k=size(c,2);m=size(x,2);cols=m+1
        map=0;nd=0
        do j=1,cols
            active=merge(fit_mu.and.has_c,fit_beta,j==1)
            if (.not.active) cycle
            switched=merge(ci,ce,j==1)
            if (switched) then
                do r=1,k
                    nd=nd+1;map(j,r)=nd
                end do
            else
                nd=nd+1;map(j,:)=nd
            end if
        end do
        if (nd==0) return
        allocate(a(nd,nd),b(nd),solution(nd),d(nd))
        a=0.0_dp;b=0.0_dp
        do t=1,size(y)
            values(1)=1.0_dp
            if (m>0) values(2:)=x(t,:)
            do r=1,k
                w=gamma(r,t)/var(r)
                if (w<=0.0_dp) cycle
                target=y(t)
                d=0.0_dp
                do j=1,cols
                    if (map(j,r)==0) then
                        target=target-c(j,r)*values(j)
                    else
                        d(map(j,r))=d(map(j,r))+values(j)
                    end if
                end do
                b=b+w*d*target
                do j=1,nd
                    a(:,j)=a(:,j)+w*d*d(j)
                end do
            end do
        end do
        call solve_normal(a,b,solution,ok)
        if (.not.ok) return
        do j=1,cols
            do r=1,k
                if (map(j,r)>0) c(j,r)=solution(map(j,r))
            end do
        end do
    end subroutine update_regression_coefficients

    subroutine update_regression_variances(y,x,gamma,mu,beta,var,cv,scale)
        real(dp), intent(in) :: y(:)             !! Series (n)
        real(dp), intent(in) :: x(:,:)           !! Regressors (n,m)
        real(dp), intent(in) :: gamma(:,:)       !! Smoothed regime weights (k,n)
        real(dp), intent(in) :: mu(:)            !! Regime means (k)
        real(dp), intent(in) :: beta(:,:)        !! Regressor coefficients (m,k)
        real(dp), intent(inout) :: var(:)        !! Updated variances (k)
        logical, intent(in) :: cv               !! Switching variances
        real(dp), intent(in) :: scale           !! Overall data variance, for floor
        real(dp) :: s(size(var)),w(size(var)),resid
        integer :: k,n,r,t
        k=size(var);n=size(y)
        s=0.0_dp;w=0.0_dp
        do t=1,n
            do r=1,k
                resid=y(t)-mu(r)
                if (size(x,2)>0) resid=resid-dot_product(x(t,:),beta(:,r))
                s(r)=s(r)+gamma(r,t)*resid**2
                w(r)=w(r)+gamma(r,t)
            end do
        end do
        if (cv) then
            do r=1,k
                if (w(r)>1.e-6_dp) var(r)=max(s(r)/w(r),scale*1.e-10_dp)
            end do
        else
            var=max(sum(s)/sum(w),scale*1.e-10_dp)
        end if
    end subroutine update_regression_variances

    subroutine update_ar_coefficients(y,gamma,mu,phi,var,order,k,fit_mu,fit_ar,has_c,ci,ca,compat)
        !! Generalized EM via alternating conditional WLS, using full Kim joint states.
        real(dp), intent(in) :: y(:)             !! Original data with order conditioned observations
        real(dp), intent(in) :: gamma(:,:)       !! Smoothed joint (k**(order+1),n-order)
        real(dp), intent(inout) :: mu(:)         !! Updated regime means (k)
        real(dp), intent(inout) :: phi(:,:)      !! Updated AR coefficients (order,k)
        real(dp), intent(in) :: var(:)           !! Observation variance (k)
        integer, intent(in) :: order            !! AR order
        integer, intent(in) :: k                !! Regime count
        logical, intent(in) :: fit_mu           !! Fit (unknown) regime means
        logical, intent(in) :: fit_ar           !! Fit (unknown) AR coefficients
        logical, intent(in) :: has_c            !! Constant present
        logical, intent(in) :: ci               !! Switch mean by regime
        logical, intent(in) :: ca               !! Switch AR coefficients
        logical, intent(in) :: compat           !! Use Python AR(2+) variance alignment
        integer :: j,r,varreg,q,t,origin,lagreg,idx,nd,nstate,it
        integer :: map(order,k)
        real(dp), allocatable :: a(:,:),b(:),solution(:),d(:)
        real(dp) :: w,target
        logical :: ok
        nstate=size(gamma,1)
        do it=1,3
            if (fit_ar) then
                nd=0;map=0
                do j=1,order
                    if (ca) then
                        do r=1,k
                            nd=nd+1;map(j,r)=nd
                        end do
                    else
                        nd=nd+1;map(j,:)=nd
                    end if
                end do
                allocate(a(nd,nd),b(nd),solution(nd),d(nd))
                a=0.0_dp;b=0.0_dp
                do t=1,size(gamma,2)
                    origin=t+order
                    do q=0,nstate-1
                        r=mod(q,k)+1
                        varreg=r
                        if (compat.and.order>=2) varreg=mod(q/k**(order-1),k)+1
                        w=gamma(q+1,t)/var(varreg)
                        if (w<=0.0_dp) cycle
                        d=0.0_dp
                        do j=1,order
                            lagreg=mod(q/k**j,k)+1
                            d(map(j,r))=d(map(j,r))+y(origin-j)-mu(lagreg)
                        end do
                        target=y(origin)-mu(r)
                        b=b+w*d*target
                        do j=1,nd
                            a(:,j)=a(:,j)+w*d*d(j)
                        end do
                    end do
                end do
                call solve_normal(a,b,solution,ok)
                if (ok) then
                    do r=1,k
                        do j=1,order
                            phi(j,r)=solution(map(j,r))
                        end do
                    end do
                end if
                deallocate(a,b,solution,d)
            end if
            if (fit_mu.and.has_c) then
                nd=merge(k,1,ci)
                allocate(a(nd,nd),b(nd),solution(nd),d(nd))
                a=0.0_dp;b=0.0_dp
                do t=1,size(gamma,2)
                    origin=t+order
                    do q=0,nstate-1
                        r=mod(q,k)+1
                        varreg=r
                        if (compat.and.order>=2) varreg=mod(q/k**(order-1),k)+1
                        w=gamma(q+1,t)/var(varreg)
                        if (w<=0.0_dp) cycle
                        d=0.0_dp
                        idx=merge(r,1,ci)
                        d(idx)=d(idx)+1.0_dp
                        target=y(origin)
                        do j=1,order
                            lagreg=mod(q/k**j,k)+1
                            idx=merge(lagreg,1,ci)
                            d(idx)=d(idx)-phi(j,r)
                            target=target-phi(j,r)*y(origin-j)
                        end do
                        b=b+w*d*target
                        do j=1,nd
                            a(:,j)=a(:,j)+w*d*d(j)
                        end do
                    end do
                end do
                call solve_normal(a,b,solution,ok)
                if (ok) then
                    do r=1,k
                        mu(r)=solution(merge(r,1,ci))
                    end do
                end if
                deallocate(a,b,solution,d)
            end if
        end do
    end subroutine update_ar_coefficients

    subroutine update_ar_variances(y,gamma,mu,phi,var,order,k,cv,scale,compat)
        real(dp), intent(in) :: y(:)              !! Time series
        real(dp), intent(in) :: gamma(:,:)        !! Smoothed joint probabilities
        real(dp), intent(in) :: mu(:)             !! Regime means
        real(dp), intent(in) :: phi(:,:)          !! Lagged AR coefficients
        real(dp), intent(inout) :: var(:)         !! Regime noise variances
        integer, intent(in) :: order             !! AR order
        integer, intent(in) :: k                 !! Regime count
        logical, intent(in) :: cv                !! Switching variances
        real(dp), intent(in) :: scale            !! Variance scale for floor
        logical, intent(in) :: compat           !! Python AR(2+) variance alignment
        real(dp) :: total(k),weights(k),resid,w
        integer :: t,q,r,varreg,lagreg,j,origin
        total=0.0_dp;weights=0.0_dp
        do t=1,size(gamma,2)
            origin=t+order
            do q=0,size(gamma,1)-1
                r=mod(q,k)+1
                w=gamma(q+1,t)
                if (w<=0.0_dp) cycle
                resid=y(origin)-mu(r)
                do j=1,order
                    lagreg=mod(q/k**j,k)+1
                    resid=resid-phi(j,r)*(y(origin-j)-mu(lagreg))
                end do
                varreg=r
                if (cv.and.compat.and.order>=2) varreg=mod(q/k**(order-1),k)+1
                total(varreg)=total(varreg)+w*resid**2
                weights(varreg)=weights(varreg)+w
            end do
        end do
        if (cv) then
            do r=1,k
                if (weights(r)>1.e-6_dp) var(r)=max(total(r)/weights(r),scale*1.e-10_dp)
            end do
        else
            var=max(sum(total)/sum(weights),scale*1.e-10_dp)
        end if
    end subroutine update_ar_variances

    subroutine solve_normal(input,rhs,solution,ok)
        !! Small pivoted dense linear solver with a diagonal rank-deficiency ridge.
        !! Does not rely on BLAS/LAPACK, and never forms an explicit inverse.
        real(dp), intent(in) :: input(:,:)      !! Symmetric normal matrix
        real(dp), intent(in) :: rhs(:)          !! Right-hand side
        real(dp), intent(out) :: solution(:)    !! Computed coefficients
        logical, intent(out) :: ok             !! Matrix solved successfully
        real(dp) :: a(size(rhs),size(rhs)),b(size(rhs)),tmp(size(rhs)),z,matrix_scale
        integer :: n,i,j,pivot
        n=size(rhs)
        ok=.false.;solution=0.0_dp
        if (n==0) then
            ok=.true.
            return
        end if
        a=input;b=rhs
        matrix_scale=maxval(abs(a))
        if (.not.ieee_is_finite(matrix_scale).or.matrix_scale<=0.0_dp) return
        do i=1,n
            a(i,i)=a(i,i)+matrix_scale*1.e-10_dp
        end do
        do i=1,n
            pivot=i
            do j=i+1,n
                if (abs(a(j,i))>abs(a(pivot,i))) pivot=j
            end do
            if (abs(a(pivot,i))<matrix_scale*1.e-14_dp) return
            if (pivot/=i) then
                tmp=a(i,:);a(i,:)=a(pivot,:);a(pivot,:)=tmp
                z=b(i);b(i)=b(pivot);b(pivot)=z
            end if
            do j=i+1,n
                z=a(j,i)/a(i,i)
                a(j,i:n)=a(j,i:n)-z*a(i,i:n)
                b(j)=b(j)-z*b(i)
            end do
        end do
        do i=n,1,-1
            solution(i)=(b(i)-dot_product(a(i,i+1:n),solution(i+1:n)))/a(i,i)
        end do
        ok=all(ieee_is_finite(solution))
    end subroutine solve_normal

    function markov_forecast(self,steps,exog_future) result(fc)
        !! Exact one-step and marginal future mean/variance for Markov regression.
        !! Conditional on fitted coefficients and final filtered regime distribution.
        class(markov_switching_results), intent(in) :: self !! Fitted switching model
        integer, intent(in) :: steps                      !! Forecast horizon >=1
        real(dp), intent(in), optional :: exog_future(:,:) !! Future exog (steps,k_exog)
        type(markov_forecast_results) :: fc
        real(dp), allocatable :: probs(:),moments(:)
        real(dp) :: m
        integer :: j,r,k
        fc%message='Only regression forecasts are currently implemented'
        if (self%status/=0.or.self%model/='regression') return
        fc%message='steps must be positive'
        if (steps<1) return
        fc%message='For exogenous models, exog_future must be (steps,k_exog) and finite'
        if (self%k_exog>0.and..not.present(exog_future)) return
        if (present(exog_future)) then
            if (size(exog_future,1)/=steps.or.size(exog_future,2)/=self%k_exog) return
            if (.not.all(ieee_is_finite(exog_future))) return
        end if
        k=self%k_regimes
        allocate(probs(k),moments(k),fc%mean(steps),fc%variance(steps), &
            fc%regime_probabilities(k,steps))
        probs=self%filtered_probabilities(:,self%nobs)
        do j=1,steps
            probs=matmul(self%transition,probs)
            probs=probs/sum(probs)
            fc%regime_probabilities(:,j)=probs
            moments=self%intercept
            if (present(exog_future)) then
                do r=1,k
                    moments(r)=moments(r)+dot_product(exog_future(j,:),self%coefficients(:,r))
                end do
            end if
            m=dot_product(probs,moments)
            fc%mean(j)=m
            fc%variance(j)=max(0.0_dp,dot_product(probs,self%sigma2+moments**2)-m**2)
        end do
        fc%status=0;fc%message='OK'
    end function markov_forecast
end module statsmodels_markov_switching
