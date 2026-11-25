! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.discrete.truncated_model.
! TruncatedLFGeneralizedPoisson GP-1 and GP-2. No Python source copied.
module statsmodels_truncated_generalized_poisson
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_regression, only : add_constant, ols, regression_results
    use statsmodels_truncated_poisson, only : truncated_poisson_fit, truncated_poisson_results
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: max_eta=35.0_dp, sqrt2=1.4142135623730950488016887242097_dp
    public :: truncated_generalized_poisson_fit, truncated_generalized_poisson_results
    public :: truncated_generalized_poisson_loglike_score, truncated_generalized_poisson_information
    public :: truncated_generalized_poisson_probabilities

    type :: truncated_generalized_poisson_results
        !! Maximum likelihood GP-1/GP-2 regression conditional on Y > truncation.
        real(dp), allocatable :: params(:)          !! [beta(k), raw alpha], alpha may be negative
        real(dp), allocatable :: bse(:)             !! MLE standard errors (k+1)
        real(dp), allocatable :: cov_params(:,:)    !! Observed inverse information
        real(dp), allocatable :: zvalues(:)         !! Asymptotic Wald statistics
        real(dp), allocatable :: pvalues(:)         !! Asymptotic two-sided normal p-values
        real(dp), allocatable :: fittedvalues(:)    !! E[Y|Y>t,X]
        real(dp), allocatable :: variance_trunc(:)  !! Var[Y|Y>t,X]
        real(dp), allocatable :: main_mean(:)       !! Base generalized-Poisson mu
        real(dp), allocatable :: resid_response(:)  !! y - E[Y|Y>t,X]
        real(dp) :: alpha=0.0_dp                   !! GP dispersion
        real(dp) :: llf=0.0_dp                     !! Maximized conditional log likelihood
        real(dp) :: aic=0.0_dp                     !! Akaike criterion
        real(dp) :: bic=0.0_dp                     !! Schwarz criterion
        real(dp) :: gradient_inf_norm=0.0_dp       !! max |score| / n
        integer :: p=2                            !! 1 GP-1, 2 GP-2
        integer :: truncation=0                   !! Y > t, t >= 0
        integer :: nobs=0                         !! Observations used
        integer :: n_exog=0                       !! Number of regression parameters
        integer :: df_model=0                     !! Slopes + dispersion, excluding intercept
        integer :: df_resid=0                     !! n-(k+1)
        integer :: iterations=0                   !! Accepted optimizer iterations
        integer :: status=1                       !! 0 success, 1 invalid, 2 nonconverged, 3 singular
        logical :: converged=.false.              !! Met score criterion
        logical :: inserted_intercept=.false.     !! Constant automatically inserted
        character(len=160) :: message='Not fitted' !! Diagnostic
    contains
        procedure :: predict => tgp_predict
        procedure :: variance => tgp_variance
        procedure :: predict_prob => tgp_predict_prob
        procedure :: predict_base => tgp_predict_base
    end type truncated_generalized_poisson_results

contains

    function truncated_generalized_poisson_fit(y,x,p,truncation,offset,exposure, &
        add_intercept,start_params,max_iter,tol) result(fit)
        !! Fit left-truncated generalized Poisson regression by safeguarded Newton iteration.
        integer, intent(in) :: y(:)                         !! Observed counts > truncation
        real(dp), intent(in) :: x(:,:)                      !! Design matrix (n,k)
        integer, intent(in), optional :: p                  !! 1 GP-1 or 2 GP-2 (default 2)
        integer, intent(in), optional :: truncation         !! Left truncation t (default 0)
        real(dp), intent(in), optional :: offset(:)         !! Offset in log mean
        real(dp), intent(in), optional :: exposure(:)       !! Positive exposure
        logical, intent(in), optional :: add_intercept     !! Add leading intercept if needed
        real(dp), intent(in), optional :: start_params(:)  !! Raw [beta,alpha]
        integer, intent(in), optional :: max_iter           !! Maximum Newton steps (default 250)
        real(dp), intent(in), optional :: tol               !! Mean absolute max score (default 5e-8)
        type(truncated_generalized_poisson_results) :: fit !! Fitted model
        type(regression_results) :: rank_fit
        type(truncated_poisson_results) :: initial
        real(dp), allocatable :: design(:,:),off(:),theta(:),gradient(:),information(:,:), &
            candidate(:),direction(:),covariance(:,:),mu(:)
        real(dp) :: ll,llnew,scale,tolerance,ridge,maxdiag,derivative,mucond,vcond
        integer :: n,k,m,t,cap,it,reg,j,ls,h
        logical :: ok,make_const,got,accepted
        n=size(y);fit%nobs=n
        fit%message='Need valid counts, finite X and n > k+1'
        if (n<4.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(x))) return
        fit%p=2
        if (present(p)) fit%p=p
        fit%truncation=0
        if (present(truncation)) fit%truncation=truncation
        t=fit%truncation
        fit%message='GP power must be 1 or 2; truncation must be in [0,1000]; y>truncation'
        if ((fit%p/=1.and.fit%p/=2).or.t<0.or.t>1000.or.any(y<=t)) return
        call make_offset(n,off,ok,offset,exposure)
        fit%message='Invalid offset or exposure'
        if (.not.ok) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) then
            design=add_constant(x)
            fit%inserted_intercept=size(design,2)>size(x,2)
        end if
        k=size(design,2);m=k+1
        fit%n_exog=k;fit%df_resid=n-m;fit%df_model=m
        fit%message='Insufficient observations or rank-deficient design'
        if (n<=m) return
        rank_fit=ols(real(y,dp),design)
        if (rank_fit%status/=0.or.rank_fit%rank/=k) return
        do j=1,k
            if (maxval(abs(design(:,j)-design(1,j)))<=1.0e-12_dp*max(1.0_dp,abs(design(1,j)))) then
                fit%df_model=m-1
                exit
            end if
        end do
        cap=250
        if (present(max_iter)) cap=max_iter
        tolerance=5.0e-8_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be positive and finite'
        if (cap<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(theta(m),gradient(m),information(m,m),candidate(m),direction(m),covariance(m,m))
        theta=0.0_dp
        ! A truncated-Poisson MLE is a more reliable initialization than OLS on log(y).
        initial=truncated_poisson_fit(y,design,truncation=t,offset=off,max_iter=120)
        if (initial%status==0) then
            theta(:k)=initial%params
        else
            rank_fit=ols(log(real(y,dp)+0.5_dp)-off,design)
            if (rank_fit%status/=0) return
            theta(:k)=rank_fit%params
        end if
        theta(m)=0.12_dp
        if (present(start_params)) then
            fit%message='start_params must have k+1 finite elements'
            if (size(start_params)/=m) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=start_params
        else
            ! Compare opposing dispersion signs, improving underdispersed cases.
            call evaluate(y,design,off,theta,fit%p,t,ll,valid=ok)
            if (.not.ok) then
                theta(m)=0.0_dp
                call evaluate(y,design,off,theta,fit%p,t,ll,valid=ok)
                if (.not.ok) return
            end if
            candidate=theta;candidate(m)=-0.09_dp
            call evaluate(y,design,off,candidate,fit%p,t,llnew,valid=ok)
            if (ok) then
                if (llnew>ll) theta=candidate
            end if
        end if
        fit%message='Likelihood invalid at initial parameters'
        call evaluate(y,design,off,theta,fit%p,t,ll,gradient,information,ok)
        if (.not.ok) return
        fit%message='Truncated generalized-Poisson Newton optimization did not converge'
        do it=1,cap
            fit%gradient_inf_norm=maxval(abs(gradient))/real(n,dp)
            if (fit%gradient_inf_norm<=tolerance) then
                fit%converged=.true.
                exit
            end if
            maxdiag=max(1.0_dp,maxval(abs([(information(j,j),j=1,m)])))
            ridge=0.0_dp;got=.false.
            do reg=1,20
                block
                    real(dp) :: a(m,m)
                    a=information
                    do j=1,m
                        a(j,j)=a(j,j)+ridge
                    end do
                    call solve_spd(a,gradient,direction,got)
                end block
                if (got) then
                    derivative=dot_product(gradient,direction)
                    if (ieee_is_finite(derivative).and.derivative>0.0_dp) exit
                end if
                got=.false.
                if (reg==1) then
                    ridge=1.0e-7_dp*maxdiag
                else
                    ridge=ridge*10.0_dp
                end if
            end do
            if (.not.got) then
                fit%status=3;fit%message='Cannot construct ascent Newton step'
                return
            end if
            scale=1.0_dp;accepted=.false.
            do ls=1,60
                candidate=theta+scale*direction
                call evaluate(y,design,off,candidate,fit%p,t,llnew,valid=ok)
                if (ok) then
                    if (llnew>=ll+1.0e-4_dp*scale*derivative) then
                        accepted=.true.;exit
                    end if
                end if
                scale=scale*0.5_dp
            end do
            if (.not.accepted) then
                if (fit%gradient_inf_norm<max(tolerance*10.0_dp,1.0e-7_dp)) then
                    fit%converged=.true.;exit
                end if
                fit%status=2;fit%message='Likelihood did not improve on line search'
                return
            end if
            theta=candidate;fit%iterations=it
            call evaluate(y,design,off,theta,fit%p,t,ll,gradient,information,ok)
            if (.not.ok) then
                fit%status=2;fit%message='Invalid likelihood after optimization step'
                return
            end if
        end do
        fit%gradient_inf_norm=maxval(abs(gradient))/real(n,dp)
        if (.not.fit%converged) fit%converged=fit%gradient_inf_norm<=tolerance
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        call inverse_spd(information,covariance,ok)
        if (.not.ok) then
            fit%status=3;fit%message='Observed information not positive definite'
            return
        end if
        fit%params=theta;fit%alpha=theta(m);fit%cov_params=covariance
        allocate(fit%bse(m),fit%zvalues(m),fit%pvalues(m))
        do h=1,m
            fit%bse(h)=sqrt(covariance(h,h))
        end do
        fit%zvalues=theta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        mu=exp(matmul(design,theta(:k))+off)
        fit%main_mean=mu
        allocate(fit%fittedvalues(n),fit%variance_trunc(n))
        do j=1,n
            call conditional_moments(mu(j),theta(m),fit%p,t,mucond,vcond,ok)
            if (.not.ok) then
                fit%status=2;fit%message='Conditional moments are not finite'
                return
            end if
            fit%fittedvalues(j)=mucond;fit%variance_trunc(j)=vcond
        end do
        fit%resid_response=real(y,dp)-fit%fittedvalues
        fit%llf=ll;fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        fit%status=0;fit%message='Converged'
    end function truncated_generalized_poisson_fit

    subroutine truncated_generalized_poisson_loglike_score(y,x,params,llf,score,valid, &
        p,truncation,offset,exposure)
        !! Exact conditional log likelihood and score in raw-alpha coordinates.
        integer, intent(in) :: y(:)                       !! Positive observed counts above t
        real(dp), intent(in) :: x(:,:)                    !! Full design (n,k)
        real(dp), intent(in) :: params(:)                 !! [beta, raw alpha]
        real(dp), intent(out) :: llf                       !! Conditional log likelihood
        real(dp), allocatable, intent(out) :: score(:)    !! Raw score vector (k+1)
        logical, intent(out) :: valid                     !! True if all contributions finite
        integer, intent(in), optional :: p                !! GP power, default 2
        integer, intent(in), optional :: truncation       !! Cutoff, default 0
        real(dp), intent(in), optional :: offset(:)       !! Log offset
        real(dp), intent(in), optional :: exposure(:)     !! Positive exposure
        real(dp), allocatable :: off(:)
        integer :: n,k,power,t
        logical :: ok
        n=size(y);k=size(x,2);llf=0.0_dp;valid=.false.
        allocate(score(k+1));score=0.0_dp
        power=2
        if (present(p)) power=p
        t=0
        if (present(truncation)) t=truncation
        if (power/=1.and.power/=2.or.t<0.or.t>1000) return
        if (size(x,1)/=n.or.size(params)/=k+1.or.n<1.or.k<1) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        call evaluate(y,x,off,params,power,t,llf,score,valid=valid)
    end subroutine truncated_generalized_poisson_loglike_score

    subroutine truncated_generalized_poisson_information(y,x,params,information,valid, &
        p,truncation,offset,exposure)
        !! Exact observed negative Hessian in raw-alpha parameterization.
        integer, intent(in) :: y(:)                          !! Counts > truncation
        real(dp), intent(in) :: x(:,:)                       !! Full regression design
        real(dp), intent(in) :: params(:)                    !! [beta, alpha]
        real(dp), allocatable, intent(out) :: information(:,:) !! (k+1,k+1) observed information
        logical, intent(out) :: valid                        !! True if computed
        integer, intent(in), optional :: p                   !! GP power 1 or 2
        integer, intent(in), optional :: truncation          !! Cutoff 0..1000
        real(dp), intent(in), optional :: offset(:)          !! Log offset
        real(dp), intent(in), optional :: exposure(:)        !! Exposure
        real(dp), allocatable :: off(:)
        real(dp) :: ll
        integer :: n,k,power,t
        logical :: ok
        n=size(y);k=size(x,2);valid=.false.
        allocate(information(k+1,k+1));information=0.0_dp
        power=2
        if (present(p)) power=p
        t=0
        if (present(truncation)) t=truncation
        if (power/=1.and.power/=2.or.t<0.or.t>1000) return
        if (size(x,1)/=n.or.size(params)/=k+1.or.n<1.or.k<1) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        call evaluate(y,x,off,params,power,t,ll,info=information,valid=valid)
    end subroutine truncated_generalized_poisson_information

    function truncated_generalized_poisson_probabilities(x,params,counts,p,truncation, &
        offset,exposure,valid) result(prob)
        !! Conditional mass at requested count values, zero for count <= t.
        real(dp), intent(in) :: x(:,:)                    !! Full design matrix
        real(dp), intent(in) :: params(:)                 !! [beta,alpha]
        integer, intent(in) :: counts(:)                  !! Counts to evaluate
        integer, intent(in), optional :: p                !! GP-1 or GP-2 (default 2)
        integer, intent(in), optional :: truncation       !! Left threshold, default 0
        real(dp), intent(in), optional :: offset(:)       !! Log offset
        real(dp), intent(in), optional :: exposure(:)     !! Positive exposure
        logical, intent(out), optional :: valid           !! True when all arguments valid
        real(dp), allocatable :: prob(:,:)                !! (n,m) conditional masses
        real(dp), allocatable :: off(:)
        real(dp) :: eta,mu,alpha,lp,tail,cdf
        integer :: n,k,power,t,i,j
        logical :: ok,possible
        n=size(x,1);k=size(x,2)
        allocate(prob(n,size(counts)));prob=0.0_dp
        if (present(valid)) valid=.false.
        power=2
        if (present(p)) power=p
        t=0
        if (present(truncation)) t=truncation
        if (n<1.or.k<1.or.size(params)/=k+1.or.size(counts)<1) return
        if ((power/=1.and.power/=2).or.t<0.or.t>1000) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        alpha=params(k+1)
        do i=1,n
            eta=dot_product(x(i,:),params(:k))+off(i)
            if (.not.ieee_is_finite(eta).or.abs(eta)>max_eta) return
            mu=exp(eta)
            call lower_tail(mu,alpha,power,t,tail,cdf,ok)
            if (.not.ok) return
            do j=1,size(counts)
                if (counts(j)<=t) cycle
                call kernel(mu,alpha,power,counts(j),lp,possible=possible)
                if (possible) prob(i,j)=exp(lp)/tail
            end do
        end do
        if (present(valid)) valid=.true.
    end function truncated_generalized_poisson_probabilities

    function tgp_predict_base(fit,xnew,offset,exposure,valid) result(mu)
        !! Base GP mean, distinct from E[Y|Y>t].
        class(truncated_generalized_poisson_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)                    !! New rows (n,k) or (n,k-1) if inserted intercept
        real(dp), intent(in), optional :: offset(:)         !! New log offsets
        real(dp), intent(in), optional :: exposure(:)       !! New exposures
        logical, intent(out), optional :: valid             !! Prediction valid
        real(dp), allocatable :: mu(:)                      !! Base count means
        real(dp), allocatable :: design(:,:),off(:),eta(:)
        integer :: n,k
        logical :: ok
        n=size(xnew,1);k=fit%n_exog
        allocate(mu(n));mu=0.0_dp
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params)) return
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k));design(:,1)=1.0_dp;design(:,2:)=xnew
        else
            design=xnew
        end if
        if (n<1.or.size(design,2)/=k) return
        if (.not.all(ieee_is_finite(design))) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        eta=matmul(design,fit%params(:k))+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(abs(eta)>max_eta)) return
        mu=exp(eta)
        if (present(valid)) valid=.true.
    end function tgp_predict_base

    function tgp_predict(fit,xnew,offset,exposure,valid) result(mean)
        !! Conditional E[Y|Y>t,X].
        class(truncated_generalized_poisson_results), intent(in) :: fit !! Fitted regression
        real(dp), intent(in) :: xnew(:,:)                    !! Covariates
        real(dp), intent(in), optional :: offset(:)         !! Offset
        real(dp), intent(in), optional :: exposure(:)       !! Exposure
        logical, intent(out), optional :: valid             !! Good prediction
        real(dp), allocatable :: mean(:)                    !! Conditional expected counts
        real(dp), allocatable :: mu(:)
        real(dp) :: var
        integer :: i
        logical :: ok
        mu=fit%predict_base(xnew,offset,exposure,ok)
        allocate(mean(size(mu)));mean=0.0_dp
        if (ok) then
            do i=1,size(mu)
                call conditional_moments(mu(i),fit%alpha,fit%p,fit%truncation,mean(i),var,ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) mean=0.0_dp
        if (present(valid)) valid=ok
    end function tgp_predict

    function tgp_variance(fit,xnew,offset,exposure,valid) result(variance)
        !! Conditional Var[Y|Y>t,X].
        class(truncated_generalized_poisson_results), intent(in) :: fit !! Fitted regression
        real(dp), intent(in) :: xnew(:,:)                    !! New covariates
        real(dp), intent(in), optional :: offset(:)         !! New offset
        real(dp), intent(in), optional :: exposure(:)       !! Exposure
        logical, intent(out), optional :: valid             !! Good prediction
        real(dp), allocatable :: variance(:)                !! Conditional variances
        real(dp), allocatable :: mu(:)
        real(dp) :: mean
        integer :: i
        logical :: ok
        mu=fit%predict_base(xnew,offset,exposure,ok)
        allocate(variance(size(mu)));variance=0.0_dp
        if (ok) then
            do i=1,size(mu)
                call conditional_moments(mu(i),fit%alpha,fit%p,fit%truncation,mean,variance(i),ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) variance=0.0_dp
        if (present(valid)) valid=ok
    end function tgp_variance

    function tgp_predict_prob(fit,xnew,counts,offset,exposure,valid) result(prob)
        !! Truncated GP conditional mass matrix.
        class(truncated_generalized_poisson_results), intent(in) :: fit !! Fitted regression
        real(dp), intent(in) :: xnew(:,:)                    !! New covariates
        integer, intent(in) :: counts(:)                    !! Nonnegative count values
        real(dp), intent(in), optional :: offset(:)         !! New offset
        real(dp), intent(in), optional :: exposure(:)       !! New exposure
        logical, intent(out), optional :: valid             !! Good prediction
        real(dp), allocatable :: prob(:,:)                  !! (nnew,number of counts)
        real(dp), allocatable :: design(:,:)
        integer :: n,k
        n=size(xnew,1);k=fit%n_exog
        allocate(prob(n,size(counts)));prob=0.0_dp
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params)) return
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k));design(:,1)=1.0_dp;design(:,2:)=xnew
        else
            design=xnew
        end if
        if (size(design,2)/=k) return
        prob=truncated_generalized_poisson_probabilities(design,fit%params,counts,fit%p, &
            fit%truncation,offset,exposure,valid)
    end function tgp_predict_prob

    subroutine make_offset(n,off,valid,offset,exposure)
        integer, intent(in) :: n                         !! Number of observations
        real(dp), allocatable, intent(out) :: off(:)     !! Combined offset
        logical, intent(out) :: valid                    !! True if valid
        real(dp), intent(in), optional :: offset(:)     !! User offset
        real(dp), intent(in), optional :: exposure(:)   !! Multiplicative exposure
        valid=.false.;allocate(off(n));off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            off=off+offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            off=off+log(exposure)
        end if
        valid=all(ieee_is_finite(off))
    end subroutine make_offset

    subroutine kernel(mu,alpha,p,y,logmass,gradient,hessian,possible)
        !! GP log mass, gradient and Hessian wrt [log(mu),raw alpha].
        real(dp), intent(in) :: mu                      !! Positive base mean
        real(dp), intent(in) :: alpha                   !! Dispersion, may be negative
        integer, intent(in) :: p                       !! GP power 1 or 2
        integer, intent(in) :: y                       !! Nonnegative count
        real(dp), intent(out) :: logmass                !! log P(Y=y)
        real(dp), intent(out), optional :: gradient(2)  !! Score [d/deta, d/dalpha]
        real(dp), intent(out), optional :: hessian(2,2) !! Second derivatives
        logical, intent(out) :: possible               !! Valid nonzero probability
        real(dp) :: u,a,b,yy,gval,da(2),db(2),d2a(2,2),d2b(2,2)
        integer :: j,hj
        possible=.false.;logmass=0.0_dp
        if (present(gradient)) gradient=0.0_dp
        if (present(hessian)) hessian=0.0_dp
        if (p==1) then
            u=alpha;gval=1.0_dp
        else
            u=alpha*mu;gval=mu
        end if
        a=1.0_dp+u
        yy=real(y,dp);b=mu+u*yy
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) return
        if (a<=0.0_dp.or.b<=0.0_dp.or.y<0) return
        logmass=log(mu)+(yy-1.0_dp)*log(b)-yy*log(a)-log_gamma(yy+1.0_dp)-b/a
        if (.not.ieee_is_finite(logmass)) return
        possible=.true.
        if (.not.present(gradient).and..not.present(hessian)) return
        da=[real(p-1,dp)*u,gval]
        db=[mu+real(p-1,dp)*u*yy,gval*yy]
        if (present(gradient)) then
            gradient=[1.0_dp,0.0_dp]+(yy-1.0_dp)*db/b-yy*da/a-db/a+(b/a**2)*da
        end if
        if (present(hessian)) then
            d2a=0.0_dp;d2b=0.0_dp
            d2a(1,1)=real((p-1)**2,dp)*u
            d2a(1,2)=real(p-1,dp)*gval;d2a(2,1)=d2a(1,2)
            d2b(1,1)=mu+real((p-1)**2,dp)*u*yy
            d2b(1,2)=real(p-1,dp)*gval*yy;d2b(2,1)=d2b(1,2)
            hessian=(yy-1.0_dp)*d2b/b-yy*d2a/a-d2b/a+(b/a**2)*d2a
            do j=1,2
                do hj=1,2
                    hessian(j,hj)=hessian(j,hj)-(yy-1.0_dp)*db(j)*db(hj)/(b*b) &
                        +yy*da(j)*da(hj)/(a*a) &
                        +(db(j)*da(hj)+da(j)*db(hj))/(a*a) &
                        -2.0_dp*b*da(j)*da(hj)/(a*a*a)
                end do
            end do
        end if
    end subroutine kernel

    subroutine lower_tail(mu,alpha,p,t,tail,cdf,valid)
        !! Probability P(Y>t), with stable special case for zero truncation.
        real(dp), intent(in) :: mu                     !! Base GP mean
        real(dp), intent(in) :: alpha                  !! GP dispersion
        integer, intent(in) :: p                      !! GP power
        integer, intent(in) :: t                      !! Left cutoff
        real(dp), intent(out) :: tail                  !! P(Y>t)
        real(dp), intent(out) :: cdf                   !! P(Y<=t)
        logical, intent(out) :: valid                  !! Normalizer is well-defined
        real(dp) :: a,z,term,lp
        integer :: j
        logical :: possible
        valid=.false.;tail=0.0_dp;cdf=0.0_dp
        a=1.0_dp+alpha*mu**(p-1)
        if (.not.ieee_is_finite(a).or.a<=0.0_dp) return
        if (t==0) then
            z=mu/a
            cdf=exp(-z)
            ! Avoid cancellation 1-exp(-z) near z=0.
            if (z<1.0e-4_dp) then
                tail=z*(1.0_dp-z*(0.5_dp-z*(1.0_dp/6.0_dp-z*(1.0_dp/24.0_dp-z/120.0_dp))))
            else
                tail=1.0_dp-cdf
            end if
        else
            do j=0,t
                call kernel(mu,alpha,p,j,lp,possible=possible)
                if (possible) then
                    term=exp(lp)
                    cdf=cdf+term
                end if
            end do
            tail=1.0_dp-cdf
        end if
        valid=ieee_is_finite(tail).and.tail>1.0e-13_dp.and.tail<=1.0_dp+1.0e-12_dp
    end subroutine lower_tail

    subroutine conditional_moments(mu,alpha,p,t,mean,variance,valid)
        !! E(Y|Y>t) and Var(Y|Y>t) from excluded low-count moments.
        real(dp), intent(in) :: mu                      !! Base GP mean
        real(dp), intent(in) :: alpha                   !! GP dispersion
        integer, intent(in) :: p                       !! GP-1 or GP-2
        integer, intent(in) :: t                       !! Left cutoff
        real(dp), intent(out) :: mean                   !! Conditional mean
        real(dp), intent(out) :: variance               !! Conditional variance
        logical, intent(out) :: valid                  !! True if valid
        real(dp) :: tail,cdf,removed1,removed2,lp,vbase,term
        integer :: j
        logical :: possible
        mean=0.0_dp;variance=0.0_dp
        call lower_tail(mu,alpha,p,t,tail,cdf,valid)
        if (.not.valid) return
        removed1=0.0_dp;removed2=0.0_dp
        do j=1,t
            call kernel(mu,alpha,p,j,lp,possible=possible)
            if (.not.possible) cycle
            term=exp(lp)
            removed1=removed1+real(j,dp)*term
            removed2=removed2+real(j,dp)**2*term
        end do
        vbase=mu*(1.0_dp+alpha*mu**(p-1))**2
        mean=(mu-removed1)/tail
        variance=(mu*mu+vbase-removed2)/tail-mean*mean
        valid=ieee_is_finite(mean).and.ieee_is_finite(variance) &
            .and.mean>real(t,dp).and.variance>=-1.0e-10_dp
        if (valid) variance=max(0.0_dp,variance)
    end subroutine conditional_moments

    subroutine evaluate(y,x,off,params,p,t,ll,score,info,valid)
        !! Conditional log likelihood, exact score and negative Hessian in [beta,alpha].
        integer, intent(in) :: y(:)                   !! Observed counts > truncation
        real(dp), intent(in) :: x(:,:)                !! Complete design matrix (n,k)
        real(dp), intent(in) :: off(:)                !! Log offsets including exposures
        real(dp), intent(in) :: params(:)             !! [beta(k),raw alpha]
        integer, intent(in) :: p                      !! GP parameterization
        integer, intent(in) :: t                      !! Truncation cutoff
        real(dp), intent(out) :: ll                   !! Conditional log-likelihood sum
        real(dp), intent(out), optional :: score(:)   !! Total gradient
        real(dp), intent(out), optional :: info(:,:)  !! Negative Hessian
        logical, intent(out) :: valid                 !! True when finite and admissible
        real(dp) :: eta,mu,alpha,lp,term,tail,cdf,low_cdf,low_tail, &
            gy(2),hy(2,2),gj(2),hj(2,2),clow(2),hlow(2,2), &
            ii(2,2),gi(2),pj
        integer :: n,k,i,j,a,b
        logical :: possible,need_score,need_hessian
        valid=.false.;ll=0.0_dp
        if (present(score)) score=0.0_dp
        if (present(info)) info=0.0_dp
        n=size(y);k=size(x,2)
        if (n<1.or.k<1.or.size(x,1)/=n.or.size(off)/=n.or.size(params)/=k+1) return
        if (p/=1.and.p/=2.or.t<0.or.t>1000.or.any(y<=t)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(off))) return
        if (.not.all(ieee_is_finite(params))) return
        if (present(score)) then
            if (size(score)/=k+1) return
        end if
        if (present(info)) then
            if (size(info,1)/=k+1.or.size(info,2)/=k+1) return
        end if
        alpha=params(k+1)
        need_score=present(score).or.present(info)
        need_hessian=present(info)
        do i=1,n
            eta=dot_product(x(i,:),params(:k))+off(i)
            if (.not.ieee_is_finite(eta).or.abs(eta)>max_eta) return
            mu=exp(eta)
            call lower_tail(mu,alpha,p,t,tail,cdf,possible)
            if (.not.possible) return
            if (need_hessian) then
                call kernel(mu,alpha,p,y(i),lp,gy,hy,possible)
            else if (need_score) then
                call kernel(mu,alpha,p,y(i),lp,gradient=gy,possible=possible)
            else
                call kernel(mu,alpha,p,y(i),lp,possible=possible)
            end if
            if (.not.possible) return
            ll=ll+lp-log(tail)
            if (.not.need_score) cycle
            clow=0.0_dp;hlow=0.0_dp
            do j=0,t
                if (need_hessian) then
                    call kernel(mu,alpha,p,j,term,gj,hj,possible)
                else
                    call kernel(mu,alpha,p,j,term,gradient=gj,possible=possible)
                end if
                if (.not.possible) cycle
                pj=exp(term)
                clow=clow+pj*gj
                if (need_hessian) then
                    do a=1,2
                        do b=1,2
                            hlow(a,b)=hlow(a,b)+pj*(hj(a,b)+gj(a)*gj(b))
                        end do
                    end do
                end if
            end do
            gi=gy+clow/tail
            if (present(score)) then
                score(:k)=score(:k)+gi(1)*x(i,:)
                score(k+1)=score(k+1)+gi(2)
            end if
            if (need_hessian) then
                ii=-hy-hlow/tail
                do a=1,2
                    do b=1,2
                        ii(a,b)=ii(a,b)-clow(a)*clow(b)/(tail*tail)
                    end do
                end do
                do a=1,k
                    info(a,:k)=info(a,:k)+ii(1,1)*x(i,a)*x(i,:)
                    info(a,k+1)=info(a,k+1)+ii(1,2)*x(i,a)
                    info(k+1,a)=info(k+1,a)+ii(2,1)*x(i,a)
                end do
                info(k+1,k+1)=info(k+1,k+1)+ii(2,2)
            end if
        end do
        if (.not.ieee_is_finite(ll)) return
        if (present(score)) then
            if (.not.all(ieee_is_finite(score))) return
        end if
        if (present(info)) then
            if (.not.all(ieee_is_finite(info))) return
            info=0.5_dp*(info+transpose(info))
        end if
        valid=.true.
    end subroutine evaluate

    subroutine solve_spd(a,b,x,valid)
        !! Cholesky solve using existing portable numerical routines.
        real(dp), intent(in) :: a(:,:)                !! Positive definite square matrix
        real(dp), intent(in) :: b(:)                  !! RHS
        real(dp), intent(out) :: x(:)                 !! Solution
        logical, intent(out) :: valid                 !! True if solved
        real(dp) :: lower(size(b),size(b)),tmp(size(b))
        integer :: m,j,status
        m=size(b);x=0.0_dp;valid=.false.
        if (size(a,1)/=m.or.size(a,2)/=m.or.size(x)/=m) return
        call cholesky_lower(a,lower,status)
        if (status/=linalg_status_success) return
        call solve_lower(lower,b,tmp,status)
        if (status/=linalg_status_success) return
        do j=m,1,-1
            x(j)=(tmp(j)-dot_product(lower(j+1:m,j),x(j+1:m)))/lower(j,j)
        end do
        valid=all(ieee_is_finite(x))
    end subroutine solve_spd

    subroutine inverse_spd(a,ainv,valid)
        !! Invert information by Cholesky solves.
        real(dp), intent(in) :: a(:,:)                !! Positive definite information
        real(dp), intent(out) :: ainv(:,:)            !! Inverse observed information
        logical, intent(out) :: valid                 !! True on success
        real(dp) :: rhs(size(a,1)),sol(size(a,1))
        integer :: m,j
        m=size(a,1);ainv=0.0_dp;valid=.false.
        if (size(a,2)/=m.or.size(ainv,1)/=m.or.size(ainv,2)/=m) return
        do j=1,m
            rhs=0.0_dp;rhs(j)=1.0_dp
            call solve_spd(a,rhs,sol,valid)
            if (.not.valid) return
            ainv(:,j)=sol
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        valid=all(ieee_is_finite(ainv))
        if (any([(ainv(j,j)<=0.0_dp,j=1,m)])) valid=.false.
    end subroutine inverse_spd
end module statsmodels_truncated_generalized_poisson
