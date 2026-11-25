! SPDX-License-Identifier: MIT
! Unconditional generalized-Poisson regression, GP-1 and GP-2.
! Independently derived from the generalized-Poisson likelihood in
! statsmodels.discrete.discrete_model.GeneralizedPoisson. No Python code copied.
module statsmodels_generalized_poisson
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, add_constant, regression_results
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: max_eta=35.0_dp
    public :: generalized_poisson_fit, generalized_poisson_results
    public :: generalized_poisson_loglike_score, generalized_poisson_information
    public :: generalized_poisson_probabilities

    type :: generalized_poisson_results
        !! Regression for integer counts with GP-1 or GP-2 conditional variance.
        real(dp), allocatable :: params(:)           !! (k+1): log-mean coefficients, dispersion alpha
        real(dp), allocatable :: bse(:)              !! Standard errors from observed information
        real(dp), allocatable :: zvalues(:)          !! Wald z statistics
        real(dp), allocatable :: pvalues(:)          !! Two-sided normal Wald p-values
        real(dp), allocatable :: cov_params(:,:)     !! Inverse observed information (k+1,k+1)
        real(dp), allocatable :: fittedvalues(:)     !! Fitted conditional means (n)
        real(dp), allocatable :: fitted_variance(:)  !! Fitted conditional count variance (n)
        real(dp), allocatable :: resid_response(:)   !! Observed counts minus means (n)
        real(dp) :: llf=0.0_dp                       !! Maximized log likelihood
        real(dp) :: aic=0.0_dp                       !! Akaike information criterion
        real(dp) :: bic=0.0_dp                       !! Schwarz information criterion
        real(dp) :: gradient_inf_norm=0.0_dp         !! Max absolute score divided by n
        integer :: p=1                              !! 1 (GP-1) or 2 (GP-2)
        integer :: nobs=0                           !! Number of observations
        integer :: n_exog=0                         !! Number of log-mean regressors
        integer :: df_model=0                       !! Number of slopes plus dispersion
        integer :: df_resid=0                       !! n - (k+1)
        integer :: iterations=0                     !! Accepted optimization steps
        integer :: status=1                         !! 0 success, 1 invalid, 2 nonconverged, 3 singular
        logical :: converged=.false.                !! First-order convergence reached
        logical :: inserted_intercept=.false.       !! Intercept inserted on fitting
        character(len=160) :: message='Not fitted'   !! Diagnostic
    contains
        procedure :: predict => gp_predict
        procedure :: variance => gp_predict_variance
        procedure :: predict_prob => gp_predict_prob
    end type generalized_poisson_results

contains

    function generalized_poisson_fit(y,x,p,offset,exposure,add_intercept,start_params,max_iter,tol) result(fit)
        !! Maximum likelihood GP-1/GP-2 regression by damped Newton steps.
        integer, intent(in) :: y(:)                      !! Counts >= 0, shape (n)
        real(dp), intent(in) :: x(:,:)                   !! Predictor matrix (n,k)
        integer, intent(in), optional :: p              !! Dispersion power 1 or 2 (default 1)
        real(dp), intent(in), optional :: offset(:)     !! Additive log-mean offset (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure (n), logged internally
        logical, intent(in), optional :: add_intercept  !! Insert a leading constant if absent
        real(dp), intent(in), optional :: start_params(:) !! Optional initial (k+1), raw alpha
        integer, intent(in), optional :: max_iter       !! Maximum Newton steps, default 180
        real(dp), intent(in), optional :: tol           !! Score/n criterion, default 5e-8
        type(generalized_poisson_results) :: fit        !! Fitted model and diagnostics
        type(regression_results) :: initial_fit
        real(dp), allocatable :: design(:,:),off(:),theta(:),candidate(:),gradient(:), &
            information(:,:),direction(:),covariance(:,:),mu(:)
        real(dp) :: ll,ll_new,lambda,tolerance,ridge,max_diagonal,derivative
        integer :: n,k,m,iter,cap,trial,regularize,j,h
        logical :: valid,accepted,ok,make_const,got_direction

        n=size(y)
        fit%nobs=n
        fit%message='Need nonnegative count responses and finite X(n,k) with n > k+1'
        if (n<4.or.size(x,1)/=n.or.size(x,2)<1) return
        if (any(y<0).or.all(y==0).or..not.all(ieee_is_finite(x))) return
        fit%p=1
        if (present(p)) fit%p=p
        fit%message='Generalized Poisson p must be 1 or 2'
        if (fit%p/=1.and.fit%p/=2) return
        call make_offset(n,off,ok,offset,exposure)
        fit%message='Offset/exposure dimensions or values are invalid'
        if (.not.ok) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) then
            design=add_constant(x)
            fit%inserted_intercept=size(design,2)>size(x,2)
        end if
        k=size(design,2)
        m=k+1
        fit%n_exog=k
        fit%df_resid=n-m
        fit%df_model=m
        fit%message='Too few observations or rank-deficient design'
        if (n<=m) return
        ! OLS supplies both a rank check and a stable log-count starting point.
        initial_fit=ols(log(real(y,dp)+0.5_dp)-off,design)
        if (initial_fit%status/=0.or.initial_fit%rank/=k) return
        do j=1,k
            if (maxval(abs(design(:,j)-design(1,j))) <= &
                1.0e-12_dp*max(1.0_dp,abs(design(1,j)))) then
                fit%df_model=m-1
                exit
            end if
        end do
        cap=180
        if (present(max_iter)) cap=max_iter
        tolerance=5.0e-8_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be finite and positive'
        if (cap<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(theta(m),gradient(m),direction(m),information(m,m),candidate(m),covariance(m,m))
        theta(:k)=initial_fit%params
        theta(m)=0.15_dp
        if (present(start_params)) then
            fit%message='start_params must be finite and length k+1'
            if (size(start_params)/=m) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=start_params
        end if
        call evaluate(y,design,theta,fit%p,off,ll,gradient,information,valid)
        fit%message='Invalid likelihood at initial parameter values'
        if (.not.valid) return
        fit%message='Generalized-Poisson Newton optimization did not converge'
        do iter=1,cap
            fit%gradient_inf_norm=maxval(abs(gradient))/real(n,dp)
            if (fit%gradient_inf_norm<=tolerance) then
                fit%converged=.true.
                exit
            end if
            max_diagonal=max(1.0_dp,maxval(abs([(information(j,j),j=1,m)])))
            got_direction=.false.
            ridge=0.0_dp
            do regularize=1,17
                block
                    real(dp) :: hess(m,m)
                    hess=information
                    do j=1,m
                        hess(j,j)=hess(j,j)+ridge
                    end do
                    call solve_spd(hess,gradient,direction,got_direction)
                end block
                if (got_direction) then
                    derivative=dot_product(gradient,direction)
                    if (ieee_is_finite(derivative).and.derivative>0.0_dp) exit
                end if
                got_direction=.false.
                if (regularize==1) then
                    ridge=1.0e-7_dp*max_diagonal
                else
                    ridge=ridge*10.0_dp
                end if
            end do
            if (.not.got_direction) then
                fit%status=3
                fit%message='Cannot calculate positive-curvature Newton step'
                return
            end if
            lambda=1.0_dp
            accepted=.false.
            do trial=1,55
                candidate=theta+lambda*direction
                call evaluate(y,design,candidate,fit%p,off,ll_new,valid=valid)
                if (valid) then
                    if (ll_new>=ll+1.0e-4_dp*lambda*derivative) then
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=0.5_dp*lambda
            end do
            if (.not.accepted) then
                if (fit%gradient_inf_norm<=max(1.0e-7_dp,10.0_dp*tolerance)) then
                    fit%converged=.true.
                    exit
                end if
                fit%status=2
                fit%message='Line search could not improve GP log likelihood'
                return
            end if
            theta=candidate
            fit%iterations=iter
            call evaluate(y,design,theta,fit%p,off,ll,gradient,information,valid)
            if (.not.valid) then
                fit%status=2
                fit%message='Likelihood became invalid after optimization step'
                return
            end if
        end do
        fit%gradient_inf_norm=maxval(abs(gradient))/real(n,dp)
        if (.not.fit%converged) fit%converged=fit%gradient_inf_norm<=tolerance
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        call inverse_spd(information,covariance,valid)
        if (.not.valid) then
            fit%status=3
            fit%message='MLE observed information is not positive definite'
            return
        end if
        fit%params=theta
        fit%cov_params=covariance
        allocate(fit%bse(m),fit%zvalues(m),fit%pvalues(m))
        do h=1,m
            fit%bse(h)=sqrt(covariance(h,h))
        end do
        fit%zvalues=theta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        mu=exp(matmul(design,theta(:k))+off)
        fit%fittedvalues=mu
        fit%fitted_variance=mu*(1.0_dp+theta(m)*mu**(fit%p-1))**2
        fit%resid_response=real(y,dp)-mu
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        fit%status=0
        fit%message='Converged'
    end function generalized_poisson_fit

    subroutine generalized_poisson_loglike_score(y,x,params,llf,score,valid,p,offset,exposure)
        !! Analytic likelihood and derivatives wrt raw beta and alpha.
        integer, intent(in) :: y(:)                    !! Observed counts (n)
        real(dp), intent(in) :: x(:,:)                 !! Complete design (n,k)
        real(dp), intent(in) :: params(:)              !! (k+1) beta and raw alpha
        real(dp), intent(out) :: llf                    !! Sum of log mass
        real(dp), allocatable, intent(out) :: score(:)  !! Gradient of log likelihood (k+1)
        logical, intent(out) :: valid                  !! True when evaluated successfully
        integer, intent(in), optional :: p            !! GP power 1 or 2
        real(dp), intent(in), optional :: offset(:)   !! Log-mean offsets
        real(dp), intent(in), optional :: exposure(:) !! Positive exposure values
        real(dp), allocatable :: off(:)
        integer :: power
        logical :: ok
        llf=0.0_dp
        valid=.false.
        power=1
        if (present(p)) power=p
        if (power/=1.and.power/=2) return
        if (size(x,1)/=size(y).or.size(params)/=size(x,2)+1) return
        call make_offset(size(y),off,ok,offset,exposure)
        if (.not.ok) return
        allocate(score(size(params)))
        call evaluate(y,x,params,power,off,llf,score,valid=valid)
    end subroutine generalized_poisson_loglike_score

    subroutine generalized_poisson_information(y,x,params,info,valid,p,offset,exposure)
        !! Exact observed negative Hessian, not expected Fisher information.
        integer, intent(in) :: y(:)                    !! Nonnegative observed counts (n)
        real(dp), intent(in) :: x(:,:)                 !! Complete design (n,k)
        real(dp), intent(in) :: params(:)              !! (k+1) beta and alpha
        real(dp), allocatable, intent(out) :: info(:,:) !! Negative Hessian (k+1,k+1)
        logical, intent(out) :: valid                  !! True when evaluated successfully
        integer, intent(in), optional :: p            !! GP power 1 or 2
        real(dp), intent(in), optional :: offset(:)   !! Additive log-mean offsets
        real(dp), intent(in), optional :: exposure(:) !! Exposure values
        real(dp), allocatable :: off(:)
        real(dp) :: unused_ll
        integer :: power
        logical :: ok
        valid=.false.
        power=1
        if (present(p)) power=p
        if (power/=1.and.power/=2) return
        if (size(x,1)/=size(y).or.size(params)/=size(x,2)+1) return
        call make_offset(size(y),off,ok,offset,exposure)
        if (.not.ok) return
        allocate(info(size(params),size(params)))
        call evaluate(y,x,params,power,off,unused_ll,info=info,valid=valid)
    end subroutine generalized_poisson_information

    function generalized_poisson_probabilities(x,params,counts,p,offset,exposure,valid) result(prob)
        !! Mass function for requested nonnegative integer counts at each design row.
        real(dp), intent(in) :: x(:,:)                !! Design (n,k)
        real(dp), intent(in) :: params(:)             !! Coefficients and raw alpha (k+1)
        integer, intent(in) :: counts(:)              !! Requested counts (m)
        integer, intent(in), optional :: p            !! GP power 1 or 2
        real(dp), intent(in), optional :: offset(:)   !! Additive log-mean offsets
        real(dp), intent(in), optional :: exposure(:) !! Exposure values
        logical, intent(out), optional :: valid       !! True if input valid
        real(dp), allocatable :: prob(:,:)            !! Probabilities (n,m)
        real(dp), allocatable :: off(:),eta(:)
        real(dp) :: mu,alpha,q,a,b,yy,logp
        integer :: n,j,i,power
        logical :: ok
        n=size(x,1)
        allocate(prob(n,size(counts)))
        prob=0.0_dp
        if (present(valid)) valid=.false.
        power=1
        if (present(p)) power=p
        if (power/=1.and.power/=2.or.n<1.or.size(counts)<1) return
        if (size(params)/=size(x,2)+1.or..not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(params))) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        alpha=params(size(params))
        eta=matmul(x,params(:size(params)-1))+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(abs(eta)>max_eta)) return
        q=real(power-1,dp)
        do i=1,n
            mu=exp(eta(i))
            a=1.0_dp+alpha*mu**q
            if (a<=0.0_dp.or..not.ieee_is_finite(a)) return
            do j=1,size(counts)
                if (counts(j)<0) cycle
                yy=real(counts(j),dp)
                b=mu+(a-1.0_dp)*yy
                if (b<=0.0_dp) cycle ! Impossible outside finite support for negative alpha.
                logp=log(mu)+(yy-1.0_dp)*log(b)-yy*log(a)-log_gamma(yy+1.0_dp)-b/a
                if (.not.ieee_is_finite(logp)) return
                prob(i,j)=exp(logp)
            end do
        end do
        if (present(valid)) valid=.true.
    end function generalized_poisson_probabilities

    function gp_predict(fit,xnew,offset,exposure,valid) result(mu)
        !! Predicted conditional mean, not the linear predictor.
        class(generalized_poisson_results), intent(in) :: fit !! Successful fit
        real(dp), intent(in) :: xnew(:,:)             !! New design (nnew,k) or k-1 if intercept inserted
        real(dp), intent(in), optional :: offset(:)   !! Log-mean offsets for new rows
        real(dp), intent(in), optional :: exposure(:) !! Positive exposure for new rows
        logical, intent(out), optional :: valid       !! Prediction is valid
        real(dp), allocatable :: mu(:)                !! Conditional means (nnew)
        real(dp), allocatable :: design(:,:),off(:),eta(:)
        integer :: n,k
        logical :: ok
        n=size(xnew,1)
        allocate(mu(n))
        mu=0.0_dp
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params)) return
        k=fit%n_exog
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k))
            design(:,1)=1.0_dp
            design(:,2:)=xnew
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
        if (any(1.0_dp+fit%params(k+1)*mu**(fit%p-1)<=0.0_dp)) then
            mu=0.0_dp
            return
        end if
        if (present(valid)) valid=.true.
    end function gp_predict

    function gp_predict_variance(fit,xnew,offset,exposure,valid) result(v)
        !! Conditional count variance mu*(1+alpha*mu**(p-1))**2.
        class(generalized_poisson_results), intent(in) :: fit !! Successful fit
        real(dp), intent(in) :: xnew(:,:)             !! New design
        real(dp), intent(in), optional :: offset(:)   !! Additive log-mean offsets
        real(dp), intent(in), optional :: exposure(:) !! Positive exposure
        logical, intent(out), optional :: valid       !! Prediction is valid
        real(dp), allocatable :: v(:)                 !! Variance by new observation
        real(dp), allocatable :: mu(:)
        logical :: ok
        mu=fit%predict(xnew,offset,exposure,ok)
        v=0.0_dp*mu
        if (ok) v=mu*(1.0_dp+fit%params(size(fit%params))*mu**(fit%p-1))**2
        if (present(valid)) valid=ok
    end function gp_predict_variance

    function gp_predict_prob(fit,xnew,counts,offset,exposure,valid) result(prob)
        !! Compute GP mass matrix at new rows and requested counts.
        class(generalized_poisson_results), intent(in) :: fit !! Successful fit
        real(dp), intent(in) :: xnew(:,:)             !! New design, with or without inserted intercept
        integer, intent(in) :: counts(:)              !! Requested count values
        real(dp), intent(in), optional :: offset(:)   !! Log-mean offsets
        real(dp), intent(in), optional :: exposure(:) !! Positive exposure
        logical, intent(out), optional :: valid       !! Prediction is valid
        real(dp), allocatable :: prob(:,:)            !! (nnew,size(counts))
        real(dp), allocatable :: design(:,:)
        integer :: n,k
        n=size(xnew,1)
        allocate(prob(n,size(counts)))
        prob=0.0_dp
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params)) return
        k=fit%n_exog
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k))
            design(:,1)=1.0_dp
            design(:,2:)=xnew
        else
            design=xnew
        end if
        if (size(design,2)/=k) return
        prob=generalized_poisson_probabilities(design,fit%params,counts,fit%p,offset,exposure,valid)
    end function gp_predict_prob

    subroutine make_offset(n,off,valid,offset,exposure)
        integer, intent(in) :: n                      !! Number of observations
        real(dp), allocatable, intent(out) :: off(:)  !! Combined log offset
        logical, intent(out) :: valid                 !! True for n finite offsets
        real(dp), intent(in), optional :: offset(:)  !! User offset
        real(dp), intent(in), optional :: exposure(:)!! User exposure
        valid=.false.
        allocate(off(n))
        off=0.0_dp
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

    subroutine evaluate(y,x,theta,p,off,ll,score,info,valid)
        !! Analytic GP likelihood, gradient, observed information in raw alpha scale.
        integer, intent(in) :: y(:)                   !! Nonnegative counts (n)
        real(dp), intent(in) :: x(:,:)                !! Full design matrix (n,k)
        real(dp), intent(in) :: theta(:)              !! Regression coefficients then dispersion alpha
        integer, intent(in) :: p                      !! 1 or 2
        real(dp), intent(in) :: off(:)                !! Combined log offset
        real(dp), intent(out) :: ll                   !! Log-likelihood sum
        real(dp), intent(out), optional :: score(:)   !! Analytic derivative (k+1)
        real(dp), intent(out), optional :: info(:,:)  !! Observed negative Hessian (k+1,k+1)
        logical, intent(out) :: valid                 !! Finite and admissible parameters
        real(dp) :: alpha,q,eta,mu,u,a,b,yy,gval,da(2),db(2), &
            d2a(2,2),d2b(2,2),g(2),h(2,2),term
        integer :: n,k,i,j,hj
        valid=.false.
        ll=0.0_dp
        if (present(score)) score=0.0_dp
        if (present(info)) info=0.0_dp
        n=size(y)
        k=size(x,2)
        if (n<1.or.size(x,1)/=n.or.size(theta)/=k+1.or.size(off)/=n) return
        if (p/=1.and.p/=2) return
        if (any(y<0).or..not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(theta))) return
        if (.not.all(ieee_is_finite(off))) return
        if (present(score)) then
            if (size(score)/=k+1) return
        end if
        if (present(info)) then
            if (size(info,1)/=k+1.or.size(info,2)/=k+1) return
        end if
        alpha=theta(k+1)
        q=real(p-1,dp)
        do i=1,n
            eta=dot_product(x(i,:),theta(:k))+off(i)
            if (.not.ieee_is_finite(eta).or.abs(eta)>max_eta) return
            mu=exp(eta)
            if (p==1) then
                u=alpha
                gval=1.0_dp
            else
                u=alpha*mu
                gval=mu
            end if
            a=1.0_dp+u
            yy=real(y(i),dp)
            b=mu+u*yy
            if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) return
            if (a<=0.0_dp.or.b<=0.0_dp) return
            term=eta+(yy-1.0_dp)*log(b)-yy*log(a)-log_gamma(yy+1.0_dp)-b/a
            if (.not.ieee_is_finite(term)) return
            ll=ll+term
            if (.not.present(score).and..not.present(info)) cycle
            da=[q*u,gval]
            db=[mu+q*u*yy,gval*yy]
            g=0.0_dp
            g(1)=1.0_dp
            g=g+(yy-1.0_dp)*db/b-yy*da/a-db/a+(b/a**2)*da
            if (present(score)) then
                score(:k)=score(:k)+g(1)*x(i,:)
                score(k+1)=score(k+1)+g(2)
            end if
            if (present(info)) then
                d2a=0.0_dp
                d2b=0.0_dp
                d2a(1,1)=q*q*u
                d2a(1,2)=q*gval
                d2a(2,1)=d2a(1,2)
                d2b(1,1)=mu+q*q*u*yy
                d2b(1,2)=q*gval*yy
                d2b(2,1)=d2b(1,2)
                h=(yy-1.0_dp)*d2b/b-yy*d2a/a-d2b/a+(b/a**2)*d2a
                do j=1,2
                    do hj=1,2
                        h(j,hj)=h(j,hj)-(yy-1.0_dp)*db(j)*db(hj)/(b*b) &
                            + yy*da(j)*da(hj)/(a*a) &
                            + (db(j)*da(hj)+da(j)*db(hj))/(a*a) &
                            -2.0_dp*b*da(j)*da(hj)/(a*a*a)
                    end do
                end do
                do j=1,k
                    info(j,:k)=info(j,:k)-h(1,1)*x(i,j)*x(i,:)
                    info(j,k+1)=info(j,k+1)-h(1,2)*x(i,j)
                    info(k+1,j)=info(k+1,j)-h(2,1)*x(i,j)
                end do
                info(k+1,k+1)=info(k+1,k+1)-h(2,2)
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
        !! Cholesky solve with no external BLAS/LAPACK requirement.
        real(dp), intent(in) :: a(:,:)                 !! Positive-definite symmetric matrix (m,m)
        real(dp), intent(in) :: b(:)                   !! Right-hand side (m)
        real(dp), intent(out) :: x(:)                  !! Solution (m)
        logical, intent(out) :: valid                  !! True when SPD solution exists
        real(dp) :: lower(size(b),size(b)),tmp(size(b))
        integer :: m,j,status
        m=size(b)
        x=0.0_dp
        valid=.false.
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

    subroutine inverse_spd(a,inv,valid)
        !! Invert observed information via Cholesky solves.
        real(dp), intent(in) :: a(:,:)                !! Observed SPD information (m,m)
        real(dp), intent(out) :: inv(:,:)             !! Inverse matrix (m,m)
        logical, intent(out) :: valid                 !! True for finite positive-definite inverse
        real(dp) :: rhs(size(a,1)),sol(size(a,1))
        integer :: m,j
        m=size(a,1)
        inv=0.0_dp
        valid=.false.
        if (size(a,2)/=m.or.size(inv,1)/=m.or.size(inv,2)/=m) return
        do j=1,m
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_spd(a,rhs,sol,valid)
            if (.not.valid) return
            inv(:,j)=sol
        end do
        inv=0.5_dp*(inv+transpose(inv))
        valid=all(ieee_is_finite(inv))
        if (any([(inv(j,j)<=0.0_dp,j=1,m)])) valid=.false.
    end subroutine inverse_spd
end module statsmodels_generalized_poisson
