! SPDX-License-Identifier: MIT
! Probit and NB2 count regression, inspired by statsmodels.discrete.
! Independent maximum-likelihood implementation; no statsmodels code copied.
module statsmodels_discrete
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only: add_constant, ols, regression_results
    use statsmodels_glm, only: glm_poisson, glm_results
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_binary_margins, only: binary_marginal_effects, binary_marginal_effects_results, link_derivatives, &
        count_mean_marginal_effects
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt2 = 1.4142135623730950488016887242097_dp
    public :: probit_fit, negative_binomial_fit, discrete_results
    public :: probit_fit_regularized, probit_loglike_score_info

    type :: discrete_results
        type(conditional_enet_result) :: regularization !! Optional penalized fit and refit details
        real(dp), allocatable :: exog(:,:)       !! Training design
        !! Discrete-model maximum likelihood estimates; NB2 params ends with alpha.
        real(dp), allocatable :: params(:)       !! Probit: k beta; NB2: k beta and alpha
        real(dp), allocatable :: bse(:)          !! observed-information standard errors
        real(dp), allocatable :: cov_params(:,:) !! observed information inverse
        real(dp), allocatable :: zvalues(:)      !! coefficient / standard error
        real(dp), allocatable :: pvalues(:)      !! two-sided normal p-values
        real(dp), allocatable :: fittedvalues(:) !! response probability or count mean
        real(dp), allocatable :: resid_response(:) !! observed minus fitted response
        real(dp) :: alpha = 0.0_dp              !! NB2 dispersion; zero for Probit
        real(dp) :: llf = 0.0_dp                !! maximized log likelihood
        real(dp) :: aic = 0.0_dp                !! Akaike information criterion
        real(dp) :: bic = 0.0_dp                !! Bayesian information criterion
        real(dp) :: gradient_inf_norm = 0.0_dp !! infinity norm of optimizer score
        integer :: nobs = 0                    !! number of observations
        integer :: df_resid = 0                !! nobs minus number of regressors
        integer :: iterations = 0              !! BFGS iterations
        integer :: status = 1                  !! 0 only on successful fit and covariance
        logical :: converged = .false.         !! optimizer termination successful
        logical :: inserted_intercept = .false. !! an intercept was added
        character(len=20) :: model = ''         !! probit or negative_binomial
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: get_margeff => probit_marginal_effects
        procedure :: predict => discrete_predict
        procedure :: variance => discrete_variance
    end type discrete_results

contains

    function probit_marginal_effects(self,x,at,method,dummy,count,atexog,alpha) result(res)
        class(discrete_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:)
        character(len=*), intent(in), optional :: at
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: dummy
        logical, intent(in), optional :: count
        real(dp), intent(in), optional :: atexog(:,:)
        real(dp), intent(in), optional :: alpha
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: design(:,:)
        if (self%model=='negative_binomial') then
            res%message='Need a successful NB2 fit and reference design'
            if (self%status/=0.or..not.allocated(self%params)) return
            if (present(x)) then
                design=x
            else if (allocated(self%exog)) then
                design=self%exog
            else
                return
            end if
            res=count_mean_marginal_effects(self%params,design,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,n_exog=size(self%params)-1)
            return
        end if
        res%message='Need a successful binary probit fit'
        if (self%model/='probit'.or..not.allocated(self%params)) return
        if (self%status/=0.and..not.(self%status==4.and.self%regularization%converged)) return
        res%message='Supply a reference design or fit a model with a stored design'
        if (present(x)) then
            res=binary_marginal_effects(self%params,x,'probit',self%cov_params, &
                self%inserted_intercept,at,method,dummy,count,atexog,alpha)
        else if (allocated(self%exog)) then
            res=binary_marginal_effects(self%params,self%exog,'probit',self%cov_params, &
                self%inserted_intercept,at,method,dummy,count,atexog,alpha)
        end if
    end function probit_marginal_effects


    function probit_fit(y, x, add_intercept, max_iter, tol) result(fit)
        !! Binary Probit MLE: Pr(Y=1|X) = Phi(X beta).
        real(dp), intent(in) :: y(:)                 !! binary responses, length n
        real(dp), intent(in) :: x(:,:)              !! design matrix, shape (n,k)
        logical, intent(in), optional :: add_intercept !! add a column of ones, default false
        integer, intent(in), optional :: max_iter   !! BFGS iterations, default 300
        real(dp), intent(in), optional :: tol       !! score convergence tolerance, default 1e-7
        type(discrete_results) :: fit               !! fitted model and inference
        call fit_discrete(y,x,'probit',fit,add_intercept,max_iter,tol)
    end function probit_fit

    function probit_fit_regularized(y,x,alpha,l1_wt,alpha_vector,add_intercept, &
        start_params,refit,max_iter,max_cd_iter,tol) result(fit)
        !! Minimize -loglike/n + sum(alpha_i*(l1_wt*abs(beta_i)+(1-l1_wt)*beta_i**2/2)).
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_cd_iter
        real(dp), intent(in), optional :: tol
        type(discrete_results) :: fit
        real(dp), allocatable :: design(:,:)
        real(dp) :: nan
        integer :: n,k,h,j,active

        n=size(y)
        fit%nobs=n
        fit%model='probit'
        fit%message='Need finite X(n,k), n>=2, and both binary outcomes'
        if (n<2.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        if (any(y/=0.0_dp.and.y/=1.0_dp).or.all(y==0.0_dp).or.all(y==1.0_dp)) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2)
        fit%inserted_intercept=k>size(x,2)
        fit%regularization=fit_conditional_enet(callback,k,n,alpha,l1_wt,alpha_vector, &
            start_params,refit,max_iter,max_cd_iter,tol,keep_l1_free=.true.)
        fit%status=fit%regularization%status
        fit%message=fit%regularization%message
        fit%converged=fit%regularization%converged
        fit%iterations=fit%regularization%iterations
        if (.not.allocated(fit%regularization%params)) return
        fit%params=fit%regularization%params
        fit%exog=design
        fit%llf=fit%regularization%llf
        fit%gradient_inf_norm=fit%regularization%score_norm
        fit%fittedvalues=0.5_dp*erfc(-matmul(design,fit%params)/sqrt2)
        fit%resid_response=y-fit%fittedvalues
        active=size(fit%regularization%selected)
        fit%df_resid=n-active
        ! Descriptive active-parameter criteria, not effective degrees of freedom.
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(active,dp)
        fit%bic=-2.0_dp*fit%llf+log(real(n,dp))*real(active,dp)
        if (.not.fit%regularization%refitted) return
        fit%cov_params=fit%regularization%cov_params
        allocate(fit%bse(k),fit%zvalues(k),fit%pvalues(k))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        fit%bse=0.0_dp
        fit%zvalues=nan
        fit%pvalues=nan
        do h=1,active
            j=fit%regularization%selected(h)
            fit%bse(j)=sqrt(max(0.0_dp,fit%cov_params(j,j)))
            if (fit%bse(j)>0.0_dp) then
                fit%zvalues(j)=fit%params(j)/fit%bse(j)
                fit%pvalues(j)=erfc(abs(fit%zvalues(j))/sqrt2)
            end if
        end do
    contains
        subroutine callback(beta,ll,score,info,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: score(:)
            real(dp), intent(out) :: info(:,:)
            logical, intent(out) :: ok
            call probit_loglike_score_info(y,design,beta,ll,score,info,ok)
        end subroutine callback
    end function probit_fit_regularized

    subroutine probit_loglike_score_info(y,x,beta,ll,score,info,valid)
        !! Total log likelihood, score and optional observed (negative) Hessian.
        !! Explicit design includes any intercept; output dimensions must match beta.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(out) :: ll
        real(dp), intent(out) :: score(:)
        real(dp), intent(out), optional :: info(:,:)
        logical, intent(out) :: valid
        real(dp) :: eta, sign_y, value, deriv, curvature
        integer :: i,j,k,n
        n=size(y)
        k=size(beta)
        ll=0.0_dp
        score=0.0_dp
        if (present(info)) info=0.0_dp
        valid=.false.
        if (n<1.or.k<1.or.size(x,1)/=n.or.size(x,2)/=k.or.size(score)/=k) return
        if (present(info)) then
            if (size(info,1)/=k.or.size(info,2)/=k) return
        end if
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(beta))) return
        if (any(y/=0.0_dp.and.y/=1.0_dp)) return
        do i=1,n
            sign_y=2.0_dp*y(i)-1.0_dp
            eta=sign_y*dot_product(x(i,:),beta)
            if (.not.ieee_is_finite(eta)) return
            if (abs(eta)>1.0e6_dp) return
            call link_derivatives(eta,'probit',.true.,value,deriv,curvature)
            ll=ll+value
            score=score+(sign_y*deriv)*x(i,:)
            if (present(info)) then
                do j=1,k
                    info(j:,j)=info(j:,j)-(curvature*x(i,j))*x(i,j:)
                end do
            end if
        end do
        if (present(info)) then
            do j=1,k
                info(j,j+1:)=info(j+1:,j)
            end do
            if (.not.all(ieee_is_finite(info))) return
        end if
        valid=ieee_is_finite(ll).and.all(ieee_is_finite(score))
    end subroutine probit_loglike_score_info

    function negative_binomial_fit(y, x, add_intercept, max_iter, tol) result(fit)
        !! NB2 log-link MLE, Var(Y|X)=mu+alpha*mu**2, alpha estimated.
        real(dp), intent(in) :: y(:)                 !! nonnegative integer counts, n
        real(dp), intent(in) :: x(:,:)              !! predictor matrix (n,k)
        logical, intent(in), optional :: add_intercept !! add a constant, default false
        integer, intent(in), optional :: max_iter   !! BFGS iterations, default 300
        real(dp), intent(in), optional :: tol       !! score tolerance, default 1e-7
        type(discrete_results) :: fit               !! estimated beta, alpha, inference
        call fit_discrete(y,x,'negative_binomial',fit,add_intercept,max_iter,tol)
    end function negative_binomial_fit

    subroutine fit_discrete(y,x,model,fit,add_intercept,max_iter,tol)
        real(dp), intent(in) :: y(:)                  !! outcomes, n
        real(dp), intent(in) :: x(:,:)                !! predictors, (n,k)
        character(len=*), intent(in) :: model        !! probit or negative_binomial
        type(discrete_results), intent(out) :: fit   !! estimated results
        logical, intent(in), optional :: add_intercept !! append constant when missing
        integer, intent(in), optional :: max_iter    !! iteration limit
        real(dp), intent(in), optional :: tol        !! gradient tolerance
        real(dp), allocatable :: design(:,:), theta(:), covariance(:,:), trial_beta(:), prediction(:)
        real(dp) :: tolerance, nscale, alpha_mom, mean_y
        integer :: n, k, m, maxit, info, j
        logical :: add_it, success
        type(regression_results) :: initial_regression
        type(glm_results) :: initial_poisson
        n=size(y)
        fit%nobs=n
        fit%model=model
        if (n < 4 .or. size(x,1) /= n .or. size(x,2) < 1) then
            fit%message='Need y(n), X(n,k), n>=4 and k>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            fit%message='Nonfinite response or predictor'
            return
        end if
        if (model == 'probit') then
            if (any(y /= 0.0_dp .and. y /= 1.0_dp) .or. all(y==0.0_dp) .or. all(y==1.0_dp)) then
                fit%message='Probit requires both zero and one observations'
                return
            end if
        else
            if (any(y < 0.0_dp) .or. any(y /= anint(y)) .or. all(y == 0.0_dp)) then
                fit%message='NB2 requires nonnegative integer counts with some positive values'
                return
            end if
        end if
        add_it=.false.
        if (present(add_intercept)) add_it=add_intercept
        design=x
        if (add_it) then
            design=add_constant(x)
            fit%inserted_intercept=(size(design,2)>size(x,2))
        end if
        k=size(design,2)
        if (k>=n) then
            fit%message='More observations than predictors are required'
            return
        end if
        initial_regression=ols(y,design)
        if (initial_regression%status/=0 .or. initial_regression%rank /= k) then
            fit%message='Design matrix is rank deficient'
            return
        end if
        m=k
        if (model=='negative_binomial') m=k+1
        maxit=300
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            fit%message='max_iter and tol must be positive'
            return
        end if
        allocate(theta(m),covariance(m,m))
        theta=0.0_dp
        if (model=='negative_binomial') then
            mean_y=sum(y)/real(n,dp)
            nscale=sum((y-mean_y)**2)/real(n,dp)
            alpha_mom=max(0.05_dp,min(3.0_dp,(nscale-mean_y)/max(1.0e-10_dp,mean_y**2)))
            theta(m)=log(alpha_mom)
            initial_poisson=glm_poisson(y,design)
            if (initial_poisson%status == 0) theta(1:k)=initial_poisson%params
        end if
        call optimize_bfgs(y,design,model,theta,maxit,tolerance,fit%iterations,fit%gradient_inf_norm,success)
        if (.not. success) then
            fit%message='Maximum likelihood optimizer did not converge'
            return
        end if
        fit%converged=.true.
        call observed_covariance(y,design,model,theta,covariance,info)
        if (info /= linalg_status_success) then
            fit%message='Observed information is singular or not positive definite'
            fit%converged=.false.
            return
        end if
        fit%params=theta
        if (model=='negative_binomial') then
            fit%alpha=exp(theta(m))
            fit%params(m)=fit%alpha
            covariance(m,:)=covariance(m,:)*fit%alpha
            covariance(:,m)=covariance(:,m)*fit%alpha
        end if
        fit%cov_params=covariance
        allocate(fit%bse(m),fit%zvalues(m),fit%pvalues(m),fit%fittedvalues(n),fit%resid_response(n))
        do j=1,m
            if (.not. ieee_is_finite(covariance(j,j)) .or. covariance(j,j)<=0.0_dp) then
                fit%message='Nonpositive covariance diagonal'
                fit%converged=.false.
                return
            end if
            fit%bse(j)=sqrt(covariance(j,j))
        end do
        fit%zvalues=fit%params/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        if (model=='probit') then
            fit%fittedvalues=0.5_dp*erfc(-matmul(design,theta)/sqrt2)
        else
            fit%fittedvalues=exp(matmul(design,theta(1:k)))
        end if
        fit%resid_response=y-fit%fittedvalues
        call loglike_gradient(y,design,model,theta,fit%llf,trial_beta,success)
        if (.not. success) then
            fit%message='Nonfinite likelihood at fitted coefficients'
            fit%converged=.false.
            return
        end if
        fit%df_resid=n-k
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*fit%llf+log(real(n,dp))*real(m,dp)
        fit%exog=design
        fit%status=0
        fit%message='OK'
    end subroutine fit_discrete

    subroutine loglike_gradient(y,x,model,theta,ll,score,valid)
        !! Compute log likelihood and its analytic score for the internal coordinates.
        !! NB2 internal last coordinate is log(alpha); other coordinates are beta.
        real(dp), intent(in) :: y(:)                  !! outcomes, n
        real(dp), intent(in) :: x(:,:)                !! predictors, n by k
        character(len=*), intent(in) :: model        !! model name
        real(dp), intent(in) :: theta(:)              !! beta [and log alpha]
        real(dp), intent(out) :: ll                   !! log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! score w.r.t. theta
        logical, intent(out) :: valid                 !! finite and within safe numeric domain
        real(dp), allocatable :: eta(:)
        real(dp) :: multiplier, mu, a, r, z, reciprocal_sum
        integer :: n,k,i,j,iy
        n=size(y)
        k=size(x,2)
        allocate(score(size(theta)))
        score=0.0_dp
        ll=0.0_dp
        valid=.false.
        eta=matmul(x,theta(1:k))
        if (.not. all(ieee_is_finite(eta))) return
        if (model=='probit') then
            call probit_loglike_score_info(y,x,theta,ll,score,valid=valid)
            return
        else
            if (theta(k+1)<-9.0_dp .or. theta(k+1)>4.0_dp .or. any(abs(eta)>30.0_dp)) return
            a=exp(theta(k+1))
            r=1.0_dp/a
            do i=1,n
                mu=exp(eta(i))
                z=a*mu
                iy=int(y(i))
                ll=ll+log_gamma(y(i)+r)-log_gamma(r)-log_gamma(y(i)+1.0_dp) &
                    +y(i)*(log(a)+eta(i))-(y(i)+r)*log(1.0_dp+z)
                multiplier=(y(i)-mu)/(1.0_dp+z)
                score(1:k)=score(1:k)+multiplier*x(i,:)
                reciprocal_sum=0.0_dp
                do j=0,iy-1
                    reciprocal_sum=reciprocal_sum+1.0_dp/(r+real(j,dp))
                end do
                score(k+1)=score(k+1)+r*(log(1.0_dp+z)-reciprocal_sum+(y(i)-mu)/(r+mu))
            end do
        end if
        valid=ieee_is_finite(ll) .and. all(ieee_is_finite(score))
    end subroutine loglike_gradient

    subroutine optimize_bfgs(y,x,model,theta,maxit,tolerance,iterations,gradnorm,success)
        !! Damped BFGS minimization of minus log likelihood, deterministic start.
        real(dp), intent(in) :: y(:)                 !! observations
        real(dp), intent(in) :: x(:,:)               !! design matrix
        character(len=*), intent(in) :: model       !! model family
        real(dp), intent(inout) :: theta(:)          !! initial guess -> optimized values
        integer, intent(in) :: maxit                 !! iteration limit
        real(dp), intent(in) :: tolerance            !! gradient infinity norm target
        integer, intent(out) :: iterations           !! accepted iterations
        real(dp), intent(out) :: gradnorm            !! final infinity norm of score
        logical, intent(out) :: success              !! true only if converged
        real(dp), allocatable :: hinv(:,:), direction(:), g(:), gnew(:), trial(:), &
            score(:), score_new(:), stepvec(:), delta(:), tmp(:,:), unit(:,:)
        real(dp) :: ll, trial_ll, step, derivative, ys, rho, scale
        integer :: m, it, j, trial_index
        logical :: valid, trial_valid, accepted
        m=size(theta)
        allocate(hinv(m,m),unit(m,m))
        unit=0.0_dp
        do j=1,m
            unit(j,j)=1.0_dp
        end do
        hinv=unit
        success=.false.
        iterations=0
        call loglike_gradient(y,x,model,theta,ll,score,valid)
        if (.not. valid) then
            gradnorm=huge(1.0_dp)
            return
        end if
        g=-score
        do it=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tolerance) then
                success=.true.
                return
            end if
            direction=-matmul(hinv,g)
            derivative=dot_product(g,direction)
            if (derivative>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                hinv=unit
                direction=-g
                derivative=-dot_product(g,g)
            end if
            step=1.0_dp
            accepted=.false.
            do trial_index=1,55
                trial=theta+step*direction
                call loglike_gradient(y,x,model,trial,trial_ll,score_new,trial_valid)
                if (trial_valid) then
                    if (-trial_ll<=-ll+1.0e-4_dp*step*derivative) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=0.5_dp*step
            end do
            if (.not. accepted) then
                if (gradnorm<=1.0e-5_dp) success=.true.
                return
            end if
            gnew=-score_new
            stepvec=trial-theta
            delta=gnew-g
            ys=dot_product(delta,stepvec)
            if (ys>1.0e-13_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=unit-rho*spread(stepvec,2,m)*spread(delta,1,m)
                hinv=matmul(tmp,matmul(hinv,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                hinv=unit
            end if
            theta=trial
            ll=trial_ll
            g=gnew
            iterations=it
            if (maxval(abs(stepvec))<=2.0e-11_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(g))<=1.0e-5_dp) then
                success=.true.
                gradnorm=maxval(abs(g))
                return
            end if
        end do
        gradnorm=maxval(abs(g))
        if (gradnorm <= tolerance) success=.true.
    end subroutine optimize_bfgs

    subroutine observed_covariance(y,x,model,theta,covariance,status)
        !! Analytic Probit information, finite-difference NB2 information, SPD inversion.
        real(dp), intent(in) :: y(:)                  !! observations, n
        real(dp), intent(in) :: x(:,:)                !! design, (n,k)
        character(len=*), intent(in) :: model        !! model family
        real(dp), intent(in) :: theta(:)              !! fitted internal coordinates
        real(dp), intent(out) :: covariance(:,:)     !! inverse observed information
        integer, intent(out) :: status               !! linalg status
        real(dp), allocatable :: plus(:),minus(:),sp(:),sm(:),hessian(:,:), &
            lower(:,:),e(:),intermediate(:),solution(:)
        real(dp) :: h, logp, logm
        integer :: m,j,i
        logical :: goodp,goodm
        m=size(theta)
        allocate(hessian(m,m),plus(m),minus(m),lower(m,m),e(m),intermediate(m),solution(m))
        status=-1
        if (model=='probit') then
            call probit_loglike_score_info(y,x,theta,logp,e,hessian,goodp)
            if (.not.goodp) return
        else
            do j=1,m
                h=1.0e-5_dp*max(1.0_dp,abs(theta(j)))
                plus=theta
                minus=theta
                plus(j)=plus(j)+h
                minus(j)=minus(j)-h
                call loglike_gradient(y,x,model,plus,logp,sp,goodp)
                call loglike_gradient(y,x,model,minus,logm,sm,goodm)
                if (.not. goodp .or. .not. goodm) return
                hessian(:,j)=-(sp-sm)/(2.0_dp*h)
            end do
        end if
        hessian=0.5_dp*(hessian+transpose(hessian))
        call cholesky_lower(hessian,lower,status)
        if (status/=linalg_status_success) return
        covariance=0.0_dp
        do j=1,m
            e=0.0_dp
            e(j)=1.0_dp
            call solve_lower(lower,e,intermediate,status)
            if (status /= linalg_status_success) return
            solution=0.0_dp
            do i=m,1,-1
                solution(i)=intermediate(i)
                if (i<m) solution(i)=solution(i)-dot_product(lower(i+1:m,i),solution(i+1:m))
                solution(i)=solution(i)/lower(i,i)
            end do
            covariance(:,j)=solution
        end do
        covariance=0.5_dp*(covariance+transpose(covariance))
    end subroutine observed_covariance

    function discrete_predict(self,new_exog) result(pred)
        !! Return Bernoulli success probability or NB2 expected count.
        class(discrete_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)        !! (nnew,k) or (nnew,k-1) if intercept inserted
        real(dp), allocatable :: pred(:)             !! response means, nnew
        real(dp), allocatable :: eta(:)
        integer :: k
        if (self%status/=0.and..not.(self%status==4.and.self%regularization%converged)) &
            error stop 'discrete_predict: result not successfully fitted'
        k=size(self%params)
        if (self%model=='negative_binomial') k=k-1
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            eta=self%params(1)+matmul(new_exog,self%params(2:k))
        else if (size(new_exog,2)==k) then
            eta=matmul(new_exog,self%params(1:k))
        else
            error stop 'discrete_predict: incorrect number of predictor columns'
        end if
        if (self%model=='probit') then
            pred=0.5_dp*erfc(-eta/sqrt2)
        else
            pred=exp(eta)
        end if
    end function discrete_predict

    function discrete_variance(self,new_exog) result(pred_var)
        !! Return Bernoulli p(1-p) or NB2 mu+alpha*mu**2.
        class(discrete_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)        !! new regressors
        real(dp), allocatable :: pred_var(:)         !! conditional response variances
        real(dp), allocatable :: mu(:)
        mu=self%predict(new_exog)
        if (self%model=='probit') then
            pred_var=mu*(1.0_dp-mu)
        else
            pred_var=mu+self%alpha*mu**2
        end if
    end function discrete_variance
end module statsmodels_discrete
