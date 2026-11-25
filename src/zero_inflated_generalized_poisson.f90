! SPDX-License-Identifier: MIT
! Independently implemented zero-inflated GP-1 and GP-2 maximum likelihood.
! Corresponds to statsmodels.discrete.count_model.ZeroInflatedGeneralizedPoisson.
! The generalized-Poisson component uses the conventions in generalized_poisson.f90.
module statsmodels_zero_inflated_generalized_poisson
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, add_constant, regression_results
    use statsmodels_generalized_poisson, only : generalized_poisson_probabilities
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: max_eta=35.0_dp
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    public :: zero_inflated_generalized_poisson_fit, zigp_results
    public :: zigp_loglike_score, zigp_information, zigp_probabilities

    type :: zigp_results
        !! Fitted zero-inflated GP model; parameters [inflation gamma, count beta, raw alpha].
        real(dp), allocatable :: params(:)           !! (q+k+1), raw alpha is final entry
        real(dp), allocatable :: bse(:)              !! Wald standard errors
        real(dp), allocatable :: zvalues(:)          !! Wald z statistics
        real(dp), allocatable :: pvalues(:)          !! Two-sided normal p values
        real(dp), allocatable :: cov_params(:,:)     !! Inverse observed information
        real(dp), allocatable :: fittedvalues(:)     !! Mixture E(Y) = (1-pi)*mu
        real(dp), allocatable :: fitted_variance(:)  !! Mixture variance
        real(dp), allocatable :: main_mean(:)        !! Generalized-Poisson mean mu
        real(dp), allocatable :: inflation_prob(:)   !! Structural-zero probability pi
        real(dp), allocatable :: prob_zero(:)        !! Mixture P(Y=0)
        real(dp), allocatable :: resid_response(:)   !! y - fittedvalues
        real(dp) :: llf=0.0_dp                       !! Maximized log likelihood
        real(dp) :: aic=0.0_dp                       !! Akaike information criterion
        real(dp) :: bic=0.0_dp                       !! Bayesian information criterion
        real(dp) :: gradient_inf_norm=0.0_dp         !! Max score component / n
        integer :: p=2                              !! GP-1 (1), GP-2 (2)
        integer :: nobs=0                           !! Sample size
        integer :: n_exog=0                         !! Number of count regressors
        integer :: n_infl=0                         !! Number of inflation regressors
        integer :: iterations=0                     !! Accepted optimizer updates
        integer :: status=1                         !! 0 success; 1 input; 2 convergence; 3 information
        logical :: converged=.false.                !! First-order convergence achieved
        logical :: inserted_intercept=.false.       !! Fitting inserted count intercept
        logical :: default_inflation=.false.        !! Constant inflation design used
        character(len=160) :: message='Not fitted'  !! Diagnostic
    contains
        procedure :: predict => zigp_predict
        procedure :: predict_main => zigp_predict_main
        procedure :: predict_inflation => zigp_predict_inflation
        procedure :: variance => zigp_predict_variance
        procedure :: predict_prob => zigp_predict_prob
    end type zigp_results

contains
    function zero_inflated_generalized_poisson_fit(y,x,exog_infl,p,offset,exposure, &
        add_intercept,start_params,max_iter,tol) result(fit)
        !! Fit ZIGP-1/ZIGP-2 by safeguarded Newton and BFGS steps.
        integer, intent(in) :: y(:)                     !! Nonnegative observed counts (n)
        real(dp), intent(in) :: x(:,:)                  !! Main count predictors (n,k)
        real(dp), intent(in), optional :: exog_infl(:,:) !! Inflation predictors (n,q); default 1
        integer, intent(in), optional :: p             !! Power 1 or 2, default 2
        real(dp), intent(in), optional :: offset(:)    !! Log-link offset (n)
        real(dp), intent(in), optional :: exposure(:)  !! Strictly positive exposure (n)
        logical, intent(in), optional :: add_intercept !! Add count intercept unless already present
        real(dp), intent(in), optional :: start_params(:) !! [gamma(q), beta(k), alpha]
        integer, intent(in), optional :: max_iter      !! Maximum steps (default 400)
        real(dp), intent(in), optional :: tol           !! Max absolute score/n (default 1e-7)
        type(zigp_results) :: fit                       !! Fitted model
        type(regression_results) :: initial_fit
        real(dp), allocatable :: design(:,:),gate(:,:),off(:),theta(:),grad(:),info(:,:), &
            covariance(:,:),mean(:)
        real(dp) :: ll,tolerance,frac,pi_start,baseline_zero,scale
        integer :: n,k,q,m,cap,j,it
        logical :: ok,make_const,success

        n=size(y)
        fit%nobs=n
        fit%message='Need count y(n), finite predictors x(n,k), with n >= 8'
        if (n<8.or.size(x,1)/=n.or.size(x,2)<1) return
        if (any(y<0).or.all(y==0).or.all(y>0).or..not.all(ieee_is_finite(x))) return
        fit%p=2
        if (present(p)) fit%p=p
        fit%message='Generalized Poisson power p must be 1 or 2'
        if (fit%p/=1.and.fit%p/=2) return
        call make_offset(n,off,ok,offset,exposure)
        fit%message='Offset or exposure dimensions/values invalid'
        if (.not.ok) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) then
            design=add_constant(x)
            fit%inserted_intercept=size(design,2)>size(x,2)
        end if
        k=size(design,2)
        if (present(exog_infl)) then
            fit%message='Inflation design must have shape (n,q), q >= 1, and be finite'
            if (size(exog_infl,1)/=n.or.size(exog_infl,2)<1) return
            if (.not.all(ieee_is_finite(exog_infl))) return
            gate=exog_infl
        else
            allocate(gate(n,1))
            gate=1.0_dp
            fit%default_inflation=.true.
        end if
        q=size(gate,2)
        m=q+k+1
        fit%n_exog=k
        fit%n_infl=q
        fit%message='Not enough observations or rank-deficient predictor matrix'
        if (n<=m) return
        initial_fit=ols(log(real(y,dp)+0.5_dp)-off,design)
        if (initial_fit%status/=0.or.initial_fit%rank/=k) return
        initial_fit=ols(real(y,dp),gate)
        if (initial_fit%status/=0.or.initial_fit%rank/=q) return
        cap=400
        if (present(max_iter)) cap=max_iter
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be positive and finite'
        if (cap<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(theta(m),grad(m),info(m,m),covariance(m,m))
        theta=0.0_dp
        initial_fit=ols(log(real(y,dp)+0.5_dp)-off,design)
        theta(q+1:q+k)=initial_fit%params
        theta(m)=0.12_dp
        mean=exp(max(-30.0_dp,min(30.0_dp,matmul(design,theta(q+1:q+k))+off)))
        baseline_zero=sum(exp(-mean/(1.0_dp+theta(m)*mean**(fit%p-1))))/real(n,dp)
        frac=real(count(y==0),dp)/real(n,dp)
        pi_start=(frac-baseline_zero)/max(1.0e-8_dp,1.0_dp-baseline_zero)
        pi_start=min(0.65_dp,max(0.03_dp,pi_start))
        do j=1,q
            scale=sum(gate(:,j))/real(n,dp)
            if (abs(scale)<=1.0e-12_dp) cycle
            if (maxval(abs(gate(:,j)-scale))>1.0e-12_dp*max(1.0_dp,abs(scale))) cycle
            theta(j)=log(pi_start/(1.0_dp-pi_start))/scale
            exit
        end do
        if (present(start_params)) then
            fit%message='start_params must contain finite gamma, beta, and raw alpha'
            if (size(start_params)/=m) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=start_params
        end if
        call zigp_evaluate(y,design,gate,off,fit%p,theta,ll,grad,info,ok)
        fit%message='Invalid initial zero-inflated GP likelihood or dispersion'
        if (.not.ok) return
        call optimize_zigp(y,design,gate,off,fit%p,theta,cap,tolerance,it,success)
        fit%iterations=it
        call zigp_evaluate(y,design,gate,off,fit%p,theta,ll,grad,info,ok)
        if (.not.ok) then
            fit%status=2
            fit%message='Likelihood became invalid during optimization'
            return
        end if
        fit%gradient_inf_norm=maxval(abs(grad))/real(n,dp)
        fit%converged=success.and.fit%gradient_inf_norm<=max(tolerance,5.0e-7_dp)
        if (.not.fit%converged) then
            fit%status=2
            fit%message='Zero-inflated GP maximum likelihood did not converge'
            return
        end if
        call inverse_spd(info,covariance,ok)
        if (.not.ok) then
            fit%status=3
            fit%message='Observed information is not positive definite'
            return
        end if
        fit%params=theta
        fit%cov_params=covariance
        fit%bse=sqrt([(covariance(j,j),j=1,m)])
        fit%zvalues=theta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        fit%main_mean=exp(matmul(design,theta(q+1:q+k))+off)
        fit%inflation_prob=logistic_array(matmul(gate,theta(:q)))
        fit%fittedvalues=(1.0_dp-fit%inflation_prob)*fit%main_mean
        fit%fitted_variance=(1.0_dp-fit%inflation_prob)*fit%main_mean * &
            ((1.0_dp+theta(m)*fit%main_mean**(fit%p-1))**2+fit%inflation_prob*fit%main_mean)
        fit%prob_zero=fit%inflation_prob+(1.0_dp-fit%inflation_prob)* &
            exp(-fit%main_mean/(1.0_dp+theta(m)*fit%main_mean**(fit%p-1)))
        fit%resid_response=real(y,dp)-fit%fittedvalues
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        fit%status=0
        fit%message='OK'
    end function zero_inflated_generalized_poisson_fit

    subroutine zigp_loglike_score(y,x,exog_infl,params,llf,score,valid,p,offset,exposure)
        !! Evaluate sum of log-likelihood contributions and the analytic score.
        integer, intent(in) :: y(:)                   !! Count observations (n)
        real(dp), intent(in) :: x(:,:)                !! Count design (n,k)
        real(dp), intent(in) :: exog_infl(:,:)        !! Inflation design (n,q)
        real(dp), intent(in) :: params(:)             !! [gamma(q), beta(k), alpha]
        real(dp), intent(out) :: llf                   !! Log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! Gradient (q+k+1)
        logical, intent(out) :: valid                 !! Whether likelihood is admissible
        integer, intent(in), optional :: p             !! Power 1 or 2
        real(dp), intent(in), optional :: offset(:)   !! Log-link offsets
        real(dp), intent(in), optional :: exposure(:) !! Exposure
        real(dp), allocatable :: off(:)
        integer :: power
        logical :: ok
        power=2
        if (present(p)) power=p
        call make_offset(size(y),off,ok,offset,exposure)
        valid=.false.
        llf=0.0_dp
        allocate(score(size(params)))
        score=0.0_dp
        if (.not.ok) return
        call zigp_evaluate(y,x,exog_infl,off,power,params,llf,score=score,valid=valid)
    end subroutine zigp_loglike_score

    subroutine zigp_information(y,x,exog_infl,params,information,valid,p,offset,exposure)
        !! Exact observed negative Hessian, not a finite-difference approximation.
        integer, intent(in) :: y(:)                       !! Counts (n)
        real(dp), intent(in) :: x(:,:)                    !! Main design
        real(dp), intent(in) :: exog_infl(:,:)            !! Inflation design
        real(dp), intent(in) :: params(:)                 !! [gamma, beta, alpha]
        real(dp), allocatable, intent(out) :: information(:,:) !! Observed information
        logical, intent(out) :: valid                     !! True for valid likelihood
        integer, intent(in), optional :: p                 !! GP power
        real(dp), intent(in), optional :: offset(:)       !! Log mean offset
        real(dp), intent(in), optional :: exposure(:)     !! Exposure
        real(dp), allocatable :: off(:)
        real(dp) :: ll
        integer :: power
        logical :: ok
        power=2
        if (present(p)) power=p
        call make_offset(size(y),off,ok,offset,exposure)
        valid=.false.
        allocate(information(size(params),size(params)))
        information=0.0_dp
        if (.not.ok) return
        call zigp_evaluate(y,x,exog_infl,off,power,params,ll,info=information,valid=valid)
    end subroutine zigp_information

    subroutine zigp_evaluate(y,x,z,off,p,theta,ll,score,info,valid)
        !! Analytic mixture score/Hessian, including the structural-zero posterior.
        integer, intent(in) :: y(:)                 !! Counts (n)
        real(dp), intent(in) :: x(:,:)              !! Count design (n,k)
        real(dp), intent(in) :: z(:,:)              !! Inflation design (n,q)
        real(dp), intent(in) :: off(:)              !! Log offsets (n)
        integer, intent(in) :: p                     !! GP parameterization 1 or 2
        real(dp), intent(in) :: theta(:)            !! [gamma, beta, raw alpha]
        real(dp), intent(out) :: ll                  !! Joint log likelihood
        real(dp), intent(out), optional :: score(:) !! Joint score
        real(dp), intent(out), optional :: info(:,:) !! Joint observed information
        logical, intent(out) :: valid                !! True for finite admissible model
        real(dp) :: alpha,eta,mu,yy,u,a,b,muq,logit,pi,log_gp,log_mix,log_1mpi,log_pi, &
            r,w,da(2),db(2),d2a(2,2),d2b(2,2),gp_score(2),gp_hess(2,2), &
            d_gate,gate_curvature,hgp(2,2)
        integer :: n,k,q,m,i,j,hj
        logical :: need_derivatives
        valid=.false.
        ll=0.0_dp
        if (present(score)) score=0.0_dp
        if (present(info)) info=0.0_dp
        n=size(y)
        k=size(x,2)
        q=size(z,2)
        m=k+q+1
        if (n<1.or.k<1.or.q<1.or.size(x,1)/=n.or.size(z,1)/=n) return
        if (size(off)/=n.or.size(theta)/=m) return
        if (p/=1.and.p/=2.or.any(y<0)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(z))) return
        if (.not.all(ieee_is_finite(theta)).or..not.all(ieee_is_finite(off))) return
        if (present(score)) then
            if (size(score)/=m) return
        end if
        if (present(info)) then
            if (size(info,1)/=m.or.size(info,2)/=m) return
        end if
        alpha=theta(m)
        need_derivatives=present(score).or.present(info)
        do i=1,n
            eta=dot_product(x(i,:),theta(q+1:q+k))+off(i)
            logit=dot_product(z(i,:),theta(:q))
            if (.not.ieee_is_finite(eta).or..not.ieee_is_finite(logit)) return
            if (abs(eta)>max_eta.or.abs(logit)>40.0_dp) return
            mu=exp(eta)
            muq=mu**(p-1)
            u=alpha*muq
            a=1.0_dp+u
            yy=real(y(i),dp)
            b=mu+u*yy
            if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) return
            if (a<=0.0_dp.or.b<=0.0_dp) return
            pi=logistic(logit)
            log_pi=-softplus(-logit)
            log_1mpi=-softplus(logit)
            log_gp=eta+(yy-1.0_dp)*log(b)-yy*log(a)-log_gamma(yy+1.0_dp)-b/a
            if (.not.ieee_is_finite(log_gp)) return
            if (y(i)==0) then
                log_mix=logaddexp(log_pi,log_1mpi+log_gp)
                ll=ll+log_mix
                r=exp(log_pi-log_mix)
                w=exp(log_1mpi+log_gp-log_mix)
                d_gate=r-pi
                gate_curvature=pi*(1.0_dp-pi)-r*w
            else
                ll=ll+log_1mpi+log_gp
                r=0.0_dp
                w=1.0_dp
                d_gate=-pi
                gate_curvature=pi*(1.0_dp-pi)
            end if
            if (.not.need_derivatives) cycle
            da=[real(p-1,dp)*u,muq]
            db=[mu+real(p-1,dp)*u*yy,muq*yy]
            gp_score=[1.0_dp,0.0_dp]+(yy-1.0_dp)*db/b-yy*da/a-db/a+(b/(a*a))*da
            if (present(score)) then
                score(:q)=score(:q)+d_gate*z(i,:)
                score(q+1:q+k)=score(q+1:q+k)+w*gp_score(1)*x(i,:)
                score(m)=score(m)+w*gp_score(2)
            end if
            if (.not.present(info)) cycle
            d2a=0.0_dp
            d2b=0.0_dp
            d2a(1,1)=real(p-1,dp)**2*u
            d2a(1,2)=real(p-1,dp)*muq
            d2a(2,1)=d2a(1,2)
            d2b(1,1)=mu+real(p-1,dp)**2*u*yy
            d2b(1,2)=real(p-1,dp)*muq*yy
            d2b(2,1)=d2b(1,2)
            gp_hess=(yy-1.0_dp)*d2b/b-yy*d2a/a-d2b/a+(b/(a*a))*d2a
            do j=1,2
                do hj=1,2
                    gp_hess(j,hj)=gp_hess(j,hj)-(yy-1.0_dp)*db(j)*db(hj)/(b*b) &
                        +yy*da(j)*da(hj)/(a*a) &
                        +(db(j)*da(hj)+da(j)*db(hj))/(a*a) &
                        -2.0_dp*b*da(j)*da(hj)/(a*a*a)
                end do
            end do
            hgp=-w*gp_hess
            if (y(i)==0) then
                do j=1,2
                    do hj=1,2
                        hgp(j,hj)=hgp(j,hj)-r*w*gp_score(j)*gp_score(hj)
                    end do
                end do
            end if
            do j=1,q
                info(j,1:q)=info(j,1:q)+gate_curvature*z(i,j)*z(i,:)
            end do
            do j=1,k
                info(q+j,q+1:q+k)=info(q+j,q+1:q+k)+hgp(1,1)*x(i,j)*x(i,:)
                info(q+j,m)=info(q+j,m)+hgp(1,2)*x(i,j)
                info(m,q+j)=info(m,q+j)+hgp(2,1)*x(i,j)
            end do
            info(m,m)=info(m,m)+hgp(2,2)
            if (y(i)==0) then
                do j=1,q
                    info(j,q+1:q+k)=info(j,q+1:q+k)+r*w*gp_score(1)*z(i,j)*x(i,:)
                    info(q+1:q+k,j)=info(q+1:q+k,j)+r*w*gp_score(1)*x(i,:)*z(i,j)
                    info(j,m)=info(j,m)+r*w*gp_score(2)*z(i,j)
                    info(m,j)=info(m,j)+r*w*gp_score(2)*z(i,j)
                end do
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
    end subroutine zigp_evaluate

    subroutine optimize_zigp(y,x,z,off,p,theta,maxit,tol,iterations,success)
        !! Damped Newton with inverse BFGS fallback; Armijo backtracking.
        integer, intent(in) :: y(:)                  !! Observed counts
        real(dp), intent(in) :: x(:,:)               !! Main design
        real(dp), intent(in) :: z(:,:)               !! Inflation design
        real(dp), intent(in) :: off(:)               !! Log offset/exposure
        integer, intent(in) :: p                    !! Power 1/2
        real(dp), intent(inout) :: theta(:)          !! Parameter vector, in/out
        integer, intent(in) :: maxit                !! Maximum updates
        real(dp), intent(in) :: tol                  !! Score infinity tolerance / n
        integer, intent(out) :: iterations           !! Accepted steps
        logical, intent(out) :: success              !! True if gradient small
        real(dp), allocatable :: mat(:,:),eye(:,:),info(:,:),g(:),gnew(:),trial(:),stepvec(:), &
            delta(:),direction(:),tmp(:,:)
        real(dp) :: ll,newll,fraction,ys,rho,deriv,gnorm
        integer :: m,n,it,j,tries
        logical :: ok,accepted,spdok
        n=size(y)
        m=size(theta)
        allocate(mat(m,m),eye(m,m),info(m,m),g(m),gnew(m),trial(m), &
            stepvec(m),delta(m),direction(m))
        eye=0.0_dp
        do j=1,m
            eye(j,j)=1.0_dp
        end do
        mat=eye/real(n,dp)
        iterations=0
        success=.false.
        call zigp_evaluate(y,x,z,off,p,theta,ll,g,info,ok)
        if (.not.ok) return
        do it=1,maxit
            gnorm=maxval(abs(g))/real(n,dp)
            if (gnorm<=tol) then
                success=.true.
                return
            end if
            ! Use unpenalized Newton direction if observed information is SPD.
            call solve_spd(info,g,direction,spdok)
            if (.not.spdok) then
                direction=matmul(mat,g)
            end if
            deriv=dot_product(g,direction)
            if (.not.ieee_is_finite(deriv).or.deriv<=0.0_dp) then
                mat=eye/real(n,dp)
                direction=g/real(n,dp)
                deriv=dot_product(g,direction)
            end if
            fraction=1.0_dp
            accepted=.false.
            do tries=1,58
                trial=theta+fraction*direction
                call zigp_evaluate(y,x,z,off,p,trial,newll,valid=ok)
                if (ok) then
                    if (newll>=ll+1.0e-4_dp*fraction*deriv) then
                        accepted=.true.
                        exit
                    end if
                end if
                fraction=0.5_dp*fraction
            end do
            if (.not.accepted) then
                if (gnorm<=max(tol,5.0e-7_dp)) success=.true.
                return
            end if
            call zigp_evaluate(y,x,z,off,p,trial,newll,gnew,info,ok)
            if (.not.ok) return
            stepvec=trial-theta
            delta=gnew-g
            ys=-dot_product(delta,stepvec)
            if (ys>1.0e-12_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=eye+rho*spread(stepvec,2,m)*spread(delta,1,m)
                mat=matmul(tmp,matmul(mat,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            end if
            theta=trial
            ll=newll
            g=gnew
            iterations=it
            if (maxval(abs(stepvec))<=1.0e-11_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(g))/real(n,dp)<max(tol,5.0e-7_dp)) then
                success=.true.
                return
            end if
        end do
        if (maxval(abs(g))/real(n,dp)<=max(tol,5.0e-7_dp)) success=.true.
    end subroutine optimize_zigp

    subroutine solve_spd(a,b,x,ok)
        !! Solve SPD system using SciFort Cholesky, without BLAS/LAPACK.
        real(dp), intent(in) :: a(:,:)  !! (m,m) SPD matrix
        real(dp), intent(in) :: b(:)    !! Right-hand side (m)
        real(dp), intent(out) :: x(:)   !! Solution (m)
        logical, intent(out) :: ok      !! Factorization success
        real(dp) :: lower(size(b),size(b)),tmp(size(b))
        integer :: m,j,status
        m=size(b)
        ok=.false.
        x=0.0_dp
        if (size(a,1)/=m.or.size(a,2)/=m.or.size(x)/=m) return
        call cholesky_lower(a,lower,status)
        if (status/=linalg_status_success) return
        call solve_lower(lower,b,tmp,status)
        if (status/=linalg_status_success) return
        do j=m,1,-1
            x(j)=(tmp(j)-dot_product(lower(j+1:m,j),x(j+1:m)))/lower(j,j)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine solve_spd

    subroutine inverse_spd(a,inv,ok)
        !! Invert the observed Hessian by repeated Cholesky solves.
        real(dp), intent(in) :: a(:,:) !! Observed information matrix
        real(dp), intent(out) :: inv(:,:) !! Inverse information
        logical, intent(out) :: ok !! True on a positive-definite inverse
        real(dp) :: rhs(size(a,1)),solution(size(a,1))
        integer :: m,j
        m=size(a,1)
        inv=0.0_dp
        ok=.false.
        if (size(a,2)/=m.or.size(inv,1)/=m.or.size(inv,2)/=m) return
        do j=1,m
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_spd(a,rhs,solution,ok)
            if (.not.ok) return
            inv(:,j)=solution
        end do
        inv=0.5_dp*(inv+transpose(inv))
        ok=all(ieee_is_finite(inv))
        if (any([(inv(j,j)<=0.0_dp,j=1,m)])) ok=.false.
    end subroutine inverse_spd

    subroutine make_offset(n,off,ok,offset,exposure)
        !! Validate and combine additive offsets and log exposure.
        integer, intent(in) :: n                      !! Number of rows
        real(dp), allocatable, intent(out) :: off(:)  !! Combined log offset
        logical, intent(out) :: ok                    !! Validation success
        real(dp), intent(in), optional :: offset(:)   !! Log-link offset
        real(dp), intent(in), optional :: exposure(:) !! Exposure (positive)
        ok=.false.
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            off=offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            off=off+log(exposure)
        end if
        ok=all(ieee_is_finite(off))
    end subroutine make_offset

    pure elemental real(dp) function softplus(t) result(value)
        real(dp), intent(in) :: t !! Real logit argument
        value=max(t,0.0_dp)+log(1.0_dp+exp(-abs(t)))
    end function softplus

    pure elemental real(dp) function logistic(t) result(value)
        real(dp), intent(in) :: t !! Real logit
        if (t>=0.0_dp) then
            value=1.0_dp/(1.0_dp+exp(-t))
        else
            value=exp(t)/(1.0_dp+exp(t))
        end if
    end function logistic

    pure function logistic_array(eta) result(value)
        real(dp), intent(in) :: eta(:) !! Vector of logits
        real(dp) :: value(size(eta))  !! Probability vector
        integer :: j
        do j=1,size(eta)
            value(j)=logistic(eta(j))
        end do
    end function logistic_array

    pure real(dp) function logaddexp(a,b) result(value)
        real(dp), intent(in) :: a !! Log of nonnegative left summand
        real(dp), intent(in) :: b !! Log of nonnegative right summand
        value=max(a,b)+log(1.0_dp+exp(-abs(a-b)))
    end function logaddexp

    function zigp_probabilities(x,z,params,counts,p,offset,exposure,valid) result(prob)
        !! ZIGP probability masses for arbitrary nonnegative integer counts.
        real(dp), intent(in) :: x(:,:)              !! Count design (n,k)
        real(dp), intent(in) :: z(:,:)              !! Inflation design (n,q)
        real(dp), intent(in) :: params(:)           !! Gamma, beta, alpha
        integer, intent(in) :: counts(:)            !! Requested count support (m)
        integer, intent(in), optional :: p          !! GP power (default 2)
        real(dp), intent(in), optional :: offset(:) !! Log-link offsets (n)
        real(dp), intent(in), optional :: exposure(:) !! Exposures (n)
        logical, intent(out), optional :: valid     !! True when parameters admissible
        real(dp), allocatable :: prob(:,:)          !! Probability matrix (n,m)
        real(dp), allocatable :: off(:),pi(:),base(:,:),gp_params(:)
        integer :: n,q,k,j,power
        logical :: ok
        n=size(x,1)
        q=size(z,2)
        k=size(x,2)
        allocate(prob(n,size(counts)))
        prob=0.0_dp
        if (present(valid)) valid=.false.
        if (n<1.or.size(z,1)/=n.or.k<1.or.q<1.or.size(params)/=q+k+1) return
        if (.not.all(ieee_is_finite(z)).or..not.all(ieee_is_finite(params))) return
        power=2
        if (present(p)) power=p
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        gp_params=params(q+1:)
        base=generalized_poisson_probabilities(x,gp_params,counts,power,offset,exposure,ok)
        if (.not.ok) return
        pi=logistic_array(matmul(z,params(:q)))
        do j=1,size(counts)
            prob(:,j)=(1.0_dp-pi)*base(:,j)
            if (counts(j)==0) prob(:,j)=prob(:,j)+pi
        end do
        if (present(valid)) valid=.true.
    end function zigp_probabilities

    subroutine prediction_design(self,xnew,exog_infl,offset,exposure,design,gate,off,ok)
        !! Resolve optional fitted count intercept and constant default gate.
        class(zigp_results), intent(in) :: self       !! Successful fitted model
        real(dp), intent(in) :: xnew(:,:)            !! New count predictors
        real(dp), intent(in), optional :: exog_infl(:,:) !! New inflation design
        real(dp), intent(in), optional :: offset(:)   !! New log offset
        real(dp), intent(in), optional :: exposure(:) !! New exposures
        real(dp), allocatable, intent(out) :: design(:,:) !! Count design
        real(dp), allocatable, intent(out) :: gate(:,:) !! Inflation design
        real(dp), allocatable, intent(out) :: off(:) !! Combined offset
        logical, intent(out) :: ok                    !! Whether dimensions/values valid
        integer :: n,k
        ok=.false.
        n=size(xnew,1)
        k=self%n_exog
        if (self%status/=0.or..not.allocated(self%params)) return
        if (self%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k))
            design(:,1)=1.0_dp
            design(:,2:)=xnew
        else
            design=xnew
        end if
        if (n<1.or.size(design,2)/=k) return
        if (.not.all(ieee_is_finite(design))) return
        if (present(exog_infl)) then
            if (size(exog_infl,1)/=n.or.size(exog_infl,2)/=self%n_infl) return
            gate=exog_infl
        else
            if (.not.self%default_inflation) return
            allocate(gate(n,1))
            gate=1.0_dp
        end if
        if (.not.all(ieee_is_finite(gate))) return
        call make_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        if (any(abs(matmul(design,self%params(self%n_infl+1:self%n_infl+k))+off)>max_eta)) ok=.false.
        if (any(abs(matmul(gate,self%params(:self%n_infl)))>40.0_dp)) ok=.false.
    end subroutine prediction_design

    function zigp_predict_main(self,xnew,exog_infl,offset,exposure,valid) result(result)
        !! Predict the mean of the GP component before zero inflation.
        class(zigp_results), intent(in) :: self     !! Fitted model
        real(dp), intent(in) :: xnew(:,:)           !! Count predictors
        real(dp), intent(in), optional :: exog_infl(:,:) !! Gate predictors
        real(dp), intent(in), optional :: offset(:) !! New log offset
        real(dp), intent(in), optional :: exposure(:) !! New exposure
        logical, intent(out), optional :: valid     !! True on valid prediction
        real(dp), allocatable :: result(:)         !! GP means
        real(dp), allocatable :: design(:,:),gate(:,:),off(:)
        integer :: n,q,k
        logical :: ok
        n=size(xnew,1)
        allocate(result(n))
        result=0.0_dp
        if (present(valid)) valid=.false.
        call prediction_design(self,xnew,exog_infl,offset,exposure,design,gate,off,ok)
        if (.not.ok) return
        q=self%n_infl
        k=self%n_exog
        result=exp(matmul(design,self%params(q+1:q+k))+off)
        if (any(1.0_dp+self%params(q+k+1)*result**(self%p-1)<=0.0_dp)) then
            result=0.0_dp
            return
        end if
        if (present(valid)) valid=.true.
    end function zigp_predict_main

    function zigp_predict_inflation(self,xnew,exog_infl,offset,exposure,valid) result(result)
        !! Predict probability of structural zero, logit link.
        class(zigp_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)       !! Count predictors
        real(dp), intent(in), optional :: exog_infl(:,:) !! Gate predictors
        real(dp), intent(in), optional :: offset(:) !! New offset
        real(dp), intent(in), optional :: exposure(:) !! New exposure
        logical, intent(out), optional :: valid !! True on valid prediction
        real(dp), allocatable :: result(:)     !! Structural-zero probability
        real(dp), allocatable :: design(:,:),gate(:,:),off(:)
        logical :: ok
        allocate(result(size(xnew,1)))
        result=0.0_dp
        if (present(valid)) valid=.false.
        call prediction_design(self,xnew,exog_infl,offset,exposure,design,gate,off,ok)
        if (.not.ok) return
        result=logistic_array(matmul(gate,self%params(:self%n_infl)))
        if (present(valid)) valid=.true.
    end function zigp_predict_inflation

    function zigp_predict(self,xnew,exog_infl,offset,exposure,valid) result(result)
        !! Predict unconditional E[Y] under the two-component mixture.
        class(zigp_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)       !! Count predictors
        real(dp), intent(in), optional :: exog_infl(:,:) !! Gate predictors
        real(dp), intent(in), optional :: offset(:) !! New offset
        real(dp), intent(in), optional :: exposure(:) !! New exposure
        logical, intent(out), optional :: valid !! True on valid prediction
        real(dp), allocatable :: result(:),mu(:),pi(:)
        logical :: ok1,ok2
        mu=self%predict_main(xnew,exog_infl,offset,exposure,ok1)
        pi=self%predict_inflation(xnew,exog_infl,offset,exposure,ok2)
        result=0.0_dp*mu
        if (ok1.and.ok2) result=(1.0_dp-pi)*mu
        if (present(valid)) valid=ok1.and.ok2
    end function zigp_predict

    function zigp_predict_variance(self,xnew,exog_infl,offset,exposure,valid) result(result)
        !! Predict unconditional variance of counts.
        class(zigp_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)       !! Count predictors
        real(dp), intent(in), optional :: exog_infl(:,:) !! Gate predictors
        real(dp), intent(in), optional :: offset(:) !! New offset
        real(dp), intent(in), optional :: exposure(:) !! New exposure
        logical, intent(out), optional :: valid !! True on valid prediction
        real(dp), allocatable :: result(:),mu(:),pi(:)
        logical :: ok1,ok2
        mu=self%predict_main(xnew,exog_infl,offset,exposure,ok1)
        pi=self%predict_inflation(xnew,exog_infl,offset,exposure,ok2)
        result=0.0_dp*mu
        if (ok1.and.ok2) result=(1.0_dp-pi)*mu * &
            ((1.0_dp+self%params(size(self%params))*mu**(self%p-1))**2+pi*mu)
        if (present(valid)) valid=ok1.and.ok2
    end function zigp_predict_variance

    function zigp_predict_prob(self,xnew,counts,exog_infl,offset,exposure,valid) result(prob)
        !! Predict masses at count values for each new observation.
        class(zigp_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)       !! New count predictors
        integer, intent(in) :: counts(:)        !! Requested counts
        real(dp), intent(in), optional :: exog_infl(:,:) !! New inflation predictors
        real(dp), intent(in), optional :: offset(:) !! New offset
        real(dp), intent(in), optional :: exposure(:) !! New exposure
        logical, intent(out), optional :: valid !! True on valid prediction
        real(dp), allocatable :: prob(:,:),design(:,:),gate(:,:),off(:)
        logical :: ok
        allocate(prob(size(xnew,1),size(counts)))
        prob=0.0_dp
        if (present(valid)) valid=.false.
        call prediction_design(self,xnew,exog_infl,offset,exposure,design,gate,off,ok)
        if (.not.ok) return
        prob=zigp_probabilities(design,gate,self%params,counts,self%p,off,valid=ok)
        if (present(valid)) valid=ok
    end function zigp_predict_prob
end module statsmodels_zero_inflated_generalized_poisson
