! SPDX-License-Identifier: MIT
! Beta regression with a mean/precision parameterization.
! Independently implemented from the documented statistical model in
! statsmodels.othermod.betareg.BetaModel (Python statsmodels 0.14.6).
! No external source code copied or new dependencies introduced.
module statsmodels_betareg
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : add_constant, ols, regression_results
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt2 = 1.4142135623730950488016887242097_dp
    public :: beta_regression_fit, beta_regression_results
    public :: beta_regression_loglike_score, beta_regression_information

    type :: beta_regression_results
        !! Regression of 0 < Y < 1 with logit(mean) and log(precision) links.
        real(dp), allocatable :: params(:)         !! [mean coefficients, precision coefficients]
        real(dp), allocatable :: bse(:)            !! Observed-information standard errors
        real(dp), allocatable :: cov_params(:,:)   !! Inverse observed Fisher information
        real(dp), allocatable :: zvalues(:)        !! Wald z statistics
        real(dp), allocatable :: pvalues(:)        !! Two-sided normal Wald p-values
        real(dp), allocatable :: fittedvalues(:)   !! E[Y|X,Z] at training data
        real(dp), allocatable :: precision(:)      !! Phi at training data
        real(dp), allocatable :: variance(:)       !! Mu*(1-Mu)/(1+Phi) at training data
        real(dp), allocatable :: resid_response(:) !! Observed minus predicted mean
        real(dp) :: llf = 0.0_dp                    !! Maximized beta log likelihood
        real(dp) :: aic = 0.0_dp                    !! AIC: -2llf + 2(kmean+kprecision)
        real(dp) :: bic = 0.0_dp                    !! BIC: -2llf + log(n)*number of params
        real(dp) :: gradient_inf_norm = 0.0_dp     !! Final maximum absolute score
        integer :: nobs = 0                       !! Number of observations
        integer :: nmean = 0                      !! Number of mean coefficients
        integer :: nprecision = 0                 !! Number of precision coefficients
        integer :: iterations = 0                 !! Accepted BFGS steps
        integer :: status = 1                     !! 0=success, 1=invalid, 2=no convergence, 3=singular info
        logical :: converged = .false.            !! Optimizer converged
        logical :: inserted_intercept = .false.   !! Mean X includes inserted constant
        logical :: inserted_precision_intercept = .false. !! Precision Z includes inserted constant
        logical :: constant_precision = .false.   !! Z omitted: an all-ones column
        character(len=160) :: message = 'Not fitted' !! Diagnostic text
    contains
        procedure :: predict => beta_regression_predict
    end type beta_regression_results

contains

    function beta_regression_fit(y, x, exog_precision, add_intercept, &
                                  add_precision_intercept, max_iter, tol, start_params) result(fit)
        !! Fit beta mean/precision regression by full maximum likelihood.
        real(dp), intent(in) :: y(:)                      !! Response values strictly in (0,1), n
        real(dp), intent(in) :: x(:,:)                    !! Mean design matrix, (n,k)
        real(dp), intent(in), optional :: exog_precision(:,:) !! Precision design, (n,q); default ones
        logical, intent(in), optional :: add_intercept   !! Add mean intercept if absent, default false
        logical, intent(in), optional :: add_precision_intercept !! Add precision intercept if absent
        integer, intent(in), optional :: max_iter        !! Maximum BFGS steps, default 400
        real(dp), intent(in), optional :: tol            !! Absolute score tolerance, default 1e-6
        real(dp), intent(in), optional :: start_params(:) !! Optional initial coefficient vector (k+q)
        type(beta_regression_results) :: fit             !! MLE, covariance and predictions
        type(regression_results) :: initfit
        real(dp), allocatable :: xd(:,:),zd(:,:),theta(:),info(:,:),cov(:,:), &
            grad(:),mu(:),phi(:), trial(:)
        real(dp) :: tolerance, phi0, denom, residsq, ll
        integer :: n,k,q,j,itmax,rank_status
        logical :: valid,success

        n=size(y)
        fit%nobs=n
        fit%message='Need n>k+q observations, compatible design matrices and 0<y<1'
        if (n<4 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (any(y<=0.0_dp) .or. any(y>=1.0_dp)) return
        xd=x
        if (present(add_intercept)) then
            if (add_intercept) then
                xd=add_constant(x)
                fit%inserted_intercept=size(xd,2)>size(x,2)
            end if
        end if
        fit%constant_precision=.not.present(exog_precision)
        if (present(exog_precision)) then
            if (size(exog_precision,1)/=n .or. size(exog_precision,2)<1) return
            if (.not.all(ieee_is_finite(exog_precision))) return
            zd=exog_precision
            if (present(add_precision_intercept)) then
                if (add_precision_intercept) then
                    zd=add_constant(zd)
                    fit%inserted_precision_intercept=size(zd,2)>size(exog_precision,2)
                end if
            end if
        else
            allocate(zd(n,1))
            zd=1.0_dp
        end if
        k=size(xd,2); q=size(zd,2)
        fit%nmean=k; fit%nprecision=q
        if (n<=k+q) return
        itmax=400
        if (present(max_iter)) itmax=max_iter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter must be >=1 and tol must be finite and positive'
        if (itmax<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        fit%message='Mean or precision design matrix is rank deficient'
        initfit=ols(log(y/(1.0_dp-y)),xd)
        if (initfit%status/=0 .or. initfit%rank/=k) return
        initfit=ols(y,zd)
        if (initfit%status/=0 .or. initfit%rank/=q) return
        allocate(theta(k+q),info(k+q,k+q),cov(k+q,k+q))
        theta=0.0_dp
        if (present(start_params)) then
            fit%message='start_params must have length k+q and finite values'
            if (size(start_params)/=k+q) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=start_params
        else
            initfit=ols(log(y/(1.0_dp-y)),xd)
            theta(1:k)=initfit%params
            mu=logistic_array(matmul(xd,theta(1:k)))
            residsq=sum((y-mu)**2)
            denom=sum(mu*(1.0_dp-mu))
            phi0=max(0.5_dp,min(100.0_dp,denom/max(residsq,1.0e-12_dp)-1.0_dp))
            ! Initialize the log precision if Z has an explicit constant column.
            do j=1,q
                if (abs(zd(1,j))<1.0e-12_dp) cycle
                if (maxval(abs(zd(:,j)-zd(1,j)))<1.0e-12_dp) then
                    theta(k+j)=log(phi0)/zd(1,j)
                    exit
                end if
            end do
        end if
        fit%message='Starting parameters lie outside the stable numerical range'
        call evaluate(y,xd,zd,theta,ll,grad,valid)
        if (.not.valid) return
        call optimize(y,xd,zd,theta,itmax,tolerance,fit%iterations,fit%gradient_inf_norm,success)
        if (fit%gradient_inf_norm>tolerance) then
            call polish_newton(y,xd,zd,theta,tolerance,fit%gradient_inf_norm,success)
        end if
        fit%converged=success
        if (.not.success) then
            fit%status=2
            fit%message='Maximum likelihood optimizer did not converge'
            return
        end if
        call evaluate(y,xd,zd,theta,ll,grad,valid,information=info)
        if (.not.valid) then
            fit%status=2
            fit%converged=.false.
            fit%message='Fitted parameters give invalid likelihood or information'
            return
        end if
        call inverse_information(info,cov,rank_status)
        if (rank_status/=linalg_status_success) then
            fit%status=3
            fit%message='Observed information matrix is not positive definite'
            return
        end if
        fit%params=theta
        fit%cov_params=cov
        fit%bse=sqrt([(cov(j,j),j=1,k+q)])
        fit%zvalues=theta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        fit%fittedvalues=logistic_array(matmul(xd,theta(1:k)))
        fit%precision=exp(matmul(zd,theta(k+1:k+q)))
        fit%variance=fit%fittedvalues*(1.0_dp-fit%fittedvalues)/(1.0_dp+fit%precision)
        fit%resid_response=y-fit%fittedvalues
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(k+q,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(k+q,dp)
        fit%status=0
        fit%message='OK'
    end function beta_regression_fit

    subroutine beta_regression_loglike_score(y,x,params,exog_precision,llf,score,valid)
        !! Beta log likelihood and first analytic derivatives, no fitting.
        real(dp), intent(in) :: y(:)                     !! Observed proportions, n
        real(dp), intent(in) :: x(:,:)                   !! Mean design matrix, (n,k)
        real(dp), intent(in) :: params(:)                !! [beta(k), gamma(q)]
        real(dp), intent(in), optional :: exog_precision(:,:) !! Precision design, default ones
        real(dp), intent(out) :: llf                     !! Full log likelihood
        real(dp), allocatable, intent(out) :: score(:)   !! Analytic score, (k+q)
        logical, intent(out) :: valid                    !! Valid dimensions and finite result
        real(dp), allocatable :: z(:,:)
        integer :: n,k,q
        n=size(y);k=size(x,2)
        if (present(exog_precision)) then
            z=exog_precision
        else
            allocate(z(n,1))
            z=1.0_dp
        end if
        q=size(z,2)
        valid=.false.;llf=0.0_dp
        allocate(score(k+q));score=0.0_dp
        if (.not.valid_inputs(y,x,z,params)) return
        call evaluate(y,x,z,params,llf,score,valid)
    end subroutine beta_regression_loglike_score

    subroutine beta_regression_information(y,x,params,exog_precision,information,valid,observed)
        !! Observed negative Hessian (default) or expected Fisher information.
        real(dp), intent(in) :: y(:)                     !! Observed proportions, n
        real(dp), intent(in) :: x(:,:)                   !! Mean design, (n,k)
        real(dp), intent(in) :: params(:)                !! Mean and log-precision coefficients
        real(dp), intent(in), optional :: exog_precision(:,:) !! Precision design, default ones
        real(dp), allocatable, intent(out) :: information(:,:) !! Positive information (k+q,k+q)
        logical, intent(out) :: valid                    !! Valid dimensions and finite result
        logical, intent(in), optional :: observed       !! If false, expected Fisher information
        real(dp), allocatable :: z(:,:),score(:)
        real(dp) :: ll
        integer :: n,k,q
        n=size(y);k=size(x,2)
        if (present(exog_precision)) then
            z=exog_precision
        else
            allocate(z(n,1))
            z=1.0_dp
        end if
        q=size(z,2)
        allocate(information(k+q,k+q));information=0.0_dp
        valid=.false.
        if (.not.valid_inputs(y,x,z,params)) return
        call evaluate(y,x,z,params,ll,score,valid,information,observed)
    end subroutine beta_regression_information

    logical function valid_inputs(y,x,z,theta) result(ok)
        real(dp), intent(in) :: y(:)             !! n values strictly in (0,1)
        real(dp), intent(in) :: x(:,:)           !! mean X(n,k)
        real(dp), intent(in) :: z(:,:)           !! precision Z(n,q)
        real(dp), intent(in) :: theta(:)         !! coefficient vector (k+q)
        integer :: n,k,q
        n=size(y);k=size(x,2);q=size(z,2)
        ok=.false.
        if (n<1 .or. k<1 .or. q<1) return
        if (size(x,1)/=n .or. size(z,1)/=n .or. size(theta)/=k+q) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(z)) .or. .not.all(ieee_is_finite(theta))) return
        if (any(y<=0.0_dp) .or. any(y>=1.0_dp)) return
        ok=.true.
    end function valid_inputs

    subroutine evaluate(y,x,z,theta,llf,score,valid,information,observed)
        !! Analytic beta likelihood, score, observed Hessian or expected information.
        real(dp), intent(in) :: y(:)                 !! Strictly interior observations, n
        real(dp), intent(in) :: x(:,:)               !! Mean regressors (n,k)
        real(dp), intent(in) :: z(:,:)               !! Precision regressors (n,q)
        real(dp), intent(in) :: theta(:)              !! Mean/precision coefficients (k+q)
        real(dp), intent(out) :: llf                 !! Log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! Gradient, (k+q)
        logical, intent(out) :: valid                !! Valid finite evaluation
        real(dp), intent(out), optional :: information(:,:) !! Negative observed Hessian or expected information
        logical, intent(in), optional :: observed   !! True: observed; false: expected info
        real(dp), allocatable :: etam(:),etap(:)
        real(dp) :: mu,phi,a,b,dy,lp,ly,l1y,s_mu,s_phi, &
            tg_a,tg_b,tg_phi,sm,sp,wm,wp,wmp,phi2,mu1m
        integer :: n,k,q,i,j,h
        logical :: use_observed
        n=size(y);k=size(x,2);q=size(z,2)
        allocate(score(k+q))
        llf=0.0_dp;score=0.0_dp;valid=.false.
        if (present(information)) information=0.0_dp
        if (.not.valid_inputs(y,x,z,theta)) return
        etam=matmul(x,theta(1:k))
        etap=matmul(z,theta(k+1:k+q))
        if (.not.all(ieee_is_finite(etam)) .or. .not.all(ieee_is_finite(etap))) return
        if (any(abs(etam)>20.0_dp) .or. any(abs(etap)>16.0_dp)) return
        use_observed=.true.
        if (present(observed)) use_observed=observed
        do i=1,n
            mu=logistic(etam(i));phi=exp(etap(i))
            a=mu*phi;b=(1.0_dp-mu)*phi
            if (a<=0.0_dp .or. b<=0.0_dp) return
            ly=log(y(i));l1y=log(1.0_dp-y(i));dy=ly-l1y
            llf=llf+log_gamma(phi)-log_gamma(a)-log_gamma(b) &
                +(a-1.0_dp)*ly+(b-1.0_dp)*l1y
            s_mu=phi*(dy-digamma_positive(a)+digamma_positive(b))
            s_phi=digamma_positive(phi)-mu*digamma_positive(a) &
                -(1.0_dp-mu)*digamma_positive(b)+mu*ly+(1.0_dp-mu)*l1y
            mu1m=mu*(1.0_dp-mu)
            sm=s_mu*mu1m
            sp=s_phi*phi
            score(1:k)=score(1:k)+sm*x(i,:)
            score(k+1:k+q)=score(k+1:k+q)+sp*z(i,:)
            if (present(information)) then
                tg_a=trigamma_positive(a);tg_b=trigamma_positive(b)
                phi2=phi*phi
                wm=phi2*(tg_a+tg_b)*mu1m**2
                wmp=phi2*mu1m*(mu*tg_a-(1.0_dp-mu)*tg_b)
                wp=phi2*(mu**2*tg_a+(1.0_dp-mu)**2*tg_b-trigamma_positive(phi))
                if (use_observed) then
                    wm=wm-sm*(1.0_dp-2.0_dp*mu)
                    wmp=wmp-mu1m*s_mu
                    wp=wp-sp
                end if
                do j=1,k
                    information(j,1:k)=information(j,1:k)+wm*x(i,j)*x(i,:)
                    information(j,k+1:k+q)=information(j,k+1:k+q)+wmp*x(i,j)*z(i,:)
                end do
                do j=1,q
                    information(k+j,k+1:k+q)=information(k+j,k+1:k+q)+wp*z(i,j)*z(i,:)
                    information(k+j,1:k)=information(k+j,1:k)+wmp*z(i,j)*x(i,:)
                end do
            end if
        end do
        valid=ieee_is_finite(llf) .and. all(ieee_is_finite(score))
        if (present(information)) valid=valid .and. all(ieee_is_finite(information))
    end subroutine evaluate

    pure elemental real(dp) function logistic(x) result(mu)
        real(dp), intent(in) :: x                   !! Logit mean
        if (x>=0.0_dp) then
            mu=1.0_dp/(1.0_dp+exp(-x))
        else
            mu=exp(x)/(1.0_dp+exp(x))
        end if
    end function logistic

    pure function logistic_array(x) result(mu)
        real(dp), intent(in) :: x(:)                !! Logit means
        real(dp) :: mu(size(x))                      !! Conditional means
        mu=logistic(x)
    end function logistic_array

    pure elemental real(dp) function digamma_positive(x) result(psi)
        !! Recurrent reduction and asymptotic Bernoulli expansion, x>0.
        real(dp), intent(in) :: x                   !! Positive argument
        real(dp) :: t,u
        t=x;psi=0.0_dp
        do while(t<10.0_dp)
            psi=psi-1.0_dp/t
            t=t+1.0_dp
        end do
        u=1.0_dp/(t*t)
        psi=psi+log(t)-0.5_dp/t-u*(1.0_dp/12.0_dp-u*(1.0_dp/120.0_dp &
            -u*(1.0_dp/252.0_dp-u*(1.0_dp/240.0_dp-5.0_dp*u/660.0_dp))))
    end function digamma_positive

    pure elemental real(dp) function trigamma_positive(x) result(psi1)
        !! Recurrence and asymptotic expansion of the first polygamma, x>0.
        real(dp), intent(in) :: x                   !! Positive argument
        real(dp) :: t,u
        t=x;psi1=0.0_dp
        do while(t<10.0_dp)
            psi1=psi1+1.0_dp/(t*t)
            t=t+1.0_dp
        end do
        u=1.0_dp/(t*t)
        psi1=psi1+1.0_dp/t+0.5_dp*u+u/t*(1.0_dp/6.0_dp-u*(1.0_dp/30.0_dp &
            -u*(1.0_dp/42.0_dp-u*(1.0_dp/30.0_dp-5.0_dp*u/66.0_dp))))
    end function trigamma_positive

    subroutine optimize(y,x,z,theta,maxit,tolerance,iterations,gradnorm,success)
        !! BFGS with Armijo backtracking and a steepest-descent fallback.
        real(dp), intent(in) :: y(:)               !! Response, n
        real(dp), intent(in) :: x(:,:)             !! Mean X (n,k)
        real(dp), intent(in) :: z(:,:)             !! Precision Z (n,q)
        real(dp), intent(inout) :: theta(:)        !! Initial and fitted coefficients
        integer, intent(in) :: maxit              !! Iteration cap
        real(dp), intent(in) :: tolerance          !! Absolute score threshold
        integer, intent(out) :: iterations        !! Accepted BFGS steps
        real(dp), intent(out) :: gradnorm          !! Final absolute score maximum
        logical, intent(out) :: success           !! Convergence indicator
        real(dp), allocatable :: h(:,:),unit(:,:),direction(:),g(:),gnew(:), &
            score(:),score_new(:),trial(:),stepvec(:),delta(:),tmp(:,:)
        real(dp) :: ll,trial_ll,step,derivative,ys,rho
        integer :: m,it,j,ls
        logical :: valid,trial_valid,accepted
        m=size(theta)
        allocate(h(m,m),unit(m,m))
        unit=0.0_dp
        do j=1,m
            unit(j,j)=1.0_dp
        end do
        h=unit
        success=.false.;iterations=0
        call evaluate(y,x,z,theta,ll,score,valid)
        if (.not.valid) then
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
            direction=-matmul(h,g)
            derivative=dot_product(g,direction)
            if (derivative>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                direction=-g
                derivative=-dot_product(g,g)
                h=unit
            end if
            step=1.0_dp
            accepted=.false.
            do ls=1,60
                trial=theta+step*direction
                call evaluate(y,x,z,trial,trial_ll,score_new,trial_valid)
                if (trial_valid) then
                    if (-trial_ll<=-ll+1.0e-4_dp*step*derivative) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                if (gradnorm<=max(5.0e-6_dp,5.0_dp*tolerance)) success=.true.
                return
            end if
            gnew=-score_new
            stepvec=trial-theta
            delta=gnew-g
            ys=dot_product(stepvec,delta)
            if (ys>1.0e-14_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=unit-rho*spread(stepvec,2,m)*spread(delta,1,m)
                h=matmul(tmp,matmul(h,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                h=unit
            end if
            theta=trial
            ll=trial_ll
            g=gnew
            iterations=it
            if (maxval(abs(stepvec))<=2.0e-11_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(g))<=max(5.0e-6_dp,5.0_dp*tolerance)) then
                success=.true.
                gradnorm=maxval(abs(g))
                return
            end if
        end do
        gradnorm=maxval(abs(g))
        success=gradnorm<=max(tolerance,5.0e-6_dp)
    end subroutine optimize

    subroutine polish_newton(y,x,z,theta,tolerance,gradnorm,success)
        !! Damped Newton refinement of a BFGS solution with the exact observed Hessian.
        !! This avoids BFGS inverse-Hessian resetting at very small parameter steps.
        real(dp), intent(in) :: y(:)       !! Response vector, n
        real(dp), intent(in) :: x(:,:)     !! Mean covariates, (n,k)
        real(dp), intent(in) :: z(:,:)     !! Precision covariates, (n,q)
        real(dp), intent(inout) :: theta(:) !! Parameters to refine
        real(dp), intent(in) :: tolerance  !! Target max score
        real(dp), intent(out) :: gradnorm  !! Refined max score
        logical, intent(out) :: success   !! Whether the score is sufficiently small
        real(dp), allocatable :: info(:,:),l(:,:),score(:),v(:),direction(:), &
            trial(:),trialscore(:)
        real(dp) :: ll,trial_ll,step,slope
        logical :: valid,trial_valid,accepted
        integer :: it,m,i,istat,ls
        m=size(theta)
        allocate(info(m,m),l(m,m),v(m),direction(m))
        success=.false.
        do it=1,40
            call evaluate(y,x,z,theta,ll,score,valid,information=info)
            if (.not.valid) return
            gradnorm=maxval(abs(score))
            if (gradnorm<=tolerance) then
                success=.true.
                return
            end if
            call cholesky_lower(info,l,istat)
            if (istat/=linalg_status_success) return
            call solve_lower(l,score,v,istat)
            if (istat/=linalg_status_success) return
            do i=m,1,-1
                direction(i)=v(i)
                if (i<m) direction(i)=direction(i)-dot_product(l(i+1:m,i),direction(i+1:m))
                direction(i)=direction(i)/l(i,i)
            end do
            slope=dot_product(score,direction)
            if (.not.ieee_is_finite(slope).or.slope<=0.0_dp) return
            step=1.0_dp
            accepted=.false.
            do ls=1,50
                trial=theta+step*direction
                call evaluate(y,x,z,trial,trial_ll,trialscore,trial_valid)
                if (trial_valid) then
                    if (trial_ll>=ll+1.0e-7_dp*step*slope .or. &
                        (trial_ll>=ll-1.0e-12_dp*max(1.0_dp,abs(ll)) .and. &
                         maxval(abs(trialscore))<0.5_dp*gradnorm)) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) return
            theta=trial
        end do
        call evaluate(y,x,z,theta,ll,score,valid)
        if (.not.valid) return
        gradnorm=maxval(abs(score))
        success=gradnorm<=tolerance
    end subroutine polish_newton

    subroutine inverse_information(info,cov,status)
        !! Invert SPD information with Cholesky solves, no explicit matrix inverse.
        real(dp), intent(in) :: info(:,:)         !! Observed negative Hessian, m x m
        real(dp), intent(out) :: cov(:,:)          !! Inverse information, m x m
        integer, intent(out) :: status           !! Zero means successful factorization
        real(dp), allocatable :: l(:,:),e(:),v(:),w(:)
        integer :: m,i,j
        m=size(info,1)
        allocate(l(m,m),e(m),v(m),w(m))
        call cholesky_lower(info,l,status)
        if (status/=linalg_status_success) return
        do j=1,m
            e=0.0_dp;e(j)=1.0_dp
            call solve_lower(l,e,v,status)
            if (status/=linalg_status_success) return
            do i=m,1,-1
                w(i)=v(i)
                if (i<m) w(i)=w(i)-dot_product(l(i+1:m,i),w(i+1:m))
                w(i)=w(i)/l(i,i)
            end do
            cov(:,j)=w
        end do
        cov=0.5_dp*(cov+transpose(cov))
    end subroutine inverse_information

    function beta_regression_predict(self,exog,exog_precision,which) result(pred)
        !! Predict 'mean' (default), 'precision', 'var', 'linear' or 'linear-precision'.
        class(beta_regression_results), intent(in) :: self !! Successfully fitted beta model
        real(dp), intent(in) :: exog(:,:)          !! New mean design, rows are observations
        real(dp), intent(in), optional :: exog_precision(:,:) !! New precision design, if fitted
        character(len=*), intent(in), optional :: which !! mean, precision, var, linear, linear-precision
        real(dp), allocatable :: pred(:)           !! Requested predictions
        real(dp), allocatable :: etam(:),etap(:),mu(:),phi(:)
        integer :: n,k,q
        character(len=:), allocatable :: quantity
        if (self%status/=0) error stop 'beta_regression_predict: fit was not successful'
        n=size(exog,1);k=self%nmean;q=self%nprecision
        if (self%inserted_intercept .and. size(exog,2)==k-1) then
            etam=self%params(1)+matmul(exog,self%params(2:k))
        else if (size(exog,2)==k) then
            etam=matmul(exog,self%params(1:k))
        else
            error stop 'beta_regression_predict: wrong mean predictor width'
        end if
        if (self%constant_precision.and..not.present(exog_precision)) then
            etap=spread(self%params(k+1),1,n)
        else
            if (.not.present(exog_precision)) then
                error stop 'beta_regression_predict: missing precision design'
            end if
            if (size(exog_precision,1)/=n) then
                error stop 'beta_regression_predict: precision rows mismatch'
            end if
            if (self%inserted_precision_intercept.and.size(exog_precision,2)==q-1) then
                etap=self%params(k+1)+matmul(exog_precision,self%params(k+2:k+q))
            else if (size(exog_precision,2)==q) then
                etap=matmul(exog_precision,self%params(k+1:k+q))
            else
                error stop 'beta_regression_predict: wrong precision predictor width'
            end if
        end if
        quantity='mean'
        if (present(which)) quantity=trim(adjustl(which))
        select case(quantity)
        case('linear')
            pred=etam
        case('linear-precision')
            pred=etap
        case('precision')
            pred=exp(etap)
        case('mean')
            pred=logistic(etam)
        case('var')
            mu=logistic(etam);phi=exp(etap)
            pred=mu*(1.0_dp-mu)/(1.0_dp+phi)
        case default
            error stop 'beta_regression_predict: unknown prediction kind'
        end select
    end function beta_regression_predict
end module statsmodels_betareg
