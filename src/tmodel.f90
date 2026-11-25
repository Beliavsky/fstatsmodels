! SPDX-License-Identifier: MIT
! Student-t linear regression by maximum likelihood.
! Independent implementation of the likelihood in
! statsmodels.miscmodels.tmodel.TLinearModel (Python statsmodels 0.14.6).
! No statsmodels Python source has been copied.
module statsmodels_tmodel
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols, add_constant
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=3.1415926535897932384626433832795_dp
    public :: student_t_regression_fit, student_t_regression_results
    public :: student_t_regression_loglike_score, student_t_regression_information

    type :: student_t_regression_results
        !! ML Student-t errors with E[Y|X]=X beta when degrees of freedom > 1.
        real(dp), allocatable :: params(:)        !! [beta, df, scale], or [beta, scale] if df fixed
        real(dp), allocatable :: bse(:)           !! Observed-information standard errors
        real(dp), allocatable :: cov_params(:,:)  !! Inverse observed information, natural parameters
        real(dp), allocatable :: zvalues(:)       !! Asymptotic normal Wald z statistics
        real(dp), allocatable :: pvalues(:)       !! Two-sided normal p-values
        real(dp), allocatable :: fittedvalues(:)  !! Linear predictions at training design
        real(dp), allocatable :: resid(:)         !! Observed minus predicted location
        real(dp), allocatable :: weights(:)       !! (df+1)/(df+(resid/scale)**2)
        real(dp) :: df=0.0_dp                    !! Estimated or fixed degrees of freedom
        real(dp) :: scale=0.0_dp                 !! Student-t scale, NOT residual std deviation
        real(dp) :: llf=0.0_dp                   !! Maximized log likelihood
        real(dp) :: aic=0.0_dp                   !! -2*llf+2*number of free parameters
        real(dp) :: bic=0.0_dp                   !! -2*llf+log(n)*number of free parameters
        real(dp) :: gradient_inf_norm=0.0_dp     !! Score max norm in log(df),log(scale) coordinates
        integer :: nobs=0                       !! Observations
        integer :: nregressors=0                 !! Regression coefficients including constant
        integer :: iterations=0                  !! BFGS steps
        integer :: status=1                      !! 0=success; 1=invalid; 2=nonconverged; 3=singular info
        logical :: converged=.false.             !! Optimization convergence
        logical :: df_fixed=.false.              !! True if fixed_df was supplied
        logical :: inserted_intercept=.false.    !! True if a constant was prepended
        character(len=160) :: message='Not fitted' !! Diagnostic
    contains
        procedure :: predict => student_t_regression_predict
    end type student_t_regression_results

contains

    function student_t_regression_fit(y,x,fixed_df,add_intercept,max_iter,tol,start_params) result(fit)
        !! Fit regression with iid Student-t errors, estimating df unless fixed_df is passed.
        real(dp), intent(in) :: y(:)                     !! Observations (n)
        real(dp), intent(in) :: x(:,:)                   !! Exogenous design (n,k), no automatic constant
        real(dp), intent(in), optional :: fixed_df      !! Positive fixed degrees of freedom
        logical, intent(in), optional :: add_intercept  !! Insert constant column when needed
        integer, intent(in), optional :: max_iter       !! Maximum BFGS iterations, default 600
        real(dp), intent(in), optional :: tol           !! Score tolerance, default 2e-6
        real(dp), intent(in), optional :: start_params(:) !! Initial natural params [beta,df,scale] or [beta,scale]
        type(student_t_regression_results) :: fit       !! Estimated coefficients and inference
        type(regression_results) :: ols_fit
        real(dp), allocatable :: xd(:,:), u(:), nat(:), cov(:,:), information(:,:), &
            score(:), r(:)
        real(dp) :: df0,scale0,tolerance,ll,gnorm
        integer :: n,k,m,cap,j,invstat
        logical :: ok,valid,make_const,polished

        n=size(y)
        fit%nobs=n
        fit%message='Need finite y, full-rank X, with n>number of free parameters'
        if (n<5 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        xd=x
        if (make_const) then
            xd=add_constant(x)
            fit%inserted_intercept=size(xd,2)>size(x,2)
        end if
        k=size(xd,2)
        fit%nregressors=k
        fit%df_fixed=present(fixed_df)
        m=k+2
        if (fit%df_fixed) m=k+1
        if (n<=m) return
        df0=5.0_dp
        if (present(fixed_df)) then
            if (.not.ieee_is_finite(fixed_df)) return
            if (fixed_df<=0.0_dp) return
            df0=fixed_df
        end if
        cap=600
        if (present(max_iter)) cap=max_iter
        tolerance=2.0e-6_dp
        if (present(tol)) tolerance=tol
        if (cap<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        ols_fit=ols(y,xd)
        if (ols_fit%status/=0 .or. ols_fit%rank/=k) then
            fit%message='Full-column-rank X is required for identifiable coefficients'
            return
        end if
        scale0=sqrt(max(ols_fit%ssr/real(max(n-k,1),dp),1.0e-12_dp))
        allocate(nat(m),u(m))
        nat(:k)=ols_fit%params
        if (fit%df_fixed) then
            nat(k+1)=scale0
        else
            nat(k+1)=df0
            nat(k+2)=scale0
        end if
        if (present(start_params)) then
            if (size(start_params)/=m) then
                fit%message='start_params has wrong length'
                return
            end if
            if (.not.all(ieee_is_finite(start_params))) return
            nat=start_params
        end if
        if (nat(m)<=0.0_dp) return
        if (.not.fit%df_fixed) then
            if (nat(k+1)<=0.0_dp) return
        end if
        u=nat
        if (.not.fit%df_fixed) u(k+1)=log(nat(k+1))
        u(m)=log(nat(m))
        call optimize(y,xd,fit%df_fixed,df0,u,cap,tolerance,fit%iterations,gnorm,ok)
        call polish_newton(y,xd,fit%df_fixed,df0,u,tolerance,gnorm,polished)
        ok=ok.or.polished
        fit%gradient_inf_norm=gnorm
        fit%converged=ok
        if (.not.ok) then
            fit%status=2
            fit%message='BFGS/Newton did not converge; try more iterations or another start'
            return
        end if
        call natural_parameters(u,fit%df_fixed,df0,nat)
        if (fit%df_fixed) then
            call student_t_regression_loglike_score(y,xd,nat,ll,score,valid,fixed_df=df0)
            if (.not.valid) then
                fit%status=3;fit%message='Likelihood evaluation failed at solution'
                return
            end if
            call student_t_regression_information(y,xd,nat,information,valid,fixed_df=df0)
        else
            call student_t_regression_loglike_score(y,xd,nat,ll,score,valid)
            if (.not.valid) then
                fit%status=3;fit%message='Likelihood evaluation failed at solution'
                return
            end if
            call student_t_regression_information(y,xd,nat,information,valid)
        end if
        if (.not.valid) then
            fit%status=3;fit%message='Information could not be evaluated'
            return
        end if
        allocate(cov(m,m))
        call inverse_information(information,cov,invstat)
        if (invstat/=linalg_status_success) then
            fit%status=3;fit%message='Observed information is not positive definite'
            return
        end if
        fit%params=nat
        fit%cov_params=cov
        fit%bse=[(sqrt(max(cov(j,j),0.0_dp)),j=1,m)]
        fit%zvalues=nat/max(fit%bse,1.0e-300_dp)
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        fit%df=df0
        if (.not.fit%df_fixed) fit%df=nat(k+1)
        fit%scale=nat(m)
        fit%fittedvalues=matmul(xd,nat(:k))
        fit%resid=y-fit%fittedvalues
        r=fit%resid/fit%scale
        fit%weights=(fit%df+1.0_dp)/(fit%df+r*r)
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        fit%status=0
        fit%message='Converged'
    end function student_t_regression_fit

    subroutine student_t_regression_loglike_score(y,x,params,llf,score,valid,fixed_df)
        !! Full log likelihood and analytic score, in ORIGINAL df/scale units.
        real(dp), intent(in) :: y(:)             !! Observations, n
        real(dp), intent(in) :: x(:,:)           !! Design, (n,k)
        real(dp), intent(in) :: params(:)        !! [beta,df,scale] or [beta,scale]
        real(dp), intent(out) :: llf             !! Summed Student-t log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! Score in natural parameterization
        logical, intent(out) :: valid           !! Inputs and evaluation were valid
        real(dp), intent(in), optional :: fixed_df !! If provided, fixed degrees of freedom, >0
        real(dp), allocatable :: full_score(:)
        integer :: k,m
        real(dp) :: nu,scale
        k=size(x,2);m=k+2
        if (present(fixed_df)) m=k+1
        allocate(score(m));score=0.0_dp
        llf=0.0_dp;valid=.false.
        if (.not.inputs_valid(y,x,params,fixed_df)) return
        nu=params(k+1)
        if (present(fixed_df)) nu=fixed_df
        scale=params(m)
        allocate(full_score(k+2))
        call evaluate_core(y,x,params(:k),nu,scale,llf,full_score,valid)
        if (.not.valid) return
        score(:k)=full_score(:k)
        if (present(fixed_df)) then
            score(m)=full_score(k+2)
        else
            score(k+1:)=full_score(k+1:)
        end if
    end subroutine student_t_regression_loglike_score

    subroutine student_t_regression_information(y,x,params,information,valid,fixed_df)
        !! Observed NEGATIVE Hessian wrt the original parameters.
        real(dp), intent(in) :: y(:)                   !! Response, n
        real(dp), intent(in) :: x(:,:)                 !! Regressors, (n,k)
        real(dp), intent(in) :: params(:)              !! [beta,df,scale] or [beta,scale]
        real(dp), allocatable, intent(out) :: information(:,:) !! Symmetric negative Hessian
        logical, intent(out) :: valid                 !! Whether inputs are valid
        real(dp), intent(in), optional :: fixed_df    !! If fixed, >0
        real(dp), allocatable :: full_info(:,:),score(:)
        real(dp) :: ll,nu,s
        integer :: k,m
        k=size(x,2);m=k+2
        if (present(fixed_df)) m=k+1
        allocate(information(m,m));information=0.0_dp
        valid=.false.
        if (.not.inputs_valid(y,x,params,fixed_df)) return
        nu=params(k+1)
        if (present(fixed_df)) nu=fixed_df
        s=params(m)
        allocate(full_info(k+2,k+2),score(k+2))
        call evaluate_core(y,x,params(:k),nu,s,ll,score,valid,full_info)
        if (.not.valid) return
        information(:k,:k)=full_info(:k,:k)
        if (present(fixed_df)) then
            information(:k,k+1)=full_info(:k,k+2)
            information(k+1,:k)=full_info(k+2,:k)
            information(k+1,k+1)=full_info(k+2,k+2)
        else
            information=full_info
        end if
    end subroutine student_t_regression_information

    logical function inputs_valid(y,x,params,fixed_df) result(valid)
        real(dp), intent(in) :: y(:)                !! Response
        real(dp), intent(in) :: x(:,:)              !! Design
        real(dp), intent(in) :: params(:)           !! Natural parameter vector
        real(dp), intent(in), optional :: fixed_df !! Positive df when supplied
        integer :: k,m
        k=size(x,2)
        m=k+2
        if (present(fixed_df)) m=k+1
        valid=.false.
        if (size(y)<1.or.k<1.or.size(x,1)/=size(y).or.size(params)/=m) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(params))) return
        if (params(m)<=0.0_dp) return
        if (present(fixed_df)) then
            if (.not.ieee_is_finite(fixed_df)) return
            if (fixed_df<=0.0_dp) return
        else
            if (params(k+1)<=0.0_dp) return
        end if
        valid=.true.
    end function inputs_valid

    subroutine evaluate_core(y,x,beta,nu,s,ll,score,valid,info)
        !! Derivatives of Student-t logpdf, using q=((y-X*beta)/s)^2.
        real(dp), intent(in) :: y(:)              !! Response
        real(dp), intent(in) :: x(:,:)            !! Design
        real(dp), intent(in) :: beta(:)           !! Location coefficients
        real(dp), intent(in) :: nu                !! Degrees of freedom, >0
        real(dp), intent(in) :: s                 !! Student-t scale, >0
        real(dp), intent(out) :: ll               !! Full likelihood
        real(dp), intent(out) :: score(:)         !! Original-scale score, k+2
        logical, intent(out) :: valid            !! Whether calculation is finite
        real(dp), intent(out), optional :: info(:,:) !! Observed neg Hessian, (k+2,k+2)
        real(dp) :: r,q,d,a,xc,sc_beta,sc_s,sc_df,term, c,tri
        integer :: i,j,l,k
        valid=.false.;ll=0.0_dp;score=0.0_dp
        if (present(info)) info=0.0_dp
        k=size(beta)
        if (nu<=0.0_dp.or.s<=0.0_dp) return
        if (.not.ieee_is_finite(nu).or..not.ieee_is_finite(s)) return
        if (.not.all(ieee_is_finite(beta))) return
        if (size(score)/=k+2) return
        if (present(info)) then
            if (size(info,1)/=k+2.or.size(info,2)/=k+2) return
        end if
        a=nu+1.0_dp
        c=log_gamma(0.5_dp*a)-log_gamma(0.5_dp*nu)-0.5_dp*log(nu*pi)-log(s)
        ll=real(size(y),dp)*c
        tri=0.0_dp
        if (present(info)) tri=0.25_dp*(trigamma_pos(0.5_dp*a)-trigamma_pos(0.5_dp*nu))
        do i=1,size(y)
            r=y(i)-dot_product(x(i,:),beta)
            q=(r/s)**2
            d=nu+q
            if (.not.ieee_is_finite(q)) return
            ll=ll-0.5_dp*a*log(1.0_dp+q/nu)
            sc_beta=a*r/(s*s*d)
            sc_df=0.5_dp*(digamma_pos(0.5_dp*a)-digamma_pos(0.5_dp*nu)-1.0_dp/nu &
                -log(1.0_dp+q/nu)+a*q/(nu*d))
            sc_s=(-1.0_dp+a*q/d)/s
            score(:k)=score(:k)+sc_beta*x(i,:)
            score(k+1)=score(k+1)+sc_df
            score(k+2)=score(k+2)+sc_s
            if (present(info)) then
                do j=1,k
                    do l=1,k
                        info(j,l)=info(j,l)+a*(nu-q)/(s*s*d*d)*x(i,j)*x(i,l)
                    end do
                    info(j,k+1)=info(j,k+1)+r*(1.0_dp-q)/(s*s*d*d)*x(i,j)
                    info(j,k+2)=info(j,k+2)+2.0_dp*a*nu*r/(s**3*d*d)*x(i,j)
                end do
                term=tri+0.5_dp/(nu*nu)+0.5_dp*(q/(nu*d)-q/(nu*nu*d)-a*q/(nu*d*d))
                info(k+1,k+1)=info(k+1,k+1)-term
                info(k+1,k+2)=info(k+1,k+2)+q*(1.0_dp-q)/(s*d*d)
                info(k+2,k+2)=info(k+2,k+2)+(-1.0_dp+a*q/d+2.0_dp*a*nu*q/(d*d))/(s*s)
            end if
        end do
        if (present(info)) then
            info(k+1,:k)=info(:k,k+1)
            info(k+2,:k)=info(:k,k+2)
            info(k+2,k+1)=info(k+1,k+2)
        end if
        valid=ieee_is_finite(ll).and.all(ieee_is_finite(score))
        if (present(info)) valid=valid.and.all(ieee_is_finite(info))
    end subroutine evaluate_core

    pure real(dp) function digamma_pos(x) result(psi)
        !! Digamma for x>0 via recurrence and Bernoulli asymptotic expansion.
        real(dp), intent(in) :: x       !! Positive argument
        real(dp) :: t,u
        t=x;psi=0.0_dp
        do while(t<10.0_dp)
            psi=psi-1.0_dp/t
            t=t+1.0_dp
        end do
        u=1.0_dp/(t*t)
        psi=psi+log(t)-0.5_dp/t-u*(1.0_dp/12.0_dp-u*(1.0_dp/120.0_dp &
            -u*(1.0_dp/252.0_dp-u*(1.0_dp/240.0_dp-5.0_dp*u/660.0_dp))))
    end function digamma_pos

    pure real(dp) function trigamma_pos(x) result(psi)
        !! Trigamma for x>0, recurrence and Bernoulli expansion.
        real(dp), intent(in) :: x       !! Positive argument
        real(dp) :: t,u
        t=x;psi=0.0_dp
        do while(t<10.0_dp)
            psi=psi+1.0_dp/(t*t)
            t=t+1.0_dp
        end do
        u=1.0_dp/(t*t)
        psi=psi+1.0_dp/t+0.5_dp*u+u/t*(1.0_dp/6.0_dp-u*(1.0_dp/30.0_dp &
            -u*(1.0_dp/42.0_dp-u*(1.0_dp/30.0_dp-5.0_dp*u/66.0_dp))))
    end function trigamma_pos

    subroutine natural_parameters(u,isfixed,df,nat)
        !! Map log(df) and log(scale) coordinates to natural parameters.
        real(dp), intent(in) :: u(:)       !! Internal unconstrained parameter vector
        logical, intent(in) :: isfixed    !! Is df fixed?
        real(dp), intent(in) :: df         !! Value if fixed
        real(dp), intent(out) :: nat(:)    !! Original-parameter vector
        integer :: k,m
        m=size(u)
        k=m-2
        if (isfixed) k=m-1
        nat=u
        if (.not.isfixed) nat(k+1)=exp(u(k+1))
        nat(m)=exp(u(m))
    end subroutine natural_parameters

    subroutine evaluate_eta(y,x,isfixed,df,u,ll,score,valid,information)
        !! Transform likelihood derivatives from natural to log(df), log(scale).
        real(dp), intent(in) :: y(:)          !! Response
        real(dp), intent(in) :: x(:,:)        !! Regression design
        logical, intent(in) :: isfixed       !! Fixed degrees of freedom
        real(dp), intent(in) :: df           !! Fixed df if relevant
        real(dp), intent(in) :: u(:)         !! Internal [beta, log(df), log(scale)]
        real(dp), intent(out) :: ll          !! Log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! Score in internal coordinates
        logical, intent(out) :: valid       !! Evaluation successful
        real(dp), allocatable, intent(out), optional :: information(:,:) !! Negative internal Hessian
        real(dp), allocatable :: nat(:),raw_score(:),raw_info(:,:),jac(:)
        integer :: m,k,i,j
        m=size(u);k=size(x,2)
        allocate(nat(m),jac(m),score(m))
        score=0.0_dp;ll=0.0_dp;valid=.false.
        if (present(information)) then
            allocate(information(m,m));information=0.0_dp
        end if
        if (.not.all(ieee_is_finite(u))) return
        if (u(m)<-18.0_dp.or.u(m)>18.0_dp) return
        if (.not.isfixed) then
            if (u(k+1)<-3.0_dp.or.u(k+1)>log(500.0_dp)) return
        end if
        call natural_parameters(u,isfixed,df,nat)
        if (isfixed) then
            call student_t_regression_loglike_score(y,x,nat,ll,raw_score,valid,fixed_df=df)
            if (present(information).and.valid) then
                call student_t_regression_information(y,x,nat,raw_info,valid,fixed_df=df)
            end if
        else
            call student_t_regression_loglike_score(y,x,nat,ll,raw_score,valid)
            if (present(information).and.valid) then
                call student_t_regression_information(y,x,nat,raw_info,valid)
            end if
        end if
        if (.not.valid) return
        jac=1.0_dp
        if (.not.isfixed) jac(k+1)=nat(k+1)
        jac(m)=nat(m)
        score=jac*raw_score
        if (present(information)) then
            do j=1,m
                do i=1,m
                    information(i,j)=jac(i)*raw_info(i,j)*jac(j)
                end do
            end do
            if (.not.isfixed) information(k+1,k+1)=information(k+1,k+1)-score(k+1)
            information(m,m)=information(m,m)-score(m)
        end if
        valid=all(ieee_is_finite(score))
        if (present(information)) valid=valid.and.all(ieee_is_finite(information))
    end subroutine evaluate_eta

    subroutine optimize(y,x,isfixed,df,u,maxit,tolerance,iterations,gradnorm,success)
        !! BFGS minimization of negative log likelihood with Armijo backtracking.
        real(dp), intent(in) :: y(:)           !! Response
        real(dp), intent(in) :: x(:,:)         !! Design
        logical, intent(in) :: isfixed        !! Fixed df?
        real(dp), intent(in) :: df             !! Fixed df
        real(dp), intent(inout) :: u(:)        !! Initial / converged transformed parameters
        integer, intent(in) :: maxit           !! BFGS iteration budget
        real(dp), intent(in) :: tolerance      !! Gradient infinity norm target
        integer, intent(out) :: iterations    !! Accepted steps
        real(dp), intent(out) :: gradnorm      !! Final score max norm
        logical, intent(out) :: success       !! Converged within tolerance
        real(dp), allocatable :: h(:,:),identity(:,:),direction(:),g(:),gnew(:), &
            score(:),newscore(:),trial(:),stepvec(:),delta(:),transform(:,:)
        real(dp) :: ll,newll,step,deriv,ys,rho
        integer :: m,it,j,ls
        logical :: valid,trial_valid,accepted
        m=size(u)
        allocate(h(m,m),identity(m,m))
        identity=0.0_dp
        do j=1,m
            identity(j,j)=1.0_dp
        end do
        h=identity
        iterations=0;success=.false.
        call evaluate_eta(y,x,isfixed,df,u,ll,score,valid)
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
            deriv=dot_product(g,direction)
            if (.not.ieee_is_finite(deriv).or.deriv>=-1.0e-12_dp*max(1.0_dp,dot_product(g,g))) then
                direction=-g
                deriv=-dot_product(g,g)
                h=identity
            end if
            step=1.0_dp;accepted=.false.
            do ls=1,60
                trial=u+step*direction
                call evaluate_eta(y,x,isfixed,df,trial,newll,newscore,trial_valid)
                if (trial_valid) then
                    if (-newll<=-ll+1.0e-4_dp*step*deriv) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                success=gradnorm<=max(1.0e-5_dp,5.0_dp*tolerance)
                return
            end if
            gnew=-newscore
            stepvec=trial-u
            delta=gnew-g
            ys=dot_product(stepvec,delta)
            if (ys>1.0e-14_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                transform=identity-rho*spread(stepvec,2,m)*spread(delta,1,m)
                h=matmul(transform,matmul(h,transpose(transform)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                h=identity
            end if
            u=trial;ll=newll;g=gnew;iterations=it
        end do
        gradnorm=maxval(abs(g))
        success=gradnorm<=max(1.0e-5_dp,5.0_dp*tolerance)
    end subroutine optimize

    subroutine polish_newton(y,x,isfixed,df,u,tolerance,gradnorm,success)
        !! Damped Newton scoring using exact transformed Hessian near an optimum.
        real(dp), intent(in) :: y(:)             !! Response
        real(dp), intent(in) :: x(:,:)           !! Design
        logical, intent(in) :: isfixed          !! Fixed df flag
        real(dp), intent(in) :: df               !! Fixed df value
        real(dp), intent(inout) :: u(:)          !! Transformed parameter estimate
        real(dp), intent(in) :: tolerance       !! Score convergence criterion
        real(dp), intent(out) :: gradnorm       !! Final max absolute score
        logical, intent(out) :: success         !! Iterations converged
        real(dp), allocatable :: information(:,:),l(:,:),score(:),v(:),direction(:), &
            trial(:),trialscore(:)
        real(dp) :: ll,newll,step,slope
        logical :: valid,trial_valid,accepted
        integer :: it,m,i,istat,ls
        m=size(u)
        allocate(l(m,m),v(m),direction(m))
        success=.false.
        do it=1,35
            call evaluate_eta(y,x,isfixed,df,u,ll,score,valid,information)
            if (.not.valid) return
            gradnorm=maxval(abs(score))
            if (gradnorm<=tolerance) then
                success=.true.
                return
            end if
            call cholesky_lower(information,l,istat)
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
            step=1.0_dp;accepted=.false.
            do ls=1,45
                trial=u+step*direction
                call evaluate_eta(y,x,isfixed,df,trial,newll,trialscore,trial_valid)
                if (trial_valid) then
                    if (newll>=ll+1.0e-7_dp*step*slope .or. &
                        (newll>=ll-1.0e-12_dp*max(1.0_dp,abs(ll)).and. &
                        maxval(abs(trialscore))<0.5_dp*gradnorm)) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) return
            u=trial
        end do
        call evaluate_eta(y,x,isfixed,df,u,ll,score,valid)
        if (.not.valid) return
        gradnorm=maxval(abs(score))
        success=gradnorm<=tolerance
    end subroutine polish_newton

    subroutine inverse_information(info,cov,status)
        !! Invert positive-definite observed information by Cholesky solves.
        real(dp), intent(in) :: info(:,:)      !! Observed negative Hessian (m,m)
        real(dp), intent(out) :: cov(:,:)      !! Matrix inverse (m,m)
        integer, intent(out) :: status       !! Factorization status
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

    function student_t_regression_predict(self,x) result(pred)
        !! Predict conditional location X beta at new input rows.
        class(student_t_regression_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: x(:,:)          !! Prediction design
        real(dp), allocatable :: pred(:)       !! Linear predictor
        integer :: k
        if (self%status/=0) error stop 'student_t_regression_predict: fit was not successful'
        k=self%nregressors
        if (self%inserted_intercept.and.size(x,2)==k-1) then
            pred=self%params(1)+matmul(x,self%params(2:k))
        else if (size(x,2)==k) then
            pred=matmul(x,self%params(:k))
        else
            error stop 'student_t_regression_predict: predictor width differs from fit'
        end if
    end function student_t_regression_predict
end module statsmodels_tmodel
