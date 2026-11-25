! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.discrete.truncated_model.
! TruncatedLFNegativeBinomialP, for NB-1 (p=1) and NB-2 (p=2).
! No Python/statsmodels source code is copied.
module statsmodels_truncated_negbin
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_beta, only : betainc
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_regression, only : add_constant, ols, regression_results
    use statsmodels_truncated_poisson, only : truncated_poisson_fit, truncated_poisson_results
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    public :: truncated_negbin_fit, truncated_negbin_results
    public :: truncated_negbin_loglike_score, truncated_negbin_information
    public :: truncated_negbin_probabilities

    type :: truncated_negbin_results
        !! Left-truncated generalized negative-binomial regression, NB-1 / NB-2.
        real(dp), allocatable :: params(:)         !! Fitted [beta(k), alpha], alpha > 0
        real(dp), allocatable :: bse(:)            !! Observed-information MLE standard errors
        real(dp), allocatable :: cov_params(:,:)   !! Inverse observed information, raw alpha scale
        real(dp), allocatable :: zvalues(:)        !! Coefficients divided by their standard errors
        real(dp), allocatable :: pvalues(:)        !! Two-sided normal approximation
        real(dp), allocatable :: fittedvalues(:)   !! E[Y|Y>t,X] (n)
        real(dp), allocatable :: variance_trunc(:) !! Var[Y|Y>t,X] (n)
        real(dp), allocatable :: main_mean(:)      !! Untruncated mean mu (n)
        real(dp), allocatable :: resid_response(:) !! y - conditional mean (n)
        real(dp) :: alpha=0.0_dp                   !! NB-P dispersion, Var(Y)=mu+alpha*mu**p
        real(dp) :: llf=0.0_dp                     !! Conditional truncated log likelihood
        real(dp) :: aic=0.0_dp                     !! -2llf + 2(k+1)
        real(dp) :: bic=0.0_dp                     !! -2llf + log(n)(k+1)
        real(dp) :: gradient_inf_norm=0.0_dp       !! Maximum score / n, internal log-alpha scale
        integer :: p=2                            !! 1: NB-1; 2: NB-2
        integer :: truncation=0                   !! Integer t, Y must exceed t
        integer :: nobs=0                         !! Number of observations included in fit
        integer :: n_exog=0                       !! Number of coefficient columns (intercept included)
        integer :: df_model=0                     !! Number of columns excluding constant
        integer :: df_resid=0                     !! nobs - (k+1)
        integer :: iterations=0                   !! Accepted BFGS steps
        integer :: status=1                       !! 0 success; 1 invalid; 2 nonconverged; 3 singular
        logical :: converged=.false.              !! Optimizer converged
        logical :: inserted_intercept=.false.     !! Automatically inserted a leading constant
        character(len=160) :: message='Not fitted' !! Diagnostic
    contains
        procedure :: predict => truncated_negbin_predict
        procedure :: predict_main => truncated_negbin_predict_main
        procedure :: variance => truncated_negbin_variance
        procedure :: predict_prob => truncated_negbin_predict_prob
    end type truncated_negbin_results
contains
    function truncated_negbin_fit(y,x,p,truncation,offset,exposure,add_intercept,start_params,max_iter,tol) result(fit)
        !! Maximum likelihood for observations known to satisfy Y > truncation.
        integer, intent(in) :: y(:)                    !! Nonnegative observed integer counts (n)
        real(dp), intent(in) :: x(:,:)                  !! Count regression matrix (n,k)
        integer, optional, intent(in) :: p             !! Dispersion power, 1 or 2; default 2
        integer, optional, intent(in) :: truncation    !! Integer cutoff >=0; default 0
        real(dp), optional, intent(in) :: offset(:)    !! Log mean offsets (n)
        real(dp), optional, intent(in) :: exposure(:)  !! Positive exposure multipliers (n)
        logical, optional, intent(in) :: add_intercept !! Insert a constant when missing
        real(dp), optional, intent(in) :: start_params(:) !! [beta(k), raw alpha>0]
        integer, optional, intent(in) :: max_iter      !! Maximum BFGS steps, default 300
        real(dp), optional, intent(in) :: tol          !! Maximum mean score magnitude, default 2e-8
        type(truncated_negbin_results) :: fit          !! MLE and predictions
        type(regression_results) :: rank_fit
        type(truncated_poisson_results) :: poi
        real(dp), allocatable :: design(:,:),off(:),theta(:),score(:),info(:,:),cov(:,:),mu(:)
        real(dp) :: tolerance,ll,gradnorm,mean,variance,s
        integer :: n,k,t,dispersion,itmax,i,j,istat,iterations
        logical :: ok,add_it,converged
        n=size(y);fit%nobs=n
        fit%message='Expected n>k+1, finite X, nonnegative truncation and y>truncation'
        if (n<4.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(x))) return
        dispersion=2
        if (present(p)) dispersion=p
        if (dispersion/=1.and.dispersion/=2) return
        t=0
        if (present(truncation)) t=truncation
        if (t<0.or.t>1000.or.any(y<=t)) return
        fit%p=dispersion;fit%truncation=t
        call create_offset(n,off,ok,offset,exposure)
        fit%message='Invalid offset/exposure values or shapes'
        if (.not.ok) return
        add_it=.false.
        if (present(add_intercept)) add_it=add_intercept
        design=x
        if (add_it) then
            design=add_constant(x)
            fit%inserted_intercept=(size(design,2)>size(x,2))
        end if
        k=size(design,2)
        fit%n_exog=k;fit%df_model=k;fit%df_resid=n-k-1
        fit%message='Need n > k+1 and a full-rank design matrix'
        if (n<=k+1) return
        rank_fit=ols(real(y,dp),design)
        if (rank_fit%status/=0.or.rank_fit%rank/=k) return
        do j=1,k
            if (maxval(abs(design(:,j)-design(1,j)))<=1.0e-12_dp*max(1.0_dp,abs(design(1,j)))) then
                fit%df_model=k-1
                exit
            end if
        end do
        itmax=300
        if (present(max_iter)) itmax=max_iter
        tolerance=2.0e-8_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be positive and finite'
        if (itmax<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(theta(k+1))
        theta=0.0_dp
        theta(k+1)=log(0.35_dp)
        if (present(start_params)) then
            fit%message='start_params must be k+1 finite elements with positive alpha'
            if (size(start_params)/=k+1) return
            if (.not.all(ieee_is_finite(start_params))) return
            if (start_params(k+1)<=0.0_dp) return
            theta(1:k)=start_params(1:k)
            theta(k+1)=log(start_params(k+1))
        else
            poi=truncated_poisson_fit(y,design,truncation=t,offset=off,max_iter=100)
            if (poi%status==0) then
                theta(1:k)=poi%params
            else
                do j=1,k
                    if (maxval(abs(design(:,j)-design(1,j)))<1.0e-12_dp) then
                        if (abs(design(1,j))>1.0e-12_dp) then
                            theta(j)=(log(max(0.5_dp,real(sum(y),dp)/real(n,dp)-real(t,dp))) &
                                -sum(off)/real(n,dp))/design(1,j)
                        end if
                        exit
                    end if
                end do
            end if
        end if
        fit%message='Initial NB-P likelihood is invalid'
        call evaluate(y,design,off,theta,dispersion,t,ll,score,ok)
        if (.not.ok) return
        call optimize(y,design,off,theta,dispersion,t,itmax,tolerance,iterations,gradnorm,converged)
        fit%iterations=iterations
        fit%gradient_inf_norm=gradnorm
        fit%message='NB-P BFGS optimization did not converge'
        if (.not.converged) then
            fit%status=2
            return
        end if
        call polish_newton(y,design,off,theta,dispersion,t,tolerance,gradnorm,converged)
        fit%gradient_inf_norm=gradnorm
        fit%message='NB-P Newton refinement failed'
        if (.not.converged) then
            fit%status=2
            return
        end if
        call evaluate(y,design,off,theta,dispersion,t,ll,score,ok)
        if (.not.ok) then
            fit%status=2
            return
        end if
        call observed_information(y,design,off,theta,dispersion,t,info,ok)
        fit%message='Nonpositive or singular NB-P observed information'
        if (.not.ok) then
            fit%status=3
            return
        end if
        allocate(cov(k+1,k+1))
        call inverse_spd(info,cov,istat)
        if (istat/=0) then
            fit%status=3
            return
        end if
        fit%alpha=exp(theta(k+1))
        fit%params=[theta(1:k),fit%alpha]
        ! Delta-method covariance transform from log(alpha) to alpha.
        cov(:,k+1)=cov(:,k+1)*fit%alpha
        cov(k+1,:)=cov(k+1,:)*fit%alpha
        fit%cov_params=cov
        allocate(fit%bse(k+1))
        do j=1,k+1
            fit%bse(j)=sqrt(cov(j,j))
        end do
        fit%zvalues=fit%params/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        mu=exp(matmul(design,theta(1:k))+off)
        allocate(fit%fittedvalues(n),fit%variance_trunc(n))
        do i=1,n
            call conditional_moments(mu(i),fit%alpha,dispersion,t,mean,variance,ok)
            if (.not.ok) then
                fit%status=2
                fit%message='Invalid truncated NB-P conditional moments'
                return
            end if
            fit%fittedvalues(i)=mean
            fit%variance_trunc(i)=variance
        end do
        fit%main_mean=mu
        fit%resid_response=real(y,dp)-fit%fittedvalues
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(k+1,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(k+1,dp)
        fit%status=0;fit%converged=.true.;fit%message='Converged'
    end function truncated_negbin_fit

    subroutine truncated_negbin_loglike_score(y,x,params,llf,score,valid,p,truncation,offset,exposure)
        !! Conditional log likelihood and exact score with respect to raw alpha.
        integer, intent(in) :: y(:)                   !! Observed counts (n)
        real(dp), intent(in) :: x(:,:)                 !! Design (n,k)
        real(dp), intent(in) :: params(:)              !! [regression coefficients(k), alpha]
        real(dp), intent(out) :: llf                   !! Conditional log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! Raw parameter gradient (k+1)
        logical, intent(out) :: valid                 !! True when calculation valid
        integer, optional, intent(in) :: p            !! 1 or 2, default 2
        integer, optional, intent(in) :: truncation   !! Left integer cutoff, default 0
        real(dp), optional, intent(in) :: offset(:)   !! Log offsets (n)
        real(dp), optional, intent(in) :: exposure(:) !! Positive multipliers (n)
        real(dp), allocatable :: off(:),theta(:)
        integer :: n,k,dispersion,t
        n=size(y);k=size(x,2)
        allocate(score(k+1));score=0.0_dp;llf=0.0_dp;valid=.false.
        if (n<1.or.size(x,1)/=n.or.size(params)/=k+1.or.k<1) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        if (params(k+1)<=0.0_dp) return
        dispersion=2
        if (present(p)) dispersion=p
        if (dispersion/=1.and.dispersion/=2) return
        t=0
        if (present(truncation)) t=truncation
        if (t<0.or.t>1000.or.any(y<=t)) return
        call create_offset(n,off,valid,offset,exposure)
        if (.not.valid) return
        theta=[params(1:k),log(params(k+1))]
        call evaluate(y,x,off,theta,dispersion,t,llf,score,valid)
        score(k+1)=score(k+1)/params(k+1)
    end subroutine truncated_negbin_loglike_score

    subroutine truncated_negbin_information(y,x,params,information,valid,p,truncation,offset,exposure)
        !! Observed -Hessian, including alpha; raw parameterization [beta,alpha].
        integer, intent(in) :: y(:)                       !! Observed counts (n)
        real(dp), intent(in) :: x(:,:)                     !! Design (n,k)
        real(dp), intent(in) :: params(:)                  !! [beta(k), alpha]
        real(dp), allocatable, intent(out) :: information(:,:) !! Observed information (k+1,k+1)
        logical, intent(out) :: valid                     !! True when calculation valid
        integer, optional, intent(in) :: p                !! Dispersion power
        integer, optional, intent(in) :: truncation       !! Left cutoff
        real(dp), optional, intent(in) :: offset(:)       !! Log offsets (n)
        real(dp), optional, intent(in) :: exposure(:)     !! Positive multipliers (n)
        real(dp), allocatable :: off(:),theta(:),internal(:,:),score(:)
        real(dp) :: ll,a
        integer :: k,n,dispersion,t
        k=size(x,2);n=size(y)
        allocate(information(k+1,k+1));information=0.0_dp;valid=.false.
        if (size(x,1)/=n.or.n<1.or.size(params)/=k+1.or.k<1) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        a=params(k+1)
        if (a<=0.0_dp) return
        t=0
        if (present(truncation)) t=truncation
        dispersion=2
        if (present(p)) dispersion=p
        if (t<0.or.t>1000.or.any(y<=t).or.(dispersion/=1.and.dispersion/=2)) return
        call create_offset(n,off,valid,offset,exposure)
        if (.not.valid) return
        theta=[params(1:k),log(a)]
        call evaluate(y,x,off,theta,dispersion,t,ll,score,valid)
        if (.not.valid) return
        call observed_information(y,x,off,theta,dispersion,t,internal,valid)
        if (.not.valid) return
        information=internal
        information(:,k+1)=internal(:,k+1)/a
        information(k+1,:)=internal(k+1,:)/a
        information(k+1,k+1)=(internal(k+1,k+1)+score(k+1))/(a*a)
    end subroutine truncated_negbin_information

    function truncated_negbin_probabilities(x,params,counts,p,truncation,offset,exposure,valid) result(prob)
        !! Conditional NB-P probability matrix n-by-size(counts).
        real(dp), intent(in) :: x(:,:)                   !! New design (n,k)
        real(dp), intent(in) :: params(:)                !! [beta(k), alpha]
        integer, intent(in) :: counts(:)                 !! Requested count values
        integer, optional, intent(in) :: p               !! 1 or 2, default 2
        integer, optional, intent(in) :: truncation      !! Left cutoff >=0
        real(dp), optional, intent(in) :: offset(:)      !! Log offsets (n)
        real(dp), optional, intent(in) :: exposure(:)    !! Positive multipliers (n)
        logical, optional, intent(out) :: valid          !! True if successful
        real(dp), allocatable :: prob(:,:)               !! Conditional count probabilities
        real(dp), allocatable :: off(:),eta(:)
        real(dp) :: mu,r,z,tail,alpha,logpmf,dummy1,dummy2
        integer :: n,k,t,dispersion,i,j
        logical :: ok
        n=size(x,1);k=size(x,2)
        allocate(prob(n,size(counts)));prob=0.0_dp
        if (present(valid)) valid=.false.
        if (n<1.or.k<1.or.size(params)/=k+1) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        dispersion=2
        if (present(p)) dispersion=p
        t=0
        if (present(truncation)) t=truncation
        if (t<0.or.t>1000.or.(dispersion/=1.and.dispersion/=2)) return
        alpha=params(k+1)
        if (alpha<=0.0_dp) return
        call create_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        eta=matmul(x,params(1:k))+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(abs(eta)>600.0_dp)) return
        do i=1,n
            mu=exp(eta(i))
            r=mu**(2-dispersion)/alpha
            if (.not.ieee_is_finite(r).or.r<=0.0_dp) return
            z=mu/(r+mu)
            tail=nb_tail(t,r,z)
            if (.not.ieee_is_finite(tail).or.tail<=tiny(1.0_dp)) return
            do j=1,size(counts)
                if (counts(j)<=t) cycle
                call nb_logpmf_score(counts(j),mu,r,2-dispersion,logpmf,dummy1,dummy2)
                prob(i,j)=exp(logpmf-log(tail))
            end do
        end do
        if (present(valid)) valid=.true.
    end function truncated_negbin_probabilities

    function truncated_negbin_predict_main(fit,xnew,offset,exposure,valid) result(mu)
        !! Untruncated NB-P mean, NOT conditional on survival above cutoff.
        class(truncated_negbin_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)                !! New regression design
        real(dp), optional, intent(in) :: offset(:)      !! New log offsets
        real(dp), optional, intent(in) :: exposure(:)    !! Positive exposures
        logical, optional, intent(out) :: valid          !! True on successful evaluation
        real(dp), allocatable :: mu(:)                   !! Untruncated mean
        real(dp), allocatable :: design(:,:),off(:),eta(:)
        integer :: n,k
        logical :: ok
        n=size(xnew,1);k=fit%n_exog
        allocate(mu(n));mu=0.0_dp
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params).or.n<1) return
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k));design(:,1)=1.0_dp;design(:,2:)=xnew
        else
            design=xnew
        end if
        if (size(design,2)/=k) return
        if (.not.all(ieee_is_finite(design))) return
        call create_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        eta=matmul(design,fit%params(1:k))+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(abs(eta)>600.0_dp)) return
        mu=exp(eta)
        if (present(valid)) valid=.true.
    end function truncated_negbin_predict_main

    function truncated_negbin_predict(fit,xnew,offset,exposure,valid) result(mean)
        !! Predicted conditional expectation E[Y|Y>t].
        class(truncated_negbin_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)                !! New design (nnew,k)
        real(dp), optional, intent(in) :: offset(:)      !! Log offset
        real(dp), optional, intent(in) :: exposure(:)    !! Positive exposure
        logical, optional, intent(out) :: valid          !! True when successful
        real(dp), allocatable :: mean(:)                 !! Truncated count mean
        real(dp), allocatable :: mu(:)
        real(dp) :: var
        integer :: i
        logical :: ok
        mu=fit%predict_main(xnew,offset,exposure,ok)
        mean=mu
        if (ok) then
            do i=1,size(mu)
                call conditional_moments(mu(i),fit%alpha,fit%p,fit%truncation,mean(i),var,ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) mean=0.0_dp
        if (present(valid)) valid=ok
    end function truncated_negbin_predict

    function truncated_negbin_variance(fit,xnew,offset,exposure,valid) result(variance)
        !! Conditional Var[Y|Y>t], not variance of the estimated expectation.
        class(truncated_negbin_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)                !! New design
        real(dp), optional, intent(in) :: offset(:)      !! Log offset
        real(dp), optional, intent(in) :: exposure(:)    !! Positive exposure
        logical, optional, intent(out) :: valid          !! True when successful
        real(dp), allocatable :: variance(:)             !! Truncated variance
        real(dp), allocatable :: mu(:)
        real(dp) :: mean
        integer :: i
        logical :: ok
        mu=fit%predict_main(xnew,offset,exposure,ok)
        allocate(variance(size(mu)));variance=0.0_dp
        if (ok) then
            do i=1,size(mu)
                call conditional_moments(mu(i),fit%alpha,fit%p,fit%truncation,mean,variance(i),ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) variance=0.0_dp
        if (present(valid)) valid=ok
    end function truncated_negbin_variance

    function truncated_negbin_predict_prob(fit,xnew,counts,offset,exposure,valid) result(prob)
        !! P(Y = counts | Y>t, Xnew) for requested counts.
        class(truncated_negbin_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)                !! New count design
        integer, intent(in) :: counts(:)                 !! Requested integer counts
        real(dp), optional, intent(in) :: offset(:)      !! Log offset
        real(dp), optional, intent(in) :: exposure(:)    !! Exposure multiplier
        logical, optional, intent(out) :: valid          !! True when successful
        real(dp), allocatable :: prob(:,:)               !! n-by-count probability matrix
        real(dp), allocatable :: design(:,:)
        integer :: n,k
        n=size(xnew,1);k=fit%n_exog
        if (fit%status/=0.or..not.allocated(fit%params)) then
            allocate(prob(n,size(counts)));prob=0.0_dp
            if (present(valid)) valid=.false.
            return
        end if
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(design(n,k));design(:,1)=1.0_dp;design(:,2:)=xnew
        else
            design=xnew
        end if
        prob=truncated_negbin_probabilities(design,fit%params,counts,fit%p,fit%truncation, &
            offset,exposure,valid)
    end function truncated_negbin_predict_prob

    subroutine create_offset(n,off,valid,offset,exposure)
        !! Combine log offsets and log positive exposures.
        integer, intent(in) :: n                          !! Number of rows
        real(dp), allocatable, intent(out) :: off(:)      !! Combined offset (n)
        logical, intent(out) :: valid                    !! True for valid inputs
        real(dp), optional, intent(in) :: offset(:)      !! Log offset (n)
        real(dp), optional, intent(in) :: exposure(:)    !! Positive exposure (n)
        allocate(off(n));off=0.0_dp;valid=.false.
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
    end subroutine create_offset

    pure real(dp) function nb_tail(t,r,z) result(s)
        !! Survival probability P(NB(r,z)>t), z is success/count probability.
        integer, intent(in) :: t                    !! Left truncation threshold
        real(dp), intent(in) :: r                    !! Shape > 0
        real(dp), intent(in) :: z                    !! Count probability mu/(mu+r)
        if (t<0) then
            s=1.0_dp
        else
            s=betainc(real(t+1,dp),r,z)
        end if
    end function nb_tail

    subroutine conditional_moments(mu,alpha,p,t,mean,variance,valid)
        !! NB factorial-moment tail identities for any t>=0 and p=1,2.
        real(dp), intent(in) :: mu                 !! Untruncated mean >0
        real(dp), intent(in) :: alpha              !! Positive dispersion
        integer, intent(in) :: p                   !! NB-1 or NB-2
        integer, intent(in) :: t                   !! Truncation threshold >=0
        real(dp), intent(out) :: mean              !! E[Y | Y>t]
        real(dp), intent(out) :: variance          !! Var[Y | Y>t]
        logical, intent(out) :: valid              !! True if finite moments
        real(dp) :: r,z,s,s1,s2,fac2
        mean=0.0_dp;variance=0.0_dp;valid=.false.
        if (.not.ieee_is_finite(mu).or..not.ieee_is_finite(alpha)) return
        if (mu<=0.0_dp.or.alpha<=0.0_dp.or.(p/=1.and.p/=2).or.t<0) return
        r=mu**(2-p)/alpha
        if (.not.ieee_is_finite(r).or.r<=0.0_dp) return
        z=mu/(mu+r)
        s=nb_tail(t,r,z)
        if (.not.ieee_is_finite(s).or.s<=tiny(1.0_dp)) return
        s1=nb_tail(t-1,r+1.0_dp,z)
        s2=nb_tail(t-2,r+2.0_dp,z)
        mean=mu*s1/s
        fac2=mu*mu*(1.0_dp+1.0_dp/r)*s2/s
        variance=max(0.0_dp,fac2+mean-mean*mean)
        valid=ieee_is_finite(mean).and.ieee_is_finite(variance)
    end subroutine conditional_moments

    pure subroutine nb_logpmf_score(y,mu,r,q,logpmf,score_eta,score_gamma)
        !! NB log PMF and derivatives wrt log(mu), log(alpha) at fixed p.
        integer, intent(in) :: y                    !! Nonnegative integer count
        real(dp), intent(in) :: mu                   !! Mean > 0
        real(dp), intent(in) :: r                    !! NB shape mu**q/alpha
        integer, intent(in) :: q                     !! 2-p: 0 for NB-2, 1 for NB-1
        real(dp), intent(out) :: logpmf             !! log P(Y=y)
        real(dp), intent(out) :: score_eta           !! d log PMF / d log(mu)
        real(dp), intent(out) :: score_gamma         !! d log PMF / d log(alpha)
        real(dp) :: dldr,digdiff,logratio,total
        integer :: j
        total=mu+r
        logratio=log(r/total)
        logpmf=log_gamma(real(y,dp)+r)-log_gamma(r)-log_gamma(real(y+1,dp)) &
            +r*logratio+real(y,dp)*log(mu/total)
        digdiff=0.0_dp
        do j=0,y-1
            digdiff=digdiff+1.0_dp/(r+real(j,dp))
        end do
        dldr=digdiff+logratio+1.0_dp-(r+real(y,dp))/total
        score_eta=real(y,dp)-mu*(real(y,dp)+r)/total+real(q,dp)*r*dldr
        score_gamma=-r*dldr
    end subroutine nb_logpmf_score

    subroutine evaluate(y,x,off,theta,p,t,llf,score,valid)
        !! Conditional NB-P likelihood and exact beta/log(alpha) score.
        integer, intent(in) :: y(:)                    !! Counts (n)
        real(dp), intent(in) :: x(:,:)                  !! Design (n,k)
        real(dp), intent(in) :: off(:)                  !! Combined log offset (n)
        real(dp), intent(in) :: theta(:)                !! [beta(k), log(alpha)]
        integer, intent(in) :: p                        !! NB parameterization
        integer, intent(in) :: t                        !! Count cutoff
        real(dp), intent(out) :: llf                    !! Conditional sum log likelihood
        real(dp), allocatable, intent(out) :: score(:)  !! Analytic score (k+1)
        logical, intent(out) :: valid                  !! True if evaluation valid
        real(dp), allocatable :: eta(:)
        real(dp) :: mu,r,z,alpha,tail,logpmf,se,sa,logp0,term,cdf_se,cdf_sa,pl,sl,sg
        integer :: n,k,i,j
        n=size(y);k=size(x,2)
        allocate(score(k+1));score=0.0_dp;llf=0.0_dp;valid=.false.
        if (size(x,1)/=n.or.size(off)/=n.or.size(theta)/=k+1.or.k<1) return
        if ((p/=1.and.p/=2).or.t<0.or.any(y<=t)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(theta))) return
        eta=matmul(x,theta(1:k))+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(abs(eta)>250.0_dp).or.abs(theta(k+1))>10.0_dp) return
        alpha=exp(theta(k+1))
        do i=1,n
            mu=exp(eta(i))
            r=mu**(2-p)/alpha
            if (.not.ieee_is_finite(r).or.r<=0.0_dp) return
            z=mu/(mu+r)
            tail=nb_tail(t,r,z)
            if (.not.ieee_is_finite(tail).or.tail<=tiny(1.0_dp)) return
            call nb_logpmf_score(y(i),mu,r,2-p,logpmf,se,sa)
            if (.not.all(ieee_is_finite([logpmf,se,sa]))) return
            ! The left-excluded mass derivative supplies -d log P(Y>t).
            ! Accumulate the finite excluded region using a stable NB PMF recurrence.
            logp0=r*log(r/(r+mu))
            pl=exp(logp0)
            cdf_se=0.0_dp;cdf_sa=0.0_dp
            do j=0,t
                call nb_logpmf_score(j,mu,r,2-p,term,sl,sg)
                cdf_se=cdf_se+pl*sl
                cdf_sa=cdf_sa+pl*sg
                if (j<t) pl=pl*(r+real(j,dp))*z/real(j+1,dp)
            end do
            se=se+cdf_se/tail
            sa=sa+cdf_sa/tail
            llf=llf+logpmf-log(tail)
            score(1:k)=score(1:k)+se*x(i,:)
            score(k+1)=score(k+1)+sa
        end do
        valid=ieee_is_finite(llf).and.all(ieee_is_finite(score))
    end subroutine evaluate

    subroutine observed_information(y,x,off,theta,p,t,information,valid)
        !! Fourth-order centered differentiation of exact analytic scores.
        integer, intent(in) :: y(:)                       !! Observed counts
        real(dp), intent(in) :: x(:,:)                     !! Count design
        real(dp), intent(in) :: off(:)                     !! Log offsets
        real(dp), intent(in) :: theta(:)                   !! [beta,log(alpha)]
        integer, intent(in) :: p                           !! NB parameterization
        integer, intent(in) :: t                           !! Truncation cutoff
        real(dp), allocatable, intent(out) :: information(:,:) !! Observed -Hessian
        logical, intent(out) :: valid                     !! True on finite evaluation
        real(dp), allocatable :: trial(:),a(:),b(:),c(:),d(:)
        real(dp) :: h,ll
        integer :: m,j
        m=size(theta)
        allocate(information(m,m),trial(m));information=0.0_dp;valid=.false.
        do j=1,m
            h=2.0e-4_dp*max(1.0_dp,abs(theta(j)))
            trial=theta;trial(j)=theta(j)-2.0_dp*h
            call evaluate(y,x,off,trial,p,t,ll,a,valid)
            if (.not.valid) return
            trial(j)=theta(j)-h
            call evaluate(y,x,off,trial,p,t,ll,b,valid)
            if (.not.valid) return
            trial(j)=theta(j)+h
            call evaluate(y,x,off,trial,p,t,ll,c,valid)
            if (.not.valid) return
            trial(j)=theta(j)+2.0_dp*h
            call evaluate(y,x,off,trial,p,t,ll,d,valid)
            if (.not.valid) return
            information(:,j)=(d-8.0_dp*c+8.0_dp*b-a)/(12.0_dp*h)
        end do
        information=0.5_dp*(information+transpose(information))
        valid=all(ieee_is_finite(information))
    end subroutine observed_information

    subroutine optimize(y,x,off,theta,p,t,maxit,tolerance,iterations,gradnorm,success)
        !! Unconstrained BFGS in log-alpha coordinates, Armijo line search.
        integer, intent(in) :: y(:)                       !! Observed counts
        real(dp), intent(in) :: x(:,:)                     !! Design matrix
        real(dp), intent(in) :: off(:)                     !! Log offset
        real(dp), intent(inout) :: theta(:)                !! Starting/final [beta,log(alpha)]
        integer, intent(in) :: p                           !! NB-P power
        integer, intent(in) :: t                           !! Truncation cutoff
        integer, intent(in) :: maxit                       !! Maximum iterations
        real(dp), intent(in) :: tolerance                  !! Gradient infinity tolerance /n
        integer, intent(out) :: iterations                 !! Completed iterations
        real(dp), intent(out) :: gradnorm                   !! Max score magnitude /n
        logical, intent(out) :: success                    !! Converged
        real(dp), allocatable :: h(:,:),unit(:,:),direction(:),g(:),gnew(:), &
            score(:),score_new(:),trial(:),stepvec(:),delta(:),tmp(:,:)
        real(dp) :: ll,trial_ll,step,derivative,ys,rho,ninv
        integer :: m,it,j,ls
        logical :: valid,trial_valid,accepted
        m=size(theta);ninv=1.0_dp/real(size(y),dp)
        allocate(h(m,m),unit(m,m));unit=0.0_dp
        do j=1,m
            unit(j,j)=1.0_dp
        end do
        h=unit;success=.false.;iterations=0
        call evaluate(y,x,off,theta,p,t,ll,score,valid)
        gradnorm=huge(1.0_dp)
        if (.not.valid) return
        g=-score*ninv
        do it=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tolerance) then
                success=.true.
                return
            end if
            direction=-matmul(h,g)
            derivative=dot_product(g,direction)
            if (derivative>=-1.0e-14_dp*max(1.0_dp,dot_product(g,g))) then
                direction=-g;derivative=-dot_product(g,g);h=unit
            end if
            step=1.0_dp;accepted=.false.
            do ls=1,60
                trial=theta+step*direction
                call evaluate(y,x,off,trial,p,t,trial_ll,score_new,trial_valid)
                if (trial_valid) then
                    if (-trial_ll*ninv<=-ll*ninv+1.0e-4_dp*step*derivative) then
                        accepted=.true.;exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                success=gradnorm<=max(2.0e-6_dp,10.0_dp*tolerance)
                return
            end if
            gnew=-score_new*ninv
            stepvec=trial-theta;delta=gnew-g;ys=dot_product(stepvec,delta)
            if (ys>1.0e-14_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=unit-rho*spread(stepvec,2,m)*spread(delta,1,m)
                h=matmul(tmp,matmul(h,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                h=unit
            end if
            theta=trial;ll=trial_ll;g=gnew;iterations=it
            if (maxval(abs(stepvec))<2.0e-11_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(g))<max(2.0e-6_dp,10.0_dp*tolerance)) then
                success=.true.;gradnorm=maxval(abs(g));return
            end if
        end do
        gradnorm=maxval(abs(g))
        success=gradnorm<=max(tolerance,2.0e-6_dp)
    end subroutine optimize

    subroutine polish_newton(y,x,off,theta,p,t,tolerance,gradnorm,success)
        !! Near-optimum safeguarded Newton refinement using the observed Hessian.
        integer, intent(in) :: y(:)                       !! Observed counts
        real(dp), intent(in) :: x(:,:)                     !! Regression design
        real(dp), intent(in) :: off(:)                     !! Combined offset
        real(dp), intent(inout) :: theta(:)                !! Fitted internal parameters
        integer, intent(in) :: p                           !! NB-P power
        integer, intent(in) :: t                           !! Truncation
        real(dp), intent(in) :: tolerance                  !! Mean score threshold
        real(dp), intent(out) :: gradnorm                  !! Final max |score| /n
        logical, intent(out) :: success                    !! Converged
        real(dp), allocatable :: score(:),info(:,:),step(:),trial(:),trial_score(:)
        real(dp) :: ll,llnew,scale,slope
        integer :: it,ls,n
        logical :: ok,accepted
        n=size(y);success=.false.
        do it=1,20
            call evaluate(y,x,off,theta,p,t,ll,score,ok)
            if (.not.ok) return
            gradnorm=maxval(abs(score))/real(n,dp)
            if (gradnorm<=max(tolerance,2.0e-9_dp)) then
                success=.true.;return
            end if
            call observed_information(y,x,off,theta,p,t,info,ok)
            if (.not.ok) return
            allocate(step(size(theta)))
            call solve_spd(info,score,step,ok)
            if (.not.ok) return
            slope=dot_product(step,score)
            if (slope<=0.0_dp) return
            scale=1.0_dp;accepted=.false.
            do ls=1,50
                trial=theta+scale*step
                call evaluate(y,x,off,trial,p,t,llnew,trial_score,ok)
                if (ok) then
                    if (llnew>=ll+1.0e-5_dp*scale*slope .or. &
                        (llnew>=ll-1.0e-10_dp.and.maxval(abs(trial_score))<maxval(abs(score))*0.5_dp)) then
                        accepted=.true.;exit
                    end if
                end if
                scale=scale*0.5_dp
            end do
            if (.not.accepted) return
            theta=trial
            deallocate(step)
        end do
        call evaluate(y,x,off,theta,p,t,ll,score,ok)
        if (.not.ok) return
        gradnorm=maxval(abs(score))/real(n,dp)
        success=gradnorm<=max(tolerance,2.0e-9_dp)
    end subroutine polish_newton

    subroutine solve_spd(a,b,x,valid)
        !! Cholesky solve using bundled FPM numerical routines.
        real(dp), intent(in) :: a(:,:)               !! SPD matrix
        real(dp), intent(in) :: b(:)                 !! Right-hand side
        real(dp), intent(out) :: x(:)                !! Solution vector
        logical, intent(out) :: valid                !! Factorization succeeded
        real(dp) :: l(size(b),size(b)),w(size(b))
        integer :: j,n,status
        n=size(b);x=0.0_dp;valid=.false.
        if (size(a,1)/=n.or.size(a,2)/=n.or.size(x)/=n) return
        call cholesky_lower(a,l,status)
        if (status/=linalg_status_success) return
        call solve_lower(l,b,w,status)
        if (status/=linalg_status_success) return
        do j=n,1,-1
            x(j)=(w(j)-dot_product(l(j+1:n,j),x(j+1:n)))/l(j,j)
        end do
        valid=all(ieee_is_finite(x))
    end subroutine solve_spd

    subroutine inverse_spd(a,ainv,status)
        !! Invert positive definite information by repeated Cholesky solves.
        real(dp), intent(in) :: a(:,:)               !! SPD information
        real(dp), intent(out) :: ainv(:,:)            !! Inverse information
        integer, intent(out) :: status              !! 0 on success
        real(dp) :: b(size(a,1)),v(size(a,1))
        logical :: ok
        integer :: j,n
        n=size(a,1);status=1;ainv=0.0_dp
        do j=1,n
            b=0.0_dp;b(j)=1.0_dp
            call solve_spd(a,b,v,ok)
            if (.not.ok) return
            ainv(:,j)=v
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        if (.not.all(ieee_is_finite(ainv))) return
        do j=1,n
            if (ainv(j,j)<=0.0_dp) return
        end do
        status=0
    end subroutine inverse_spd
end module statsmodels_truncated_negbin
