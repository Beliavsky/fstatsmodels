! SPDX-License-Identifier: MIT
! Left-truncated Poisson regression, independently implemented from its
! exponential-family likelihood. Corresponds to statsmodels 0.14.6
! statsmodels.discrete.truncated_model.TruncatedLFPoisson.
! The original source of Python statsmodels is not copied.
module statsmodels_truncated_poisson
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : log_gammainc
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_regression, only : add_constant, ols, regression_results
    implicit none
    private
    integer, parameter :: dp=real64
    public :: truncated_poisson_fit, truncated_poisson_results
    public :: truncated_poisson_loglike_score, truncated_poisson_information, truncated_poisson_probabilities

    type :: truncated_poisson_results
        !! Poisson regression conditioned on Y > truncation.
        real(dp), allocatable :: params(:)          !! Log-link coefficients (k)
        real(dp), allocatable :: bse(:)             !! MLE standard errors (k)
        real(dp), allocatable :: zvalues(:)         !! Wald z values (k)
        real(dp), allocatable :: pvalues(:)         !! Two-sided normal Wald probabilities (k)
        real(dp), allocatable :: cov_params(:,:)    !! Inverse observed Fisher information (k,k)
        real(dp), allocatable :: fittedvalues(:)    !! Conditional E[Y | Y > t] at training design (n)
        real(dp), allocatable :: main_mean(:)       !! Untruncated Poisson mean lambda (n)
        real(dp), allocatable :: resid_response(:)  !! Observed counts minus truncated conditional mean
        real(dp) :: llf=0.0_dp                      !! Truncated model log likelihood
        real(dp) :: aic=0.0_dp                      !! -2llf + 2k
        real(dp) :: bic=0.0_dp                      !! -2llf + log(n)k
        real(dp) :: gradient_inf_norm=0.0_dp        !! Maximum |score|/n at fit
        integer :: truncation=0                     !! Observations must be > this count
        integer :: nobs=0                           !! Number of independent observations
        integer :: df_model=0                       !! Regressors excluding one constant column
        integer :: df_resid=0                       !! nobs - k
        integer :: n_exog=0                         !! Number of fitted design columns
        integer :: iterations=0                     !! Number of accepted Newton steps
        integer :: status=1                         !! 0 success; 1 invalid; 2 nonconvergence; 3 singular
        logical :: converged=.false.                !! True if score tolerance was achieved
        logical :: inserted_intercept=.false.       !! A leading intercept was added on fit
        character(len=160) :: message='Not fitted'  !! Explanation of status
    contains
        procedure :: predict => truncated_poisson_predict
        procedure :: predict_main => truncated_poisson_predict_main
        procedure :: variance => truncated_poisson_variance
        procedure :: predict_prob => truncated_poisson_predict_prob
    end type truncated_poisson_results

contains
    function truncated_poisson_fit(y,x,truncation,offset,exposure,add_intercept,start_params,max_iter,tol) result(fit)
        !! Newton MLE using the exact truncated Poisson score and information.
        integer, intent(in) :: y(:)                        !! Counts, strictly greater than truncation
        real(dp), intent(in) :: x(:,:)                      !! Model design (n,k)
        integer, intent(in), optional :: truncation        !! Left cutoff >= 0, default 0
        real(dp), intent(in), optional :: offset(:)        !! Additive offsets on log mean (n)
        real(dp), intent(in), optional :: exposure(:)      !! Positive exposures (n), logged internally
        logical, intent(in), optional :: add_intercept     !! Insert constant when missing, default false
        real(dp), intent(in), optional :: start_params(:)  !! Starting coefficients for augmented design
        integer, intent(in), optional :: max_iter         !! Maximum Newton steps, default 150
        real(dp), intent(in), optional :: tol             !! Mean score norm tolerance, default 1e-9
        type(truncated_poisson_results) :: fit            !! Model, inference, diagnostics
        type(regression_results) :: rank_fit
        real(dp), allocatable :: xd(:,:), theta(:), score(:), info(:,:), step(:), candidate(:), &
            covariance(:,:), off(:), mu(:), means(:)
        integer :: n,k,t,cap,it,trial,h
        real(dp) :: tolerance,ll,new_ll,step_scale,directional,lambda,step_norm,initial
        logical :: valid,accepted,make_const

        n=size(y)
        fit%nobs=n
        fit%message='Expect nonnegative truncation, counts above cutoff and finite X(n,k)'
        if (n<3.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(x))) return
        t=0
        if (present(truncation)) t=truncation
        if (t<0.or.t>1000) return
        if (any(y<=t)) return
        fit%truncation=t
        off=0.0_dp*real(y,dp)
        fit%message='Offset must contain n finite values; exposure must be positive and finite'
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
        if (.not.all(ieee_is_finite(off))) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        xd=x
        if (make_const) then
            xd=add_constant(x)
            fit%inserted_intercept=(size(xd,2)>size(x,2))
        end if
        k=size(xd,2)
        fit%n_exog=k
        fit%df_resid=n-k
        fit%df_model=k
        fit%message='Need n > k and full-rank design matrix'
        if (n<=k) return
        rank_fit=ols(real(y,dp),xd)
        if (rank_fit%status/=0.or.rank_fit%rank/=k) return
        do h=1,k
            if (maxval(abs(xd(:,h)-xd(1,h)))<=1.0e-12_dp*max(1.0_dp,abs(xd(1,h)))) then
                fit%df_model=k-1
                exit
            end if
        end do
        cap=150
        if (present(max_iter)) cap=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be positive; tol must be finite'
        if (cap<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        theta=spread(0.0_dp,1,k)
        if (present(start_params)) then
            fit%message='start_params must be a finite length-k vector'
            if (size(start_params)/=k) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=start_params
        else
            ! The default intercept is a rough estimate of the untruncated mean.
            if (fit%inserted_intercept) then
                initial=log(max(0.2_dp,sum(real(y,dp))/real(n,dp)-real(t,dp)-0.5_dp))
                theta(1)=initial-sum(off)/real(n,dp)
            end if
        end if
        allocate(score(k),info(k,k),step(k),candidate(k),covariance(k,k))
        fit%message='Initial likelihood evaluation failed'
        call evaluate(y,xd,theta,t,off,ll,valid,score,info)
        if (.not.valid) return
        fit%message='Newton likelihood optimization did not converge'
        do it=1,cap
            step_scale=maxval(abs(score))/real(n,dp)
            fit%gradient_inf_norm=step_scale
            if (step_scale<=tolerance) then
                fit%converged=.true.
                exit
            end if
            call solve_spd(info,score,step,valid)
            if (.not.valid) then
                fit%status=3
                fit%message='Singular or nonpositive truncated Poisson information matrix'
                return
            end if
            directional=dot_product(step,score)
            if (.not.ieee_is_finite(directional).or.directional<=0.0_dp) then
                fit%status=3
                fit%message='Newton direction not an ascent direction'
                return
            end if
            lambda=1.0_dp
            accepted=.false.
            do trial=1,50
                candidate=theta+lambda*step
                call evaluate(y,xd,candidate,t,off,new_ll,valid)
                if (valid) then
                    if (new_ll>=ll+1.0e-4_dp*lambda*directional) then
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=lambda*0.5_dp
            end do
            if (.not.accepted) then
                if (step_scale<=max(1.0e-7_dp,10.0_dp*tolerance)) then
                    fit%converged=.true.
                    exit
                end if
                fit%status=2
                fit%message='Line search failed to improve truncated likelihood'
                return
            end if
            step_norm=maxval(abs(lambda*step))
            theta=candidate
            fit%iterations=it
            call evaluate(y,xd,theta,t,off,ll,valid,score,info)
            if (.not.valid) then
                fit%status=2
                fit%message='Invalid likelihood after Newton step'
                return
            end if
            if (step_norm<=1.0e-13_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(score))/real(n,dp)<max(1.0e-8_dp,10.0_dp*tolerance)) then
                fit%converged=.true.
                exit
            end if
        end do
        fit%gradient_inf_norm=maxval(abs(score))/real(n,dp)
        if (.not.fit%converged.and.fit%gradient_inf_norm<=tolerance) fit%converged=.true.
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        call inverse_spd(info,covariance,valid)
        if (.not.valid) then
            fit%status=3
            fit%message='Fitted truncated likelihood has singular information'
            return
        end if
        fit%params=theta
        fit%cov_params=covariance
        allocate(fit%bse(k),fit%zvalues(k),fit%pvalues(k))
        do h=1,k
            fit%bse(h)=sqrt(covariance(h,h))
        end do
        fit%zvalues=theta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        mu=exp(matmul(xd,theta)+off)
        allocate(means(n))
        do h=1,n
            call trunc_moments(mu(h),t,means(h),valid=valid)
            if (.not.valid) then
                fit%status=2
                fit%message='Cannot calculate finite fitted conditional mean'
                return
            end if
        end do
        fit%main_mean=mu
        fit%fittedvalues=means
        fit%resid_response=real(y,dp)-means
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(k,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(k,dp)
        fit%status=0
        fit%message='Converged'
    end function truncated_poisson_fit

    subroutine truncated_poisson_loglike_score(y,x,params,llf,score,valid,truncation,offset,exposure)
        !! Exact truncated log likelihood and analytic coefficient score.
        integer, intent(in) :: y(:)                    !! Observed counts (n)
        real(dp), intent(in) :: x(:,:)                  !! Design matrix (n,k)
        real(dp), intent(in) :: params(:)               !! Log-mean coefficients (k)
        real(dp), intent(out) :: llf                    !! Sum of truncated log probabilities
        real(dp), allocatable, intent(out) :: score(:)  !! Score vector (k)
        logical, intent(out) :: valid                  !! True if inputs, evaluation valid
        integer, intent(in), optional :: truncation    !! Fixed left cutoff >=0, default 0
        real(dp), intent(in), optional :: offset(:)    !! Log-mean offset (n)
        real(dp), intent(in), optional :: exposure(:)  !! Positive exposures (n)
        real(dp), allocatable :: off(:)
        integer :: t,k
        t=0
        if (present(truncation)) t=truncation
        k=size(params)
        allocate(score(k))
        score=0.0_dp; llf=0.0_dp; valid=.false.
        if (size(y)/=size(x,1).or.size(x,2)/=k.or.size(y)<1) return
        if (t<0.or.t>1000.or.any(y<=t)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        call create_offset(size(y),off,valid,offset,exposure)
        if (.not.valid) return
        call evaluate(y,x,params,t,off,llf,valid,score)
    end subroutine truncated_poisson_loglike_score

    subroutine truncated_poisson_information(x,params,information,valid,truncation,offset,exposure)
        !! Expected and observed Fisher information coincide for truncated Poisson.
        real(dp), intent(in) :: x(:,:)                  !! Design matrix (n,k)
        real(dp), intent(in) :: params(:)               !! Log-mean coefficients (k)
        real(dp), allocatable, intent(out) :: information(:,:) !! Negative log likelihood Hessian (k,k)
        logical, intent(out) :: valid                  !! True if evaluation valid
        integer, intent(in), optional :: truncation    !! Cutoff t>=0
        real(dp), intent(in), optional :: offset(:)    !! Log offset (n)
        real(dp), intent(in), optional :: exposure(:)  !! Positive exposure (n)
        real(dp), allocatable :: off(:)
        integer, allocatable :: y(:)
        integer :: t,k,n
        t=0
        if (present(truncation)) t=truncation
        n=size(x,1); k=size(params)
        allocate(information(k,k))
        information=0.0_dp; valid=.false.
        if (n<1.or.size(x,2)/=k.or.k<1.or.t<0.or.t>1000) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        call create_offset(n,off,valid,offset,exposure)
        if (.not.valid) return
        allocate(y(n)); y=t+1
        block
            real(dp) :: ll
            call evaluate(y,x,params,t,off,ll,valid,information=information)
        end block
    end subroutine truncated_poisson_information

    function truncated_poisson_probabilities(x,params,counts,truncation,offset,exposure,valid) result(probs)
        !! Conditional Poisson probabilities P(Y = counts(j) | Y > t).
        real(dp), intent(in) :: x(:,:)                   !! Design matrix (n,k)
        real(dp), intent(in) :: params(:)                !! Coefficients (k)
        integer, intent(in) :: counts(:)                 !! Requested count values (m)
        integer, intent(in), optional :: truncation     !! Cutoff t, default 0
        real(dp), intent(in), optional :: offset(:)     !! Log offset (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure (n)
        logical, intent(out), optional :: valid         !! True if evaluation valid
        real(dp), allocatable :: probs(:,:)             !! n-by-m conditional probabilities
        real(dp), allocatable :: off(:),eta(:)
        real(dp) :: mu,logtail
        integer :: t,n,i,j
        logical :: ok
        n=size(x,1)
        allocate(probs(n,size(counts)))
        probs=0.0_dp
        if (present(valid)) valid=.false.
        t=0
        if (present(truncation)) t=truncation
        if (n<1.or.size(x,2)/=size(params).or.t<0.or.t>1000) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        call create_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        eta=matmul(x,params)+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(eta>700.0_dp).or.any(eta<log(tiny(1.0_dp)))) return
        do i=1,n
            mu=exp(eta(i))
            logtail=log_gammainc(real(t+1,dp),mu)
            if (.not.ieee_is_finite(logtail)) return
            do j=1,size(counts)
                if (counts(j)<=t) cycle
                probs(i,j)=exp(-mu+real(counts(j),dp)*eta(i)-log_gamma(real(counts(j),dp)+1.0_dp)-logtail)
            end do
        end do
        if (present(valid)) valid=.true.
    end function truncated_poisson_probabilities

    function truncated_poisson_predict(fit,xnew,offset,exposure,valid) result(mean)
        !! Predicted truncated conditional mean at new observations.
        class(truncated_poisson_results), intent(in) :: fit !! Previously fitted model
        real(dp), intent(in) :: xnew(:,:)               !! New design, perhaps without inserted intercept
        real(dp), intent(in), optional :: offset(:)     !! New log offset (nnew)
        real(dp), intent(in), optional :: exposure(:)   !! New positive exposure (nnew)
        logical, intent(out), optional :: valid        !! True if prediction valid
        real(dp), allocatable :: mean(:)                !! Conditional mean E[Y|Y>t]
        real(dp), allocatable :: mu(:)
        integer :: i
        logical :: ok
        mu=fit%predict_main(xnew,offset,exposure,ok)
        mean=mu
        if (ok) then
            do i=1,size(mu)
                call trunc_moments(mu(i),fit%truncation,mean(i),valid=ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) mean=0.0_dp
        if (present(valid)) valid=ok
    end function truncated_poisson_predict

    function truncated_poisson_variance(fit,xnew,offset,exposure,valid) result(variance)
        !! Variance of truncated counts, not uncertainty in the predicted mean.
        class(truncated_poisson_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)               !! New design (nnew,k or k-1)
        real(dp), intent(in), optional :: offset(:)     !! New log offsets
        real(dp), intent(in), optional :: exposure(:)   !! New positive exposures
        logical, intent(out), optional :: valid        !! True if valid
        real(dp), allocatable :: variance(:)            !! Conditional variance
        real(dp), allocatable :: mu(:)
        real(dp) :: tmp
        integer :: i
        logical :: ok
        mu=fit%predict_main(xnew,offset,exposure,ok)
        allocate(variance(size(mu)))
        variance=0.0_dp
        if (ok) then
            do i=1,size(mu)
                call trunc_moments(mu(i),fit%truncation,tmp,variance(i),ok)
                if (.not.ok) exit
            end do
        end if
        if (.not.ok) variance=0.0_dp
        if (present(valid)) valid=ok
    end function truncated_poisson_variance

    function truncated_poisson_predict_main(fit,xnew,offset,exposure,valid) result(mu)
        !! Predicted mean lambda of the *untruncated* base Poisson distribution.
        class(truncated_poisson_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)               !! New design (nnew,k or k-1)
        real(dp), intent(in), optional :: offset(:)     !! New log offsets
        real(dp), intent(in), optional :: exposure(:)   !! New positive exposures
        logical, intent(out), optional :: valid        !! True if valid
        real(dp), allocatable :: mu(:)                  !! Base Poisson mean (nnew)
        real(dp), allocatable :: xd(:,:),off(:),eta(:)
        logical :: ok
        integer :: n,k
        n=size(xnew,1)
        mu=spread(0.0_dp,1,n)
        if (present(valid)) valid=.false.
        if (fit%status/=0.or..not.allocated(fit%params)) return
        k=fit%n_exog
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(xd(n,k)); xd(:,1)=1.0_dp; xd(:,2:)=xnew
        else
            xd=xnew
        end if
        if (size(xd,2)/=k.or.n<1) return
        if (.not.all(ieee_is_finite(xd))) return
        call create_offset(n,off,ok,offset,exposure)
        if (.not.ok) return
        eta=matmul(xd,fit%params)+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(eta>700.0_dp).or.any(eta<log(tiny(1.0_dp)))) return
        mu=exp(eta)
        if (present(valid)) valid=.true.
    end function truncated_poisson_predict_main

    function truncated_poisson_predict_prob(fit,xnew,counts,offset,exposure,valid) result(probs)
        !! Conditional count probabilities at an arbitrary new design.
        class(truncated_poisson_results), intent(in) :: fit !! Fitted model
        real(dp), intent(in) :: xnew(:,:)               !! New design, including or excluding inserted constant
        integer, intent(in) :: counts(:)                !! Counts at which conditional PMF evaluated
        real(dp), intent(in), optional :: offset(:)     !! New log offset
        real(dp), intent(in), optional :: exposure(:)   !! Positive new exposures
        logical, intent(out), optional :: valid        !! True if valid
        real(dp), allocatable :: probs(:,:)            !! nnew-by-size(counts) probability matrix
        real(dp), allocatable :: xd(:,:)
        integer :: n,k
        if (present(valid)) valid=.false.
        n=size(xnew,1)
        allocate(probs(n,size(counts))); probs=0.0_dp
        if (fit%status/=0.or..not.allocated(fit%params)) return
        k=fit%n_exog
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            allocate(xd(n,k)); xd(:,1)=1.0_dp; xd(:,2:)=xnew
        else
            xd=xnew
        end if
        if (size(xd,2)/=k) return
        probs=truncated_poisson_probabilities(xd,fit%params,counts,fit%truncation,offset,exposure,valid)
    end function truncated_poisson_predict_prob

    subroutine create_offset(n,off,valid,offset,exposure)
        !! Combine offset and log exposure; dimensions and positivity enforced.
        integer, intent(in) :: n                           !! Number of observations
        real(dp), allocatable, intent(out) :: off(:)       !! Combined log offset (n)
        logical, intent(out) :: valid                     !! True if inputs accepted
        real(dp), intent(in), optional :: offset(:)       !! Additive offsets (n)
        real(dp), intent(in), optional :: exposure(:)     !! Exposures > 0 (n)
        allocate(off(n)); off=0.0_dp;valid=.false.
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

    subroutine trunc_moments(mu,t,mean,variance,valid,logtail)
        !! Poisson factorial tail moment identities; log-space for small tails.
        real(dp), intent(in) :: mu                      !! Base Poisson mean > 0
        integer, intent(in) :: t                       !! Truncation cutoff >= 0
        real(dp), intent(out) :: mean                   !! E[Y | Y>t]
        real(dp), intent(out), optional :: variance     !! Var[Y | Y>t]
        logical, intent(out) :: valid                  !! True for finite valid moments
        real(dp), intent(out), optional :: logtail      !! Log P(Y>t)
        real(dp) :: logs,logprev,logprev2,mfac
        mean=0.0_dp
        valid=.false.
        if (present(variance)) variance=0.0_dp
        if (present(logtail)) logtail=0.0_dp
        if (.not.ieee_is_finite(mu).or.mu<=0.0_dp.or.t<0.or.t>1000) return
        logs=log_gammainc(real(t+1,dp),mu)
        if (.not.ieee_is_finite(logs)) return
        logprev=0.0_dp
        if (t>=1) logprev=log_gammainc(real(t,dp),mu)
        mean=exp(log(mu)+logprev-logs)
        if (present(variance)) then
            logprev2=0.0_dp
            if (t>=2) logprev2=log_gammainc(real(t-1,dp),mu)
            mfac=exp(2.0_dp*log(mu)+logprev2-logs)
            variance=max(0.0_dp,mfac+mean-mean*mean)
        end if
        valid=ieee_is_finite(mean)
        if (present(variance)) valid=valid.and.ieee_is_finite(variance)
        if (present(logtail)) logtail=logs
    end subroutine trunc_moments

    subroutine evaluate(y,x,params,t,off,llf,valid,score,information)
        !! Log likelihood, score X'(y-E_tr[Y]), and X' diag(Var_tr[Y]) X.
        integer, intent(in) :: y(:)                    !! Observed counts (n)
        real(dp), intent(in) :: x(:,:)                  !! Design (n,k)
        real(dp), intent(in) :: params(:)               !! Coefficients (k)
        integer, intent(in) :: t                       !! Left truncation threshold
        real(dp), intent(in) :: off(:)                  !! Combined log offset (n)
        real(dp), intent(out) :: llf                    !! Log likelihood
        logical, intent(out) :: valid                  !! True if successful
        real(dp), intent(out), optional :: score(:)    !! Analytic coefficient score (k)
        real(dp), intent(out), optional :: information(:,:) !! Expected information k-by-k
        real(dp), allocatable :: eta(:)
        real(dp) :: mu,mean,var,logs,resid
        integer :: n,k,i,a,b
        n=size(y); k=size(params)
        valid=.false.;llf=0.0_dp
        if (n<1.or.size(x,1)/=n.or.size(x,2)/=k.or.size(off)/=n) return
        if (t<0.or.t>1000.or.any(y<=t)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        if (.not.all(ieee_is_finite(off))) return
        if (present(score)) then
            if (size(score)/=k) return
            score=0.0_dp
        end if
        if (present(information)) then
            if (size(information,1)/=k.or.size(information,2)/=k) return
            information=0.0_dp
        end if
        eta=matmul(x,params)+off
        if (.not.all(ieee_is_finite(eta))) return
        if (any(eta>700.0_dp).or.any(eta<log(tiny(1.0_dp)))) return
        do i=1,n
            mu=exp(eta(i))
            if (present(information)) then
                call trunc_moments(mu,t,mean,var,valid,logs)
            else
                call trunc_moments(mu,t,mean,valid=valid,logtail=logs)
            end if
            if (.not.valid) return
            llf=llf-mu+real(y(i),dp)*eta(i)-log_gamma(real(y(i),dp)+1.0_dp)-logs
            if (present(score)) then
                resid=real(y(i),dp)-mean
                score=score+resid*x(i,:)
            end if
            if (present(information)) then
                do a=1,k
                    do b=1,k
                        information(a,b)=information(a,b)+var*x(i,a)*x(i,b)
                    end do
                end do
            end if
        end do
        valid=ieee_is_finite(llf)
        if (present(score)) valid=valid.and.all(ieee_is_finite(score))
        if (present(information)) valid=valid.and.all(ieee_is_finite(information))
    end subroutine evaluate

    subroutine solve_spd(a,b,x,valid)
        !! Dense positive-definite linear solve using the bundled Cholesky kernel.
        real(dp), intent(in) :: a(:,:)                !! SPD matrix (k,k)
        real(dp), intent(in) :: b(:)                  !! RHS (k)
        real(dp), intent(out) :: x(:)                 !! Solution (k)
        logical, intent(out) :: valid                !! True on success
        real(dp) :: lower(size(b),size(b)), tmp(size(b))
        integer :: k,j,istat
        k=size(b)
        x=0.0_dp;valid=.false.
        if (size(a,1)/=k.or.size(a,2)/=k.or.size(x)/=k) return
        call cholesky_lower(a,lower,istat)
        if (istat/=linalg_status_success) return
        call solve_lower(lower,b,tmp,istat)
        if (istat/=linalg_status_success) return
        do j=k,1,-1
            x(j)=(tmp(j)-dot_product(lower(j+1:k,j),x(j+1:k)))/lower(j,j)
        end do
        valid=all(ieee_is_finite(x))
    end subroutine solve_spd

    subroutine inverse_spd(a,ainv,valid)
        !! Inverse via repeated Cholesky solves for coefficient covariance.
        real(dp), intent(in) :: a(:,:)              !! Symmetric positive definite information (k,k)
        real(dp), intent(out) :: ainv(:,:)           !! Inverse information (k,k)
        logical, intent(out) :: valid               !! True on successful inverse
        real(dp) :: rhs(size(a,1)),result(size(a,1))
        integer :: k,j
        k=size(a,1)
        ainv=0.0_dp;valid=.false.
        if (size(a,2)/=k.or.size(ainv,1)/=k.or.size(ainv,2)/=k) return
        do j=1,k
            rhs=0.0_dp;rhs(j)=1.0_dp
            call solve_spd(a,rhs,result,valid)
            if (.not.valid) return
            ainv(:,j)=result
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        valid=all(ieee_is_finite(ainv))
        do j=1,k
            if (ainv(j,j)<=0.0_dp) valid=.false.
        end do
    end subroutine inverse_spd
end module statsmodels_truncated_poisson
