! SPDX-License-Identifier: MIT
! Unconditional baseline-category multinomial logit maximum likelihood.
! Independently implemented from the mathematical specification of
! statsmodels.discrete.discrete_model.MNLogit (statsmodels 0.14.6).
! No Python statsmodels source code is copied.
module statsmodels_mnlogit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only: normal_isf
    use statsmodels_conditional_enet, only : conditional_enet_result, fit_conditional_enet
    use statsmodels_regression, only : add_constant, ols, regression_results
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp = real64
    public :: mnlogit_fit, multinomial_logit_fit, mnlogit_results, mnlogit_fit_regularized
    public :: mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities

    public :: mnlogit_marginal_effects, mnlogit_marginal_effects_results

    type :: mnlogit_marginal_effects_results
        integer :: status=1
        integer :: n_eval=0, n_categories=0
        character(len=160) :: message='Not evaluated'
        character(len=8) :: at='overall'
        character(len=4) :: method='dydx'
        real(dp) :: alpha=0.05_dp
        logical :: has_inference=.false.
        integer, allocatable :: regressor_index(:)   !! 1-based index in full design
        integer, allocatable :: regressor_type(:)    !! 0 continuous, 1 binary, 2 count
        real(dp), allocatable :: margeff(:,:)        !! (nonconstant regressors,J)
        real(dp), allocatable :: margeff_obs(:,:,:)  !! (n_eval,nonconstant regressors,J), at=all
        real(dp), allocatable :: jacobian(:,:)       !! category-major effect and coefficient ordering
        real(dp), allocatable :: margeff_cov(:,:), margeff_se(:,:), zvalues(:,:), pvalues(:,:)
        real(dp), allocatable :: lower(:,:), upper(:,:)
    end type mnlogit_marginal_effects_results

    type :: mnlogit_results
        !! Category 0 is the reference. Column j of params describes category j vs 0.
        real(dp), allocatable :: exog(:,:)           !! Training design, including inserted constant
        real(dp), allocatable :: params(:,:)          !! Coefficients (k,J-1), as in statsmodels MNLogit
        real(dp), allocatable :: bse(:,:)             !! Standard errors (k,J-1)
        real(dp), allocatable :: zvalues(:,:)         !! Wald z statistics (k,J-1)
        real(dp), allocatable :: pvalues(:,:)         !! Two-sided asymptotic p-values (k,J-1)
        real(dp), allocatable :: cov_params(:,:)      !! Full covariance, category-major blocks
        real(dp), allocatable :: fittedvalues(:,:)    !! Training probabilities (n,J), including category 0
        real(dp) :: llf = 0.0_dp                     !! Maximized categorical log likelihood
        real(dp) :: llnull = 0.0_dp                  !! Intercept-only categorical log likelihood
        real(dp) :: llr = 0.0_dp                     !! Likelihood ratio statistic vs intercept-only
        real(dp) :: prsquared = 0.0_dp               !! McFadden pseudo-R-squared
        real(dp) :: aic = 0.0_dp                     !! -2*llf+2*k*(J-1)
        real(dp) :: bic = 0.0_dp                     !! -2*llf+log(n)*k*(J-1)
        real(dp) :: gradient_inf_norm = 0.0_dp       !! Final maximum absolute score / n
        integer :: nobs = 0                         !! Observations
        integer :: nregressors = 0                  !! k including any constant
        integer :: n_categories = 0                 !! J, categories must be 0,...,J-1
        integer :: df_model = 0                     !! (k - number of constant columns)*(J-1)
        integer :: df_resid = 0                     !! n - k*(J-1)
        integer :: iterations = 0                   !! Accepted Newton steps
        integer :: status = 1                       !! 0 success; 1 invalid; 2 not converged; 3 singular; 4 failed refit
        logical :: converged = .false.              !! Optimizer reached score tolerance
        logical :: inserted_intercept = .false.     !! add_constant inserted a column
        character(len=160) :: message = 'Not fitted' !! Error or convergence diagnostic
        type(conditional_enet_result) :: regularization !! Penalized objective and selected-model inference
    contains
        procedure :: predict => mnlogit_predict
        procedure :: get_margeff => mnlogit_marginal_effects
    end type mnlogit_results

contains

    function mnlogit_fit(y,x,add_intercept,max_iter,tol,start_params) result(fit)
        !! Fit a multinomial logistic regression by safeguarded Newton maximum likelihood.
        integer, intent(in) :: y(:)                  !! Outcomes 0,...,J-1, all J categories represented
        real(dp), intent(in) :: x(:,:)               !! Design matrix (n,k), no constant by default
        logical, intent(in), optional :: add_intercept !! Add a constant column when missing
        integer, intent(in), optional :: max_iter     !! Maximum iterations, default 150
        real(dp), intent(in), optional :: tol         !! Max absolute score/n tolerance, default 1e-9
        real(dp), intent(in), optional :: start_params(:,:) !! Optional (k,J-1) starting coefficients
        type(mnlogit_results) :: fit                 !! Fitted model and inference
        type(regression_results) :: rank_fit
        real(dp), allocatable :: xd(:,:), theta(:), candidate(:), score(:), info(:,:), &
            step(:), cov(:,:)
        real(dp) :: ll, ll_new, lambda, tolerance, score_scale, directional, last_step
        integer :: n,k,j,m,cap,it,trial,a,b,h
        logical :: valid, make_const, accepted

        n=size(y)
        fit%nobs=n
        fit%message='Need finite X(n,k), n>k*(J-1), and categories 0,...,J-1'
        if (n<4 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(x))) return
        if (any(y<0)) return
        j=maxval(y)+1
        if (j<2 .or. j>100) return
        if (any([(count(y==h)==0,h=0,j-1)])) return
        fit%n_categories=j
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        xd=x
        if (make_const) then
            xd=add_constant(x)
            fit%inserted_intercept=(size(xd,2)>size(x,2))
        end if
        k=size(xd,2)
        m=k*(j-1)
        fit%nregressors=k
        fit%df_resid=n-m
        if (n<=m) return
        fit%df_model=m
        do h=1,k
            if (abs(xd(1,h))<=1.0e-14_dp) cycle
            if (maxval(abs(xd(:,h)-xd(1,h)))<=1.0e-12_dp*max(1.0_dp,abs(xd(1,h)))) then
                fit%df_model=m-(j-1)
                exit
            end if
        end do
        cap=150
        if (present(max_iter)) cap=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter must be positive and tol must be positive and finite'
        if (cap<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        fit%message='The design matrix must have full column rank'
        rank_fit=ols(real(y,dp),xd)
        if (rank_fit%status/=0 .or. rank_fit%rank/=k) return
        allocate(theta(m),candidate(m),score(m),info(m,m),step(m),cov(m,m))
        theta=0.0_dp
        if (present(start_params)) then
            fit%message='start_params must have shape (k,J-1) and finite entries'
            if (size(start_params,1)/=k .or. size(start_params,2)/=j-1) return
            if (.not.all(ieee_is_finite(start_params))) return
            theta=reshape(start_params,[m])
        end if
        fit%message='Starting likelihood evaluation failed'
        call evaluate(y,xd,theta,ll,valid,score,info)
        if (.not.valid) return
        fit%message='Newton optimization did not converge'
        do it=1,cap
            score_scale=maxval(abs(score))/real(n,dp)
            fit%gradient_inf_norm=score_scale
            if (score_scale<=tolerance) then
                fit%converged=.true.
                exit
            end if
            call solve_spd(info,score,step,accepted)
            if (.not.accepted) then
                fit%status=3
                fit%message='Singular information: separation or unidentified coefficients'
                return
            end if
            directional=dot_product(score,step)
            if (.not.ieee_is_finite(directional) .or. directional<=0.0_dp) then
                fit%status=3
                fit%message='Nonpositive Newton ascent direction'
                return
            end if
            lambda=1.0_dp
            accepted=.false.
            do trial=1,45
                candidate=theta+lambda*step
                call evaluate(y,xd,candidate,ll_new,valid)
                if (valid) then
                    if (ll_new>=ll+1.0e-4_dp*lambda*directional) then
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=0.5_dp*lambda
            end do
            if (.not.accepted) then
                ! Extremely small objective changes are sometimes below binary64 resolution.
                if (score_scale<=max(1.0e-7_dp,tolerance*10.0_dp)) then
                    fit%converged=.true.
                    exit
                end if
                fit%status=2
                fit%message='Newton line search failed'
                return
            end if
            last_step=maxval(abs(lambda*step))
            theta=candidate
            fit%iterations=it
            call evaluate(y,xd,theta,ll,valid,score,info)
            if (.not.valid) then
                fit%status=2
                fit%message='Invalid likelihood after Newton step'
                return
            end if
            if (last_step<1.0e-13_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(score))/real(n,dp)<max(tolerance*10.0_dp,1.0e-8_dp)) then
                fit%converged=.true.
                exit
            end if
        end do
        fit%gradient_inf_norm=maxval(abs(score))/real(n,dp)
        if (.not.fit%converged .and. fit%gradient_inf_norm<=tolerance) fit%converged=.true.
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        call inverse_spd(info,cov,accepted)
        if (.not.accepted) then
            fit%status=3
            fit%message='Fitted information matrix is singular'
            return
        end if
        fit%exog=xd
        fit%params=reshape(theta,[k,j-1])
        fit%cov_params=cov
        allocate(fit%bse(k,j-1),fit%zvalues(k,j-1),fit%pvalues(k,j-1))
        do b=1,j-1
            do a=1,k
                h=(b-1)*k+a
                fit%bse(a,b)=sqrt(cov(h,h))
            end do
        end do
        fit%zvalues=fit%params/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        fit%fittedvalues=mnlogit_probabilities(xd,fit%params)
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        fit%llnull=0.0_dp
        do h=0,j-1
            fit%llnull=fit%llnull+real(count(y==h),dp)*log(real(count(y==h),dp)/real(n,dp))
        end do
        fit%llr=2.0_dp*(fit%llf-fit%llnull)
        fit%prsquared=1.0_dp-fit%llf/fit%llnull
        fit%status=0
        fit%message='Converged'
    end function mnlogit_fit

    function multinomial_logit_fit(y,x,add_intercept,max_iter,tol,start_params) result(fit)
        !! Long-form alias for mnlogit_fit.
        integer, intent(in) :: y(:)                   !! Outcome labels 0,...,J-1
        real(dp), intent(in) :: x(:,:)                !! Design (n,k)
        logical, intent(in), optional :: add_intercept !! Insert a constant when absent
        integer, intent(in), optional :: max_iter     !! Maximum Newton steps
        real(dp), intent(in), optional :: tol         !! Score/n tolerance
        real(dp), intent(in), optional :: start_params(:,:) !! Initial coefficients (k,J-1)
        type(mnlogit_results) :: fit                  !! Fitted regression
        fit=mnlogit_fit(y,x,add_intercept,max_iter,tol,start_params)
    end function multinomial_logit_fit

    function mnlogit_fit_regularized(y,x,alpha,l1_wt,alpha_vector,add_intercept, &
                                     start_params,refit,max_iter,max_cd_iter,tol) result(fit)
        !! Minimize -loglike/n + sum(alpha_i*(l1_wt*abs(beta_i)+(1-l1_wt)*beta_i**2/2)).
        !! Penalty weights are flattened in category-major (Fortran column-major) order.
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: start_params(:,:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_cd_iter
        real(dp), intent(in), optional :: tol
        type(mnlogit_results) :: fit
        real(dp), allocatable :: xd(:,:), start(:), score(:)
        real(dp) :: ll, se, nan
        integer :: n,k,j,m,h,a,b,active,constant_col
        logical :: valid

        n=size(y)
        fit%nobs=n
        fit%message='Need finite X(n,k) and contiguous outcome categories 0,...,J-1'
        if (n<2 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(x))) return
        if (any(y<0) .or. any(y>=100)) return
        j=maxval(y)+1
        if (j<2 .or. any([(count(y==h)==0,h=0,j-1)])) return
        fit%n_categories=j
        xd=x
        if (present(add_intercept)) then
            if (add_intercept) xd=add_constant(x)
        end if
        k=size(xd,2)
        fit%inserted_intercept=k>size(x,2)
        fit%nregressors=k
        m=k*(j-1)
        if (present(start_params)) then
            fit%message='start_params must have shape (k,J-1) and finite entries'
            if (size(start_params,1)/=k .or. size(start_params,2)/=j-1) return
            if (.not.all(ieee_is_finite(start_params))) return
            start=reshape(start_params,[m])
        end if
        ! Do not require full rank or n>m: positive ridge penalties can identify these models.
        fit%regularization=fit_conditional_enet(callback,m,n,alpha,l1_wt,alpha_vector, &
                                               start,refit,max_iter,max_cd_iter,tol,keep_l1_free=.true.)
        fit%status=fit%regularization%status
        fit%message=fit%regularization%message
        fit%converged=fit%regularization%converged
        fit%iterations=fit%regularization%iterations
        if (.not.allocated(fit%regularization%params)) return
        fit%exog=xd
        fit%params=reshape(fit%regularization%params,[k,j-1])
        fit%llf=fit%regularization%llf
        allocate(score(m))
        call evaluate(y,xd,fit%regularization%params,ll,valid,score=score)
        if (.not.valid) then
            fit%status=3
            fit%message='Final multinomial likelihood evaluation failed'
            fit%converged=.false.
            return
        end if
        fit%gradient_inf_norm=maxval(abs(score))/real(n,dp)
        fit%fittedvalues=mnlogit_probabilities(xd,fit%params,valid)
        if (.not.valid) then
            fit%status=3
            fit%message='Final multinomial probability evaluation failed'
            fit%converged=.false.
            return
        end if
        active=size(fit%regularization%selected)
        fit%df_model=active
        fit%df_resid=n-active
        constant_col=0
        do h=1,k
            if (abs(xd(1,h))<=1.0e-14_dp) cycle
            if (maxval(abs(xd(:,h)-xd(1,h)))<=1.0e-12_dp*max(1.0_dp,abs(xd(1,h)))) then
                constant_col=h
                exit
            end if
        end do
        if (constant_col>0) then
            do h=1,active
                if (mod(fit%regularization%selected(h)-1,k)+1==constant_col) fit%df_model=fit%df_model-1
            end do
        end if
        ! Active-parameter counts give descriptive, not selection-adjusted, AIC/BIC.
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(active,dp)
        fit%bic=-2.0_dp*fit%llf+log(real(n,dp))*real(active,dp)
        do h=0,j-1
            fit%llnull=fit%llnull+real(count(y==h),dp)*log(real(count(y==h),dp)/real(n,dp))
        end do
        fit%llr=2.0_dp*(fit%llf-fit%llnull)
        fit%prsquared=1.0_dp-fit%llf/fit%llnull
        if (.not.fit%regularization%refitted) return
        fit%cov_params=fit%regularization%cov_params
        allocate(fit%bse(k,j-1),fit%zvalues(k,j-1),fit%pvalues(k,j-1))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        fit%bse=0.0_dp
        fit%zvalues=nan
        fit%pvalues=nan
        do h=1,active
            a=mod(fit%regularization%selected(h)-1,k)+1
            b=(fit%regularization%selected(h)-1)/k+1
            se=sqrt(max(0.0_dp,fit%cov_params(fit%regularization%selected(h),fit%regularization%selected(h))))
            fit%bse(a,b)=se
            if (se>0.0_dp) then
                fit%zvalues(a,b)=fit%params(a,b)/se
                fit%pvalues(a,b)=erfc(abs(fit%zvalues(a,b))/sqrt(2.0_dp))
            end if
        end do
    contains
        subroutine callback(beta,llf,s,info,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: llf
            real(dp), intent(out) :: s(:)
            real(dp), intent(out) :: info(:,:)
            logical, intent(out) :: ok
            call evaluate(y,xd,beta,llf,ok,s,info)
        end subroutine callback
    end function mnlogit_fit_regularized

    subroutine mnlogit_loglike_score(y,x,params,llf,score,valid)
        !! Evaluate the exact log likelihood and analytic score at arbitrary coefficients.
        integer, intent(in) :: y(:)                  !! Categories 0,...,J-1 (n)
        real(dp), intent(in) :: x(:,:)               !! Design (n,k)
        real(dp), intent(in) :: params(:,:)          !! Parameters (k,J-1)
        real(dp), intent(out) :: llf                 !! Sum of categorical log likelihoods
        real(dp), allocatable, intent(out) :: score(:,:) !! Gradient (k,J-1)
        logical, intent(out) :: valid                !! True if dimensions and values are valid
        real(dp), allocatable :: flat(:)
        integer :: k,j
        k=size(x,2); j=size(params,2)+1
        allocate(score(k,j-1),flat(k*(j-1)))
        score=0.0_dp
        llf=0.0_dp
        if (size(params,1)/=k .or. size(y)/=size(x,1) .or. size(y)<1 .or. &
            k<1 .or. j<2 .or. any(y<0) .or. any(y>=j)) then
            valid=.false.
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(params))) then
            valid=.false.
            return
        end if
        call evaluate(y,x,reshape(params,[k*(j-1)]),llf,valid,score=flat)
        if (valid) score=reshape(flat,[k,j-1])
    end subroutine mnlogit_loglike_score

    subroutine mnlogit_information(x,params,information,valid)
        !! The expected Fisher information equals the negative observed Hessian.
        real(dp), intent(in) :: x(:,:)               !! Design (n,k)
        real(dp), intent(in) :: params(:,:)          !! Parameters (k,J-1)
        real(dp), allocatable, intent(out) :: information(:,:) !! Information (k*(J-1), k*(J-1))
        logical, intent(out) :: valid                !! Dimensions and arithmetic are valid
        integer :: k,j
        real(dp) :: ll
        integer, allocatable :: arbitrary_y(:)
        k=size(x,2);j=size(params,2)+1
        allocate(information(k*(j-1),k*(j-1)))
        information=0.0_dp
        valid=.false.
        if (size(x,1)<1 .or. k<1 .or. j<2 .or. size(params,1)/=k) return
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(params))) return
        ! The Hessian does not depend on the actual response labels.
        allocate(arbitrary_y(size(x,1)))
        arbitrary_y=0
        call evaluate(arbitrary_y,x,reshape(params,[k*(j-1)]),ll,valid,information=information)
    end subroutine mnlogit_information

    function mnlogit_probabilities(x,params,valid) result(probs)
        !! Numerically stable softmax with category 0 as the reference.
        real(dp), intent(in) :: x(:,:)               !! Exogenous matrix (n,k)
        real(dp), intent(in) :: params(:,:)          !! Coefficients (k,J-1)
        logical, intent(out), optional :: valid      !! Success indicator
        real(dp), allocatable :: probs(:,:)         !! Predicted category probabilities (n,J)
        real(dp), allocatable :: eta(:,:)
        real(dp) :: scale,denom
        integer :: i,n,j
        n=size(x,1);j=size(params,2)+1
        allocate(probs(n,j))
        probs=0.0_dp
        if (present(valid)) valid=.false.
        if (n<1.or.size(x,2)<1.or.size(params,1)/=size(x,2).or.j<2) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params))) return
        eta=matmul(x,params)
        if (.not.all(ieee_is_finite(eta))) return
        do i=1,n
            scale=max(0.0_dp,maxval(eta(i,:)))
            denom=exp(-scale)+sum(exp(eta(i,:)-scale))
            probs(i,1)=exp(-scale)/denom
            probs(i,2:j)=exp(eta(i,:)-scale)/denom
        end do
        if (present(valid)) valid=.true.
    end function mnlogit_probabilities

    function mnlogit_predict(fit,xnew,valid) result(probs)
        !! Predict at new rows, with an inserted constant handled automatically.
        class(mnlogit_results), intent(in) :: fit     !! Successful fit
        real(dp), intent(in) :: xnew(:,:)            !! New design, with or without inserted constant
        logical, intent(out), optional :: valid      !! Prediction success
        real(dp), allocatable :: probs(:,:)         !! Probabilities (nnew,J)
        real(dp), allocatable :: design(:,:)
        integer :: k
        if (present(valid)) valid=.false.
        if ((fit%status/=0.and.fit%status/=4).or..not.allocated(fit%params)) then
            allocate(probs(0,0))
            return
        end if
        k=fit%nregressors
        if (fit%inserted_intercept.and.size(xnew,2)==k-1) then
            ! Do not use add_constant here: with a single prediction row, every
            ! predictor appears constant and its heuristic would omit the intercept.
            allocate(design(size(xnew,1),k))
            design(:,1)=1.0_dp
            design(:,2:k)=xnew
        else
            design=xnew
        end if
        if (size(design,2)/=k) then
            allocate(probs(0,0))
            return
        end if
        probs=mnlogit_probabilities(design,fit%params,valid)
    end function mnlogit_predict

    function mnlogit_marginal_effects(fit,x,at,method,dummy,count,atexog,alpha) result(res)
        !! Marginal effects on each outcome probability (or log probability).
        !! x optionally replaces the training design used to identify variable types.
        class(mnlogit_results), intent(in) :: fit
        real(dp), intent(in), optional :: x(:,:)
        character(len=*), intent(in), optional :: at,method
        logical, intent(in), optional :: dummy,count
        real(dp), intent(in), optional :: atexog(:,:)
        real(dp), intent(in), optional :: alpha
        type(mnlogit_marginal_effects_results) :: res
        real(dp), allocatable :: reference(:,:), design(:,:), b(:,:), row(:), tmp(:), p(:), lp(:), &
            p0(:), p1(:), lp0(:), lp1(:), row0(:), row1(:), centered(:,:), effect(:,:), &
            jac(:,:), cov(:,:), intermediate(:,:)
        integer, allocatable :: indices(:), kinds(:)
        logical :: discrete, counts, logy, logx, per_obs, valid, binary
        integer :: k,j,n,r,m,d,h,i,c,l,a,v,idx,col,nref
        real(dp) :: scale,delta,term,fac,step,critical,variance,roundoff,nan,invn,lower,upper
        character(len=:), allocatable :: where_at,transform

        res%message='Need a successful multinomial fit with finite coefficients'
        if ((fit%status/=0.and.fit%status/=4).or..not.allocated(fit%params)) return
        k=size(fit%params,1); j=size(fit%params,2)+1; m=k*(j-1)
        if (k<1.or.j<2.or..not.all(ieee_is_finite(fit%params))) return
        res%message='Invalid marginal-effect evaluation option or transformation'
        where_at='overall'; transform='dydx'
        if (present(at)) where_at=trim(adjustl(at))
        if (present(method)) transform=trim(adjustl(method))
        select case(where_at)
        case('overall','mean','median','zero','all')
        case default
            return
        end select
        select case(transform)
        case('dydx','eydx','dyex','eyex')
        case default
            return
        end select
        res%at=where_at; res%method=transform
        logy=transform(1:2)=='ey'; logx=transform(3:4)=='ex'; per_obs=where_at=='all'
        discrete=.false.; counts=.false.
        if (present(dummy)) discrete=dummy
        if (present(count)) counts=count
        res%message='Discrete effects require dydx or eydx and overall, mean or all'
        if ((discrete.or.counts).and.(logx.or.where_at=='median'.or.where_at=='zero')) return
        res%alpha=0.05_dp
        if (present(alpha)) res%alpha=alpha
        res%message='alpha must be finite, strictly between zero and one'
        if (.not.ieee_is_finite(res%alpha)) return
        if (res%alpha<=0.0_dp.or.res%alpha>=1.0_dp.or.0.5_dp*res%alpha<=0.0_dp) return
        res%message='Supply a finite reference design (or fit a model with a stored design)'
        if (present(x)) then
            call margins_design(x,fit%inserted_intercept,k,reference,valid)
            if (.not.valid) return
        else if (allocated(fit%exog)) then
            call margins_design(fit%exog,fit%inserted_intercept,k,reference,valid)
            if (.not.valid) return
        else
            return
        end if
        nref=size(reference,1)
        allocate(indices(k),kinds(k)); r=0
        do h=1,k
            lower=minval(reference(:,h)); upper=maxval(reference(:,h))
            if (lower==upper) cycle ! exclude all constant columns, not just an intercept
            r=r+1; indices(r)=h; kinds(r)=0
            binary=lower==0.0_dp.and.upper==1.0_dp.and.all(reference(:,h)==anint(reference(:,h)))
            if (binary.and.discrete) kinds(r)=1
            if (counts.and..not.binary.and.lower>=0.0_dp.and. &
                all(reference(:,h)==anint(reference(:,h)))) kinds(r)=2
        end do
        res%message='No nonconstant regressors in the reference design'
        if (r==0) return
        res%regressor_index=indices(:r); res%regressor_type=kinds(:r)
        res%message='Invalid evaluation design'
        if (present(atexog)) then
            call margins_design(atexog,fit%inserted_intercept,k,design,valid)
            if (.not.valid) return
        else
            design=reference
        end if
        n=size(design,1)
        select case(where_at)
        case('mean')
            ! Scale before summing to avoid overflowing the unscaled column sums.
            design=reshape(sum(design/real(n,dp),dim=1),[1,k])
        case('median')
            allocate(tmp(n),row(k))
            do h=1,k
                tmp=design(:,h)
                call margins_sort(tmp,1,n)
                row(h)=0.5_dp*tmp((n+1)/2)+0.5_dp*tmp(n/2+1)
            end do
            design=reshape(row,[1,k]); deallocate(tmp,row)
        case('zero')
            allocate(row(k)); row=reference(1,:)
            row(indices(:r))=0.0_dp
            design=reshape(row,[1,k]); deallocate(row)
        end select
        n=size(design,1); d=r*j; res%n_eval=n; res%n_categories=j
        invn=1.0_dp/real(n,dp)
        allocate(b(k,j),row(k),row0(k),row1(k),p(j),lp(j),p0(j),p1(j),lp0(j),lp1(j), &
            centered(k,j),effect(r,j))
        b(:,1)=0.0_dp; b(:,2:)=fit%params
        if (per_obs) then
            allocate(res%margeff_obs(n,r,j))
        else
            allocate(res%margeff(r,j),jac(d,m)); res%margeff=0.0_dp; jac=0.0_dp
        end if
        res%message='Nonfinite probability or marginal-effect calculation'
        do i=1,n
            row=design(i,:)
            call margins_softmax(row,b,p,lp,valid)
            if (.not.valid) return
            ! Coefficient minus the probability-weighted average, computed with
            ! pairwise differences to preserve small dominant-category effects.
            do c=1,j
                centered(:,c)=0.0_dp
                do l=1,j
                    if (l==c) cycle
                    centered(:,c)=centered(:,c)+p(l)*(b(:,c)-b(:,l))
                end do
            end do
            do v=1,r
                h=indices(v)
                if (kinds(v)==0) then
                    fac=1.0_dp
                    if (logx) fac=row(h)
                    do c=1,j
                        scale=fac
                        if (.not.logy) scale=scale*p(c)
                        effect(v,c)=scale*centered(h,c)
                        if (per_obs) cycle
                        idx=(c-1)*r+v
                        do l=2,j
                            ! Avoid 1-P_l cancellation in dominant categories.
                            delta=-p(l)
                            if (c==l) delta=sum(p(:l-1))+sum(p(l+1:))
                            do a=1,k
                                col=(l-2)*k+a
                                term=-row(a)*p(l)*centered(h,l)
                                if (a==h) term=term+delta
                                if (.not.logy) term=term+centered(h,c)*delta*row(a)
                                jac(idx,col)=jac(idx,col)+invn*scale*term
                            end do
                        end do
                    end do
                else
                    row0=row; row1=row; step=1.0_dp
                    if (kinds(v)==1) then
                        row0(h)=0.0_dp; row1(h)=1.0_dp
                    else
                        row0(h)=row(h)-1.0_dp; row1(h)=row(h)+1.0_dp; step=0.5_dp
                    end if
                    call margins_softmax(row0,b,p0,lp0,valid)
                    if (.not.valid) return
                    call margins_softmax(row1,b,p1,lp1,valid)
                    if (.not.valid) return
                    if (logy) then
                        effect(v,:)=step*(lp1-lp0)
                    else
                        effect(v,:)=step*(p1-p0)
                    end if
                    if (per_obs) cycle
                    do c=1,j
                        idx=(c-1)*r+v
                        do l=2,j
                            lower=-p0(l); upper=-p1(l)
                            if (c==l) then
                                lower=sum(p0(:l-1))+sum(p0(l+1:))
                                upper=sum(p1(:l-1))+sum(p1(l+1:))
                            end if
                            if (.not.logy) then
                                lower=lower*p0(c); upper=upper*p1(c)
                            end if
                            do a=1,k
                                col=(l-2)*k+a
                                jac(idx,col)=jac(idx,col)+invn*step*(upper*row1(a)-lower*row0(a))
                            end do
                        end do
                    end do
                end if
            end do
            if (.not.all(ieee_is_finite(effect))) return
            if (per_obs) then
                res%margeff_obs(i,:,:)=effect
            else
                res%margeff=res%margeff+invn*effect
            end if
        end do
        res%status=0; res%message='OK'
        if (per_obs) return
        if (.not.all(ieee_is_finite(jac)).or..not.all(ieee_is_finite(res%margeff))) then
            res%status=2; res%message='Nonfinite marginal effects or Jacobian'; return
        end if
        res%jacobian=jac
        if (.not.allocated(fit%cov_params)) then
            res%message='OK; coefficient covariance unavailable, point estimates only'
            return
        end if
        res%status=2; res%message='Invalid coefficient covariance or delta-method variance'
        if (any(shape(fit%cov_params)/=[m,m])) return
        if (.not.all(ieee_is_finite(fit%cov_params))) return
        cov=0.5_dp*fit%cov_params+0.5_dp*transpose(fit%cov_params)
        intermediate=matmul(jac,cov)
        res%margeff_cov=matmul(intermediate,transpose(jac))
        if (.not.all(ieee_is_finite(res%margeff_cov))) return
        res%margeff_cov=0.5_dp*res%margeff_cov+0.5_dp*transpose(res%margeff_cov)
        allocate(res%margeff_se(r,j),res%zvalues(r,j),res%pvalues(r,j),res%lower(r,j),res%upper(r,j))
        critical=normal_isf(0.5_dp*res%alpha)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        do c=1,j
            do v=1,r
                idx=(c-1)*r+v
                variance=res%margeff_cov(idx,idx)
                roundoff=128.0_dp*epsilon(1.0_dp)*sum(abs(intermediate(idx,:)*jac(idx,:)))
                if (variance< -roundoff) return
                variance=max(variance,0.0_dp); res%margeff_cov(idx,idx)=variance
                res%margeff_se(v,c)=sqrt(variance)
                res%lower(v,c)=res%margeff(v,c)-critical*res%margeff_se(v,c)
                res%upper(v,c)=res%margeff(v,c)+critical*res%margeff_se(v,c)
                res%zvalues(v,c)=nan; res%pvalues(v,c)=nan
                if (variance>0.0_dp) then
                    res%zvalues(v,c)=res%margeff(v,c)/res%margeff_se(v,c)
                    res%pvalues(v,c)=erfc(abs(res%zvalues(v,c))/sqrt(2.0_dp))
                end if
            end do
        end do
        res%has_inference=.true.; res%status=0; res%message='OK'
    end function mnlogit_marginal_effects

    subroutine margins_design(x,inserted,k,design,valid)
        real(dp), intent(in) :: x(:,:)
        logical, intent(in) :: inserted
        integer, intent(in) :: k
        real(dp), allocatable, intent(out) :: design(:,:)
        logical, intent(out) :: valid
        valid=.false.
        if (size(x,1)<1.or..not.all(ieee_is_finite(x))) return
        if (inserted.and.size(x,2)==k-1) then
            allocate(design(size(x,1),k)); design(:,1)=1.0_dp; design(:,2:)=x
        else if (size(x,2)==k) then
            design=x
        else
            return
        end if
        valid=.true.
    end subroutine margins_design

    subroutine margins_softmax(x,b,p,lp,valid)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: b(:,:)
        real(dp), intent(out) :: p(:)
        real(dp), intent(out) :: lp(:)
        logical, intent(out) :: valid
        real(dp) :: shift,denom
        lp=matmul(x,b)
        valid=all(ieee_is_finite(lp))
        if (.not.valid) return
        shift=maxval(lp); lp=lp-shift
        p=exp(lp); denom=sum(p); p=p/denom; lp=lp-log(denom)
        valid=all(ieee_is_finite(lp))
    end subroutine margins_softmax

    recursive subroutine margins_sort(x,lo,hi)
        real(dp), intent(inout) :: x(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: i,j
        real(dp) :: pivot,t
        if (lo>=hi) return
        i=lo; j=hi; pivot=x(lo+(hi-lo)/2)
        do
            do while (x(i)<pivot)
                i=i+1
            end do
            do while (x(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            t=x(i); x(i)=x(j); x(j)=t
            i=i+1; j=j-1
            if (i>j) exit
        end do
        if (lo<j) call margins_sort(x,lo,j)
        if (i<hi) call margins_sort(x,i,hi)
    end subroutine margins_sort

    subroutine evaluate(y,x,theta,llf,valid,score,information)
        !! Shared stable log-softmax, score, and exact Fisher information.
        integer, intent(in) :: y(:)                  !! Outcomes (n), category 0 is baseline
        real(dp), intent(in) :: x(:,:)               !! Design (n,k)
        real(dp), intent(in) :: theta(:)             !! Category-major parameter blocks
        real(dp), intent(out) :: llf                 !! Log likelihood
        logical, intent(out) :: valid                !! Finite arithmetic and valid shape
        real(dp), intent(out), optional :: score(:)  !! Gradient of log likelihood
        real(dp), intent(out), optional :: information(:,:) !! Negative Hessian of log likelihood
        real(dp), allocatable :: eta(:,:), prob(:)
        real(dp) :: denom, scale, weight
        integer :: i,a,b,c,d,n,k,j,m,u,v
        valid=.false.
        llf=0.0_dp
        n=size(y);k=size(x,2);m=size(theta)
        if (n<1.or.k<1.or.size(x,1)/=n) return
        if (mod(m,k)/=0.or.m<k) return
        j=m/k+1
        if (any(y<0).or.any(y>=j)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(theta))) return
        if (present(score)) then
            if (size(score)/=m) return
            score=0.0_dp
        end if
        if (present(information)) then
            if (size(information,1)/=m.or.size(information,2)/=m) return
            information=0.0_dp
        end if
        allocate(prob(j))
        eta=matmul(x,reshape(theta,[k,j-1]))
        if (.not.all(ieee_is_finite(eta))) return
        do i=1,n
            scale=max(0.0_dp,maxval(eta(i,:)))
            denom=exp(-scale)+sum(exp(eta(i,:)-scale))
            prob(1)=exp(-scale)/denom
            prob(2:j)=exp(eta(i,:)-scale)/denom
            if (y(i)==0) then
                llf=llf-scale-log(denom)
            else
                llf=llf+eta(i,y(i))-scale-log(denom)
            end if
            if (present(score)) then
                do a=1,j-1
                    u=(a-1)*k
                    weight=-prob(a+1)
                    if (y(i)==a) weight=weight+1.0_dp
                    score(u+1:u+k)=score(u+1:u+k)+weight*x(i,:)
                end do
            end if
            if (present(information)) then
                do a=1,j-1
                    u=(a-1)*k
                    do b=1,j-1
                        v=(b-1)*k
                        weight=-prob(a+1)*prob(b+1)
                        if (a==b) weight=weight+prob(a+1)
                        do c=1,k
                            do d=1,k
                                information(u+c,v+d)=information(u+c,v+d)+weight*x(i,c)*x(i,d)
                            end do
                        end do
                    end do
                end do
            end if
        end do
        valid=ieee_is_finite(llf)
        if (present(score)) valid=valid.and.all(ieee_is_finite(score))
        if (present(information)) valid=valid.and.all(ieee_is_finite(information))
    end subroutine evaluate

    subroutine solve_spd(a,b,x,valid)
        !! Solve A*x=b for a symmetric positive-definite matrix without BLAS/LAPACK.
        real(dp), intent(in) :: a(:,:)               !! SPD matrix (m,m)
        real(dp), intent(in) :: b(:)                 !! RHS (m)
        real(dp), intent(out) :: x(:)                !! Solution (m)
        logical, intent(out) :: valid                !! Factorization succeeded
        real(dp) :: l(size(b),size(b)), tmp(size(b))
        integer :: m,i,status
        m=size(b)
        valid=.false.
        x=0.0_dp
        if (size(a,1)/=m.or.size(a,2)/=m.or.size(x)/=m) return
        call cholesky_lower(a,l,status)
        if (status/=linalg_status_success) return
        call solve_lower(l,b,tmp,status)
        if (status/=linalg_status_success) return
        do i=m,1,-1
            x(i)=(tmp(i)-dot_product(l(i+1:m,i),x(i+1:m)))/l(i,i)
        end do
        valid=all(ieee_is_finite(x))
    end subroutine solve_spd

    subroutine inverse_spd(a,ainv,valid)
        !! Invert a positive-definite information matrix by Cholesky solves.
        real(dp), intent(in) :: a(:,:)               !! SPD information matrix (m,m)
        real(dp), intent(out) :: ainv(:,:)           !! Covariance matrix (m,m)
        logical, intent(out) :: valid                !! True for finite SPD inverse
        integer :: i,m
        real(dp) :: rhs(size(a,1)),solution(size(a,1))
        m=size(a,1)
        valid=.false.
        ainv=0.0_dp
        if (size(a,2)/=m.or.size(ainv,1)/=m.or.size(ainv,2)/=m) return
        do i=1,m
            rhs=0.0_dp
            rhs(i)=1.0_dp
            call solve_spd(a,rhs,solution,valid)
            if (.not.valid) return
            ainv(:,i)=solution
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        valid=all(ieee_is_finite(ainv))
        do i=1,m
            if (ainv(i,i)<=0.0_dp) valid=.false.
        end do
    end subroutine inverse_spd
end module statsmodels_mnlogit
