! SPDX-License-Identifier: MIT
! Unconditional baseline-category multinomial logit maximum likelihood.
! Independently implemented from the mathematical specification of
! statsmodels.discrete.discrete_model.MNLogit (statsmodels 0.14.6).
! No Python statsmodels source code is copied.
module statsmodels_mnlogit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : add_constant, ols, regression_results
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp = real64
    public :: mnlogit_fit, multinomial_logit_fit, mnlogit_results
    public :: mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities

    type :: mnlogit_results
        !! Category 0 is the reference. Column j of params describes category j vs 0.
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
        integer :: status = 1                       !! 0 success; 1 invalid; 2 not converged; 3 singular
        logical :: converged = .false.              !! Optimizer reached score tolerance
        logical :: inserted_intercept = .false.     !! add_constant inserted a column
        character(len=160) :: message = 'Not fitted' !! Error or convergence diagnostic
    contains
        procedure :: predict => mnlogit_predict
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
        if (fit%status/=0.or..not.allocated(fit%params)) then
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
