! SPDX-License-Identifier: MIT
! Independent Fortran implementation of proportional-odds / ordered-Probit MLE.
! No statsmodels source code copied.  Categories are 0,1,...,J-1.
module statsmodels_ordered
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only: normal_isf
    use statsmodels_regression, only: ols, regression_results
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    real(dp), parameter :: invsqrt2pi=0.3989422804014326779399460599344_dp
    public :: ordered_results, ordered_logit_fit, ordered_probit_fit, ordered_fit

    public :: ordered_marginal_effects, ordered_marginal_effects_results

    interface ordered_fit
        module procedure ordered_fit_integer, ordered_fit_real
    end interface
    interface ordered_logit_fit
        module procedure ordered_logit_integer, ordered_logit_real
    end interface
    interface ordered_probit_fit
        module procedure ordered_probit_integer, ordered_probit_real
    end interface

    type :: ordered_marginal_effects_results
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
        real(dp), allocatable :: jacobian(:,:)       !! category-major effects; slopes then transformed cuts
        real(dp), allocatable :: margeff_cov(:,:), margeff_se(:,:), zvalues(:,:), pvalues(:,:)
        real(dp), allocatable :: lower(:,:), upper(:,:)
    end type ordered_marginal_effects_results

    type :: ordered_results
        !! Ordered regression MLE; params=[beta, first_cut, log(successive_cut_gaps)].
        real(dp), allocatable :: exog(:,:)           !! original training design
        real(dp), allocatable :: params(:)           !! statsmodels-compatible unconstrained coordinates
        real(dp), allocatable :: thresholds(:)       !! finite cutpoints, size J-1, strictly increasing
        real(dp), allocatable :: bse(:)              !! observed-information standard errors of params
        real(dp), allocatable :: cov_params(:,:)     !! covariance of unconstrained parameters
        real(dp), allocatable :: zvalues(:)          !! normal-reference z statistics
        real(dp), allocatable :: pvalues(:)          !! two-sided normal p-values
        real(dp), allocatable :: fitted_probabilities(:,:) !! probabilities, shape (n,J)
        real(dp), allocatable :: fittedvalues(:)     !! expected ordinal code (0,...,J-1)
        real(dp) :: llf=0.0_dp                       !! maximized log likelihood
        real(dp) :: aic=0.0_dp                       !! Akaike information criterion
        real(dp) :: bic=0.0_dp                       !! Bayesian information criterion
        real(dp) :: gradient_inf_norm=0.0_dp         !! final score infinity norm
        integer :: nobs=0                            !! number of observations
        integer :: n_categories=0                    !! number of ordered response categories
        integer :: n_exog=0                          !! number of slopes (no intercept permitted)
        integer :: iterations=0                      !! accepted BFGS iterations
        integer :: status=1                          !! zero on successful fit
        logical :: converged=.false.                 !! optimization converged
        character(len=8) :: link=''                   !! 'logit' or 'probit'
        character(len=160) :: message='Not fitted'    !! status explanation
    contains
        procedure :: predict_proba => ordered_predict_proba
        procedure :: predict => ordered_predict
        procedure :: get_margeff => ordered_get_margeff
    end type ordered_results
contains
    function ordered_logit_integer(y,x,max_iter,tol) result(fit)
        integer, intent(in) :: y(:)                   !! response codes in 0,...,J-1
        real(dp), intent(in) :: x(:,:)               !! predictor matrix (n,k) WITHOUT an intercept
        integer, optional, intent(in) :: max_iter    !! max BFGS iterations, default 500
        real(dp), optional, intent(in) :: tol        !! score tolerance, default 1e-6
        type(ordered_results) :: fit                 !! fitted results
        fit=ordered_fit_integer(y,x,'logit',max_iter,tol)
    end function ordered_logit_integer

    function ordered_logit_real(y,x,max_iter,tol) result(fit)
        real(dp), intent(in) :: y(:)                 !! integer-valued response as real64
        real(dp), intent(in) :: x(:,:)               !! predictor matrix (n,k)
        integer, optional, intent(in) :: max_iter    !! iteration cap
        real(dp), optional, intent(in) :: tol        !! score tolerance
        type(ordered_results) :: fit                 !! fitted results
        fit=ordered_fit_real(y,x,'logit',max_iter,tol)
    end function ordered_logit_real

    function ordered_probit_integer(y,x,max_iter,tol) result(fit)
        integer, intent(in) :: y(:)                   !! response codes in 0,...,J-1
        real(dp), intent(in) :: x(:,:)               !! predictor matrix (n,k), no intercept
        integer, optional, intent(in) :: max_iter    !! iteration cap
        real(dp), optional, intent(in) :: tol        !! score tolerance
        type(ordered_results) :: fit                 !! fitted results
        fit=ordered_fit_integer(y,x,'probit',max_iter,tol)
    end function ordered_probit_integer

    function ordered_probit_real(y,x,max_iter,tol) result(fit)
        real(dp), intent(in) :: y(:)                 !! integer-coded responses as real64
        real(dp), intent(in) :: x(:,:)               !! predictor matrix (n,k), no intercept
        integer, optional, intent(in) :: max_iter    !! iteration cap
        real(dp), optional, intent(in) :: tol        !! score tolerance
        type(ordered_results) :: fit                 !! fitted results
        fit=ordered_fit_real(y,x,'probit',max_iter,tol)
    end function ordered_probit_real

    function ordered_fit_real(y,x,link,max_iter,tol) result(fit)
        real(dp), intent(in) :: y(:)                 !! category codes as real64
        real(dp), intent(in) :: x(:,:)               !! predictor matrix (n,k)
        character(len=*), intent(in) :: link         !! 'logit' or 'probit'
        integer, optional, intent(in) :: max_iter    !! iteration cap
        real(dp), optional, intent(in) :: tol        !! convergence tolerance
        type(ordered_results) :: fit                 !! fitted results
        if (.not. all(ieee_is_finite(y))) then
            fit%message='Nonfinite outcome'
            return
        end if
        if (any(y<0.0_dp) .or. any(y>real(huge(0)/2,dp))) then
            fit%message='Invalid category codes'
            return
        end if
        if (any(y/=anint(y))) then
            fit%message='Categories must be integers 0,...,J-1'
            return
        end if
        fit=ordered_fit_integer(int(y),x,link,max_iter,tol)
    end function ordered_fit_real

    function ordered_fit_integer(y,x,link,max_iter,tol) result(fit)
        integer, intent(in) :: y(:)                  !! ordered categories, 0,...,J-1
        real(dp), intent(in) :: x(:,:)               !! design (n,k) with NO constant
        character(len=*), intent(in) :: link         !! 'logit' or 'probit'
        integer, optional, intent(in) :: max_iter    !! max BFGS iterations, default 500
        real(dp), optional, intent(in) :: tol        !! score convergence tolerance, default 1e-6
        type(ordered_results) :: fit                 !! estimated model and inference
        type(regression_results) :: initial_regression
        integer :: n,k,j,m,cat,maxit,info
        real(dp), allocatable :: theta(:),cumul(:),thresholds(:),covariance(:,:),tmp(:)
        real(dp) :: convergence,cut,loglik,p
        logical :: success
        n=size(y)
        k=size(x,2)
        fit%nobs=n
        fit%n_exog=k
        fit%link=link
        if (trim(link)/='logit' .and. trim(link)/='probit') then
            fit%message='Link must be logit or probit'
            return
        end if
        if (n<10 .or. size(x,1)/=n .or. k<1 .or. k>=n-3) then
            fit%message='Need n>=10 and x(n,k) without constant, k<n-3'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            fit%message='Nonfinite predictor'
            return
        end if
        if (minval(y)/=0 .or. maxval(y)<2 .or. maxval(y)>n-5) then
            fit%message='Need at least three ordered categories 0,...,J-1'
            return
        end if
        j=maxval(y)+1
        fit%n_categories=j
        if (n<=k+j) then
            fit%message='Insufficient observations for all parameters'
            return
        end if
        do cat=0,j-1
            if (count(y==cat)<2) then
                fit%message='Each category must contain at least two observations'
                return
            end if
        end do
        do cat=1,k
            if (maxval(x(:,cat))-minval(x(:,cat)) <= &
                1.0e-12_dp*max(1.0_dp,maxval(abs(x(:,cat))))) then
                fit%message='Ordered models must not include an intercept or constant column'
                return
            end if
        end do
        initial_regression=ols(real(y,dp),x)
        if (initial_regression%status/=0 .or. initial_regression%rank/=k) then
            fit%message='Design matrix is rank deficient'
            return
        end if
        maxit=500
        if (present(max_iter)) maxit=max_iter
        convergence=1.0e-6_dp
        if (present(tol)) convergence=tol
        if (maxit<1 .or. .not. ieee_is_finite(convergence) .or. convergence<=0.0_dp) then
            fit%message='max_iter and tol must be positive'
            return
        end if
        m=k+j-1
        allocate(theta(m),cumul(j-1),thresholds(j-1),covariance(m,m))
        theta=0.0_dp
        do cat=1,j-1
            p=real(count(y<cat),dp)/real(n,dp)
            cumul(cat)=inverse_link_cdf(p,link)
        end do
        theta(k+1)=cumul(1)
        do cat=2,j-1
            theta(k+cat)=log(max(1.0e-9_dp,cumul(cat)-cumul(cat-1)))
        end do
        call optimize_ordered(y,x,link,theta,maxit,convergence,fit%iterations,fit%gradient_inf_norm,success)
        if (.not. success) then
            fit%message='Ordered MLE optimizer did not converge'
            return
        end if
        fit%converged=.true.
        call ordered_covariance(y,x,link,theta,covariance,info)
        if (info/=linalg_status_success) then
            fit%message='Observed information is not positive definite'
            fit%converged=.false.
            return
        end if
        call ordered_thresholds(theta,k,thresholds)
        fit%params=theta
        fit%thresholds=thresholds
        fit%cov_params=covariance
        allocate(fit%bse(m),fit%zvalues(m),fit%pvalues(m))
        do cat=1,m
            if (.not. ieee_is_finite(covariance(cat,cat)) .or. covariance(cat,cat)<=0.0_dp) then
                fit%message='Invalid standard error'
                fit%converged=.false.
                return
            end if
            fit%bse(cat)=sqrt(covariance(cat,cat))
        end do
        fit%zvalues=fit%params/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        fit%fitted_probabilities=ordered_probabilities(x,theta,k,link)
        fit%fittedvalues=matmul(fit%fitted_probabilities, &
            [(real(cat-1,dp),cat=1,j)])
        call ordered_likelihood_score(y,x,link,theta,loglik,tmp,success)
        if (.not. success) then
            fit%message='Invalid likelihood at fitted parameters'
            fit%converged=.false.
            return
        end if
        fit%llf=loglik
        fit%aic=-2.0_dp*loglik+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*loglik+log(real(n,dp))*real(m,dp)
        fit%exog=x
        fit%status=0
        fit%message='OK'
    end function ordered_fit_integer

    subroutine link_cdf_pdf(z,link,cdf,density)
        real(dp), intent(in) :: z                    !! location relative to cutpoint
        character(len=*), intent(in) :: link         !! 'logit' or 'probit'
        real(dp), intent(out) :: cdf                  !! cumulative probability
        real(dp), intent(out) :: density              !! derivative of CDF
        real(dp) :: e
        if (link=='logit') then
            if (z>=0.0_dp) then
                e=exp(-z)
                cdf=1.0_dp/(1.0_dp+e)
            else
                e=exp(z)
                cdf=e/(1.0_dp+e)
            end if
            density=cdf*(1.0_dp-cdf)
        else
            cdf=0.5_dp*erfc(-z/sqrt2)
            density=invsqrt2pi*exp(-0.5_dp*z*z)
        end if
    end subroutine link_cdf_pdf

    function inverse_link_cdf(p,link) result(root)
        real(dp), intent(in) :: p                   !! probability strictly between 0 and 1
        character(len=*), intent(in) :: link        !! link family
        real(dp) :: root                            !! inverse cumulative distribution
        real(dp) :: left,right,mid,val,dens
        integer :: j
        if (link=='logit') then
            root=log(p/(1.0_dp-p))
        else
            left=-12.0_dp
            right=12.0_dp
            do j=1,70
                mid=0.5_dp*(left+right)
                call link_cdf_pdf(mid,link,val,dens)
                if (val<p) then
                    left=mid
                else
                    right=mid
                end if
            end do
            root=0.5_dp*(left+right)
        end if
    end function inverse_link_cdf

    subroutine ordered_thresholds(theta,k,cuts)
        real(dp), intent(in) :: theta(:)             !! [beta,cut1, log(gap2),...]
        integer, intent(in) :: k                     !! regression coefficient count
        real(dp), intent(out) :: cuts(:)             !! increasing finite cutpoints
        integer :: j
        cuts(1)=theta(k+1)
        do j=2,size(cuts)
            cuts(j)=cuts(j-1)+exp(theta(k+j))
        end do
    end subroutine ordered_thresholds

    subroutine ordered_likelihood_score(y,x,link,theta,ll,score,valid)
        integer, intent(in) :: y(:)                  !! categories 0,...,J-1
        real(dp), intent(in) :: x(:,:)               !! n-by-k explanatory variables
        character(len=*), intent(in) :: link         !! logit or probit
        real(dp), intent(in) :: theta(:)             !! optimizer coordinates
        real(dp), intent(out) :: ll                  !! log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! analytic gradient
        logical, intent(out) :: valid                !! finite likelihood and derivatives
        integer :: n,k,j,cat,i
        real(dp), allocatable :: cuts(:),cutscore(:),eta(:)
        real(dp) :: upper,lower,fu,fl,p,du,dl,grad_eta
        n=size(y)
        k=size(x,2)
        j=size(theta)-k+1
        allocate(score(size(theta)),cuts(j-1),cutscore(j-1))
        score=0.0_dp
        cutscore=0.0_dp
        ll=0.0_dp
        valid=.false.
        if (any(abs(theta(k+2:))>45.0_dp)) return
        call ordered_thresholds(theta,k,cuts)
        if (.not. all(ieee_is_finite(cuts))) return
        eta=matmul(x,theta(1:k))
        if (.not. all(ieee_is_finite(eta))) return
        do i=1,n
            cat=y(i)+1
            if (cat==j) then
                upper=1.0_dp
                fu=0.0_dp
            else
                call link_cdf_pdf(cuts(cat)-eta(i),link,upper,fu)
            end if
            if (cat==1) then
                lower=0.0_dp
                fl=0.0_dp
            else
                call link_cdf_pdf(cuts(cat-1)-eta(i),link,lower,fl)
            end if
            p=upper-lower
            if (p<=1.0e-280_dp .or. .not. ieee_is_finite(p)) return
            ll=ll+log(p)
            grad_eta=(fl-fu)/p
            score(1:k)=score(1:k)+grad_eta*x(i,:)
            if (cat<j) cutscore(cat)=cutscore(cat)+fu/p
            if (cat>1) cutscore(cat-1)=cutscore(cat-1)-fl/p
        end do
        score(k+1)=sum(cutscore)
        do cat=2,j-1
            score(k+cat)=exp(theta(k+cat))*sum(cutscore(cat:))
        end do
        valid=ieee_is_finite(ll) .and. all(ieee_is_finite(score))
    end subroutine ordered_likelihood_score

    subroutine optimize_ordered(y,x,link,theta,maxit,tolerance,iterations,gradnorm,success)
        integer, intent(in) :: y(:)                   !! categories
        real(dp), intent(in) :: x(:,:)               !! design
        character(len=*), intent(in) :: link         !! link
        real(dp), intent(inout) :: theta(:)          !! initial/fitted coordinates
        integer, intent(in) :: maxit                 !! iteration cap
        real(dp), intent(in) :: tolerance            !! convergence tolerance
        integer, intent(out) :: iterations           !! accepted iteration count
        real(dp), intent(out) :: gradnorm            !! score infinity norm
        logical, intent(out) :: success              !! converged flag
        real(dp), allocatable :: h(:,:),identity(:,:),g(:),gnew(:),stepvec(:),delta(:), &
            trial(:),direction(:),score(:),score_new(:),tmp(:,:)
        real(dp) :: ll,trial_ll,step,slope,ys,rho
        integer :: m,j,it,t
        logical :: valid,trial_valid,accepted
        m=size(theta)
        allocate(h(m,m),identity(m,m))
        identity=0.0_dp
        do j=1,m
            identity(j,j)=1.0_dp
        end do
        h=identity
        iterations=0
        success=.false.
        call ordered_likelihood_score(y,x,link,theta,ll,score,valid)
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
            direction=-matmul(h,g)
            slope=dot_product(g,direction)
            if (.not. ieee_is_finite(slope) .or. slope>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                h=identity
                direction=-g
                slope=-dot_product(g,g)
            end if
            step=1.0_dp
            accepted=.false.
            do t=1,58
                trial=theta+step*direction
                call ordered_likelihood_score(y,x,link,trial,trial_ll,score_new,trial_valid)
                if (trial_valid) then
                    if (-trial_ll<=-ll+1.0e-4_dp*step*slope) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step/2.0_dp
            end do
            if (.not. accepted) then
                if (gradnorm<max(1.0e-5_dp,tolerance*8.0_dp)) success=.true.
                return
            end if
            gnew=-score_new
            stepvec=trial-theta
            delta=gnew-g
            ys=dot_product(delta,stepvec)
            if (ys>1.0e-13_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=identity-rho*spread(stepvec,2,m)*spread(delta,1,m)
                h=matmul(tmp,matmul(h,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                h=identity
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
        success=(gradnorm<=tolerance)
    end subroutine optimize_ordered

    subroutine ordered_covariance(y,x,link,theta,covariance,status)
        integer, intent(in) :: y(:)                   !! categories
        real(dp), intent(in) :: x(:,:)               !! design
        character(len=*), intent(in) :: link         !! link
        real(dp), intent(in) :: theta(:)             !! fitted coefficients and cutpoints
        real(dp), intent(out) :: covariance(:,:)     !! observed inverse information
        integer, intent(out) :: status               !! Cholesky status
        real(dp), allocatable :: left(:),right(:),sp(:),sm(:),information(:,:), &
            lower(:,:),basis(:),intermediate(:),solution(:)
        real(dp) :: h,lp,lm
        integer :: m,j,i
        logical :: goodp,goodm
        m=size(theta)
        allocate(information(m,m),left(m),right(m),lower(m,m),basis(m),intermediate(m),solution(m))
        status=-1
        do j=1,m
            h=1.0e-5_dp*max(1.0_dp,abs(theta(j)))
            left=theta
            right=theta
            left(j)=left(j)+h
            right(j)=right(j)-h
            call ordered_likelihood_score(y,x,link,left,lp,sp,goodp)
            call ordered_likelihood_score(y,x,link,right,lm,sm,goodm)
            if (.not. goodp .or. .not. goodm) return
            information(:,j)=-(sp-sm)/(2.0_dp*h)
        end do
        information=0.5_dp*(information+transpose(information))
        call cholesky_lower(information,lower,status)
        if (status/=linalg_status_success) return
        covariance=0.0_dp
        do j=1,m
            basis=0.0_dp
            basis(j)=1.0_dp
            call solve_lower(lower,basis,intermediate,status)
            if (status/=linalg_status_success) return
            solution=0.0_dp
            do i=m,1,-1
                solution(i)=intermediate(i)
                if (i<m) solution(i)=solution(i)-dot_product(lower(i+1:m,i),solution(i+1:m))
                solution(i)=solution(i)/lower(i,i)
            end do
            covariance(:,j)=solution
        end do
        covariance=0.5_dp*(covariance+transpose(covariance))
    end subroutine ordered_covariance

    function ordered_probabilities(x,theta,k,link) result(p)
        real(dp), intent(in) :: x(:,:)               !! new predictors (n,k)
        real(dp), intent(in) :: theta(:)             !! fitted model parameters
        integer, intent(in) :: k                     !! slope count
        character(len=*), intent(in) :: link         !! 'logit' or 'probit'
        real(dp), allocatable :: p(:,:),cuts(:)
        real(dp) :: upper,lower,fu,fl,eta
        integer :: i,j,cat
        j=size(theta)-k+1
        allocate(p(size(x,1),j),cuts(j-1))
        call ordered_thresholds(theta,k,cuts)
        do i=1,size(x,1)
            eta=dot_product(x(i,:),theta(1:k))
            lower=0.0_dp
            do cat=1,j-1
                call link_cdf_pdf(cuts(cat)-eta,link,upper,fu)
                p(i,cat)=max(0.0_dp,upper-lower)
                lower=upper
            end do
            p(i,j)=max(0.0_dp,1.0_dp-lower)
        end do
    end function ordered_probabilities

    function ordered_predict_proba(self,new_exog) result(probabilities)
        class(ordered_results), intent(in) :: self   !! fitted model
        real(dp), intent(in) :: new_exog(:,:)        !! (m,k) without intercept
        real(dp), allocatable :: probabilities(:,:) !! shape (m,J)
        if (self%status/=0) error stop 'ordered_predict_proba: model not fitted'
        if (size(new_exog,2)/=self%n_exog) error stop 'ordered_predict_proba: wrong predictor count'
        probabilities=ordered_probabilities(new_exog,self%params,self%n_exog,self%link)
    end function ordered_predict_proba

    function ordered_predict(self,new_exog) result(mean_category)
        class(ordered_results), intent(in) :: self   !! fitted model
        real(dp), intent(in) :: new_exog(:,:)        !! new predictor matrix (m,k)
        real(dp), allocatable :: mean_category(:)   !! expected category code
        real(dp), allocatable :: p(:,:)
        integer :: j
        p=self%predict_proba(new_exog)
        mean_category=matmul(p,[(real(j-1,dp),j=1,self%n_categories)])
    end function ordered_predict
    function ordered_get_margeff(fit,x,at,method,dummy,count,atexog,alpha) result(res)
        !! Marginal effects on each outcome probability (or log probability).
        !! x optionally replaces the training design used to identify variable types.
        class(ordered_results), intent(in) :: fit
        real(dp), intent(in), optional :: x(:,:)
        character(len=*), intent(in), optional :: at,method
        logical, intent(in), optional :: dummy,count
        real(dp), intent(in), optional :: atexog(:,:)
        real(dp), intent(in), optional :: alpha
        type(ordered_marginal_effects_results) :: res
        real(dp), allocatable :: reference(:,:), design(:,:), row(:), tmp(:), &
            row0(:), row1(:), effect(:,:), jac(:,:), cov(:,:), intermediate(:,:), &
            cuts(:), cutjac(:,:), val(:), eta_grad(:), value_grad(:,:), eta_jac(:,:), &
            v0(:), v1(:), g0(:,:), g1(:,:), work_grad(:), work_jac(:,:)
        integer, allocatable :: indices(:), kinds(:)
        logical :: discrete, counts, logy, logx, per_obs, valid, binary
        integer :: k,j,n,r,m,d,h,i,c,v,idx
        real(dp) :: fac,step,critical,variance,roundoff,nan,invn,lower,upper
        character(len=:), allocatable :: where_at,transform

        res%message='Need a successful ordered fit with finite coefficients'
        if (fit%status/=0.or..not.allocated(fit%params)) return
        k=fit%n_exog; m=size(fit%params); j=m-k+1
        if (k<1.or.j<2.or..not.all(ieee_is_finite(fit%params))) return
        if (fit%link/='logit'.and.fit%link/='probit') return
        res%message='Invalid transformed cutpoints'
        allocate(cuts(j-1),cutjac(j-1,m)); cutjac=0.0_dp
        if (any(abs(fit%params(k+2:))>700.0_dp)) return
        call ordered_thresholds(fit%params,k,cuts)
        if (.not.all(ieee_is_finite(cuts))) return
        if (any(cuts(2:)<=cuts(:j-2))) return
        cutjac(:,k+1)=1.0_dp
        do h=2,j-1
            cutjac(h:,k+h)=exp(fit%params(k+h))
        end do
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
            call ordered_margins_design(x,k,reference,valid)
            if (.not.valid) return
        else if (allocated(fit%exog)) then
            call ordered_margins_design(fit%exog,k,reference,valid)
            if (.not.valid) return
        else
            return
        end if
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
            call ordered_margins_design(atexog,k,design,valid)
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
                call ordered_margins_sort(tmp,1,n)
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
        allocate(row(k),row0(k),row1(k),effect(r,j),val(j),eta_grad(j),value_grad(j,m),eta_jac(j,m), &
            v0(j),v1(j),g0(j,m),g1(j,m),work_grad(j),work_jac(j,m))
        if (per_obs) then
            allocate(res%margeff_obs(n,r,j))
        else
            allocate(res%margeff(r,j),jac(d,m)); res%margeff=0.0_dp; jac=0.0_dp
        end if
        res%message='Nonfinite probability or marginal-effect calculation'
        do i=1,n
            row=design(i,:)
            call ordered_margin_row(row,fit%params(:k),cuts,cutjac,fit%link,logy, &
                val,eta_grad,value_grad,eta_jac,valid)
            if (.not.valid) return
            do v=1,r
                h=indices(v)
                if (kinds(v)==0) then
                    fac=1.0_dp
                    if (logx) fac=row(h)
                    effect(v,:)=fac*fit%params(h)*eta_grad
                    if (per_obs) cycle
                    do c=1,j
                        idx=(c-1)*r+v
                        jac(idx,:)=jac(idx,:)+invn*fac*fit%params(h)*eta_jac(c,:)
                        jac(idx,h)=jac(idx,h)+invn*fac*eta_grad(c)
                    end do
                else
                    row0=row; row1=row; step=1.0_dp
                    if (kinds(v)==1) then
                        row0(h)=0.0_dp; row1(h)=1.0_dp
                    else
                        row0(h)=row(h)-1.0_dp; row1(h)=row(h)+1.0_dp; step=0.5_dp
                    end if
                    ! Evaluate log probabilities for stable contrasts, and their gradients.
                    call ordered_margin_row(row0,fit%params(:k),cuts,cutjac,fit%link,.true., &
                        v0,work_grad,g0,work_jac,valid)
                    if (.not.valid) return
                    call ordered_margin_row(row1,fit%params(:k),cuts,cutjac,fit%link,.true., &
                        v1,work_grad,g1,work_jac,valid)
                    if (.not.valid) return
                    if (logy) then
                        effect(v,:)=step*(v1-v0)
                    else
                        do c=1,j
                            effect(v,c)=step*ordered_exp_diff(v1(c),v0(c))
                            g1(c,:)=exp(v1(c))*g1(c,:)
                            g0(c,:)=exp(v0(c))*g0(c,:)
                        end do
                    end if
                    if (per_obs) cycle
                    do c=1,j
                        idx=(c-1)*r+v
                        jac(idx,:)=jac(idx,:)+invn*step*(g1(c,:)-g0(c,:))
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
    end function ordered_get_margeff

    function ordered_marginal_effects(params,x,link,cov_params,at,method,dummy,count,atexog,alpha) result(res)
        !! Use externally estimated slopes and transformed thresholds; no intercept.
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: link
        real(dp), optional, intent(in) :: cov_params(:,:)
        character(len=*), optional, intent(in) :: at,method
        logical, optional, intent(in) :: dummy,count
        real(dp), optional, intent(in) :: atexog(:,:),alpha
        type(ordered_marginal_effects_results) :: res
        type(ordered_results) :: fit
        fit%params=params
        fit%n_exog=size(x,2)
        fit%status=0
        if (link/='logit'.and.link/='probit') then
            res%message='Link must be logit or probit'
            return
        end if
        fit%link=link
        if (present(cov_params)) fit%cov_params=cov_params
        res=fit%get_margeff(x,at,method,dummy,count,atexog,alpha)
    end function ordered_marginal_effects

    subroutine ordered_margins_design(x,k,design,valid)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: k
        real(dp), allocatable, intent(out) :: design(:,:)
        logical, intent(out) :: valid
        valid=.false.
        if (size(x,1)<1.or.size(x,2)/=k) return
        if (.not.all(ieee_is_finite(x))) return
        design=x
        valid=.true.
    end subroutine ordered_margins_design

    pure elemental function ordered_log1p(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y,t
        t=1.0_dp+x
        if (t==1.0_dp) then
            y=x
        else
            y=log(t)*(x/(t-1.0_dp))
        end if
    end function ordered_log1p

    pure elemental function ordered_neg_expm1(x) result(y)
        !! 1-exp(x), x <= 0; avoid cancellation near zero.
        real(dp), intent(in) :: x
        real(dp) :: y
        if (abs(x)<1.0e-4_dp) then
            y=-x*(1.0_dp+x*(0.5_dp+x*(1.0_dp/6.0_dp+x*(1.0_dp/24.0_dp+x/120.0_dp))))
        else
            y=1.0_dp-exp(x)
        end if
    end function ordered_neg_expm1

    pure function ordered_exp_diff(a,b) result(y)
        real(dp), intent(in) :: a,b
        real(dp) :: y
        if (a>=b) then
            y=exp(a)*ordered_neg_expm1(b-a)
        else
            y=-exp(b)*ordered_neg_expm1(a-b)
        end if
    end function ordered_exp_diff

    pure function ordered_log1mexp(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        if (x< -0.6931471805599453_dp) then
            y=ordered_log1p(-exp(x))
        else
            y=log(ordered_neg_expm1(x))
        end if
    end function ordered_log1mexp

    pure subroutine ordered_mills(a,r,excess)
        !! a >= 30: inverse Mills ratio for Phi(-a) and r-a, without cancellation.
        real(dp), intent(in) :: a
        real(dp), intent(out) :: r,excess
        real(dp) :: inv,u
        inv=1.0_dp/a; u=inv*inv
        excess=inv*(1.0_dp+u*(-2.0_dp+u*(10.0_dp+u*(-74.0_dp+706.0_dp*u))))
        r=a+excess
    end subroutine ordered_mills

    pure function ordered_logcdf(z,link) result(y)
        real(dp), intent(in) :: z
        character(len=*), intent(in) :: link
        real(dp) :: y,small,t
        if (link=='logit') then
            y=-ordered_log1p(exp(-abs(z)))
            if (z<0.0_dp) y=y+z
        else
            t=abs(z)/sqrt2
            small=log(0.5_dp*erfc_scaled(t))-t*t
            if (z<=0.0_dp) then
                y=small
            else
                y=ordered_log1p(-exp(small))
            end if
        end if
    end function ordered_logcdf

    pure subroutine ordered_density_log(z,link,lf,slope)
        real(dp), intent(in) :: z
        character(len=*), intent(in) :: link
        real(dp), intent(out) :: lf,slope
        if (link=='logit') then
            lf=-abs(z)-2.0_dp*ordered_log1p(exp(-abs(z)))
            slope=-tanh(0.5_dp*z)
        else
            lf=log(invsqrt2pi)-0.5_dp*z*z
            slope=-z
        end if
    end subroutine ordered_density_log

    subroutine ordered_margin_row(row,beta,cuts,cutjac,link,logy,val,eta_grad,value_grad,eta_jac,valid)
        !! Per-category P or log P, derivative with respect to eta, and parameter Jacobians.
        real(dp), intent(in) :: row(:),beta(:),cuts(:),cutjac(:,:)
        character(len=*), intent(in) :: link
        logical, intent(in) :: logy
        real(dp), intent(out) :: val(:),eta_grad(:),value_grad(:,:),eta_jac(:,:)
        logical, intent(out) :: valid
        real(dp) :: eta,z(size(cuts)),lf(size(cuts)),slope(size(cuts)), &
            bound_jac(size(cuts),size(cutjac,2)),a,b,lp,fl,fu,sl,su,q,delta, &
            lower_tail,upper_tail,mills,excess,dlogf,dlogp,adjustment,dominant,remote
        integer :: c,j,k,h
        valid=.false.; k=size(row); j=size(cuts)+1
        eta=dot_product(row,beta); z=cuts-eta
        if (.not.all(ieee_is_finite(z))) return
        ! Bound arguments to a range in which squared probit predictors are safe.
        if (any(abs(z)>1.0e6_dp)) return
        if (any(z(2:)<=z(:j-2))) return
        bound_jac=cutjac
        do h=1,k
            bound_jac(:,h)=-row(h)
        end do
        do h=1,j-1
            call ordered_density_log(z(h),link,lf(h),slope(h))
        end do
        do c=1,j
            if (c==1) then
                lp=ordered_logcdf(z(1),link)
            else if (c==j) then
                lp=ordered_logcdf(-z(j-1),link)
            else if (link=='logit') then
                lp=ordered_logcdf(z(c),link)+ordered_logcdf(-z(c-1),link)+ &
                    ordered_log1mexp(z(c-1)-z(c))
            else
                lower_tail=exp(ordered_logcdf(z(c-1),link))
                upper_tail=exp(ordered_logcdf(-z(c),link))
                if (lower_tail+upper_tail<0.5_dp) then
                    lp=ordered_log1p(-lower_tail-upper_tail)
                else if (z(c)< -30.0_dp.or.z(c-1)>30.0_dp) then
                    if (z(c)< -30.0_dp) then
                        dominant=-z(c); remote=-z(c-1)
                    else
                        dominant=z(c-1); remote=z(c)
                    end if
                    dlogf=-0.5_dp*(remote-dominant)*(remote+dominant)
                    dlogp=dlogf+log(erfc_scaled(remote/sqrt2)/erfc_scaled(dominant/sqrt2))
                    if (dlogp>=0.0_dp) return
                    lp=ordered_logcdf(-dominant,link)+ordered_log1mexp(dlogp)
                else if (z(c-1)>=0.0_dp) then
                    a=ordered_logcdf(-z(c-1),link); b=ordered_logcdf(-z(c),link)
                    if (b>=a) return
                    lp=a+ordered_log1mexp(b-a)
                else
                    a=ordered_logcdf(z(c),link); b=ordered_logcdf(z(c-1),link)
                    if (b>=a) return
                    lp=a+ordered_log1mexp(b-a)
                end if
            end if
            if (.not.ieee_is_finite(lp)) return
            fl=0.0_dp; fu=0.0_dp; sl=0.0_dp; su=0.0_dp
            if (c>1) then
                a=lf(c-1)
                if (logy) a=a-lp
                if (a>log(huge(1.0_dp))) return
                fl=exp(a); sl=slope(c-1)
            end if
            if (c<j) then
                a=lf(c)
                if (logy) a=a-lp
                if (a>log(huge(1.0_dp))) return
                fu=exp(a); su=slope(c)
            end if
            q=fl-fu
            val(c)=exp(lp)
            if (logy) then
                val(c)=lp
                ! Quotient rule: d(f_l/P - f_u/P)/d theta.
                sl=sl+q; su=su+q
                if (link=='logit') then
                    ! Exact identity for logit: eta derivative = F(lower) - S(upper).
                    lower_tail=0.0_dp; upper_tail=0.0_dp
                    if (c>1) lower_tail=exp(ordered_logcdf(z(c-1),link))
                    if (c<j) upper_tail=exp(ordered_logcdf(-z(c),link))
                    q=lower_tail-upper_tail
                else if (c==1) then
                    if (z(1)< -30.0_dp) then
                        call ordered_mills(-z(1),mills,excess)
                        fu=mills; q=-mills; su=-excess
                    end if
                else if (c==j) then
                    if (z(j-1)>30.0_dp) then
                        call ordered_mills(z(j-1),mills,excess)
                        fl=mills; q=mills; sl=excess
                    end if
                else if (z(c)< -30.0_dp.or.z(c-1)>30.0_dp) then
                    ! Entire interval lies in a remote normal tail. Express endpoint
                    ! density ratios using scaled erfc, and compute the small difference
                    ! between Mills ratio and location without subtracting large numbers.
                    if (z(c)< -30.0_dp) then
                        dominant=-z(c); remote=-z(c-1)
                    else
                        dominant=z(c-1); remote=z(c)
                    end if
                    call ordered_mills(dominant,mills,excess)
                    dlogf=-0.5_dp*(remote-dominant)*(remote+dominant)
                    dlogp=dlogf+log(erfc_scaled(remote/sqrt2)/erfc_scaled(dominant/sqrt2))
                    delta=ordered_neg_expm1(dlogp)
                    if (delta<=0.0_dp) return
                    adjustment=mills*ordered_exp_diff(dlogf,dlogp)/delta
                    if (z(c)< -30.0_dp) then
                        fu=mills/delta; fl=fu*exp(dlogf)
                        q=-mills+adjustment; su=-excess+adjustment; sl=su+remote-dominant
                    else
                        fl=mills/delta; fu=fl*exp(dlogf)
                        q=mills-adjustment; sl=excess-adjustment; su=sl+dominant-remote
                    end if
                end if
            end if
            eta_grad(c)=q
            value_grad(c,:)=0.0_dp; eta_jac(c,:)=0.0_dp
            if (c>1) then
                value_grad(c,:)=-fl*bound_jac(c-1,:)
                eta_jac(c,:)=fl*sl*bound_jac(c-1,:)
            end if
            if (c<j) then
                value_grad(c,:)=value_grad(c,:)+fu*bound_jac(c,:)
                eta_jac(c,:)=eta_jac(c,:)-fu*su*bound_jac(c,:)
            end if
            if (logy.and.link=='logit') then
                eta_jac(c,:)=0.0_dp
                if (c>1) eta_jac(c,:)=exp(lf(c-1))*bound_jac(c-1,:)
                if (c<j) eta_jac(c,:)=eta_jac(c,:)+exp(lf(c))*bound_jac(c,:)
            end if
        end do
        valid=all(ieee_is_finite(val)).and.all(ieee_is_finite(eta_grad)).and. &
            all(ieee_is_finite(value_grad)).and.all(ieee_is_finite(eta_jac))
    end subroutine ordered_margin_row

    recursive subroutine ordered_margins_sort(x,lo,hi)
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
        if (lo<j) call ordered_margins_sort(x,lo,j)
        if (i<hi) call ordered_margins_sort(x,i,hi)
    end subroutine ordered_margins_sort

end module statsmodels_ordered
