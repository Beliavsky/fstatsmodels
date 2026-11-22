! SPDX-License-Identifier: MIT
! Independent Fortran implementation of proportional-odds / ordered-Probit MLE.
! No statsmodels source code copied.  Categories are 0,1,...,J-1.
module statsmodels_ordered
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_regression, only: ols, regression_results
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    real(dp), parameter :: invsqrt2pi=0.3989422804014326779399460599344_dp
    public :: ordered_results, ordered_logit_fit, ordered_probit_fit, ordered_fit

    interface ordered_fit
        module procedure ordered_fit_integer, ordered_fit_real
    end interface
    interface ordered_logit_fit
        module procedure ordered_logit_integer, ordered_logit_real
    end interface
    interface ordered_probit_fit
        module procedure ordered_probit_integer, ordered_probit_real
    end interface

    type :: ordered_results
        !! Ordered regression MLE; params=[beta, first_cut, log(successive_cut_gaps)].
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
end module statsmodels_ordered
