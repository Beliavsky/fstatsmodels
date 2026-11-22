! SPDX-License-Identifier: MIT
! Binomial-logit and Poisson-log generalized linear models via damped IRLS.
module statsmodels_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, wls, add_constant
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp = real64
    public :: glm_results, glm_binomial, glm_poisson

    type :: glm_results
        !! Unweighted GLM with canonical link and fixed dispersion equal to one.
        real(dp), allocatable :: params(:)       !! coefficient estimates, length k
        real(dp), allocatable :: bse(:)          !! asymptotic standard errors, length k
        real(dp), allocatable :: zvalues(:)      !! coefficients / standard errors
        real(dp), allocatable :: pvalues(:)      !! two-sided asymptotic normal p-values
        real(dp), allocatable :: cov_params(:,:) !! (X' diag(w) X)^-1
        real(dp), allocatable :: fittedvalues(:) !! fitted means in response space
        real(dp), allocatable :: resid_response(:) !! original y minus predicted means
        real(dp) :: llf = 0.0_dp                 !! maximized log likelihood
        real(dp) :: aic = 0.0_dp                 !! -2*LL + 2*k
        real(dp) :: bic_llf = 0.0_dp             !! -2*LL + log(n)*k
        real(dp) :: deviance = 0.0_dp            !! sum of unit deviance contributions
        real(dp) :: pearson_chi2 = 0.0_dp        !! sum((y-mu)^2/variance(mu))
        real(dp) :: scale = 1.0_dp               !! dispersion, always 1 for these families
        integer :: nobs = 0                     !! observation count
        integer :: df_resid = 0                 !! n - rank(X)
        integer :: iterations = 0               !! accepted IRLS iterations
        integer :: status = 1                   !! zero on success
        logical :: converged = .false.          !! true when IRLS converges
        logical :: inserted_intercept = .false. !! whether a column of ones was prepended
        character(len=12) :: family = ''         !! binomial or poisson
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: predict => glm_predict
    end type glm_results

contains

    function glm_binomial(y, x, add_intercept, max_iter, tol) result(res)
        !! Logistic GLM for independent Bernoulli y in {0,1}; canonical logit link.
        real(dp), intent(in) :: y(:)                 !! 0/1 observations, length n
        real(dp), intent(in) :: x(:,:)               !! real predictors, shape (n,k)
        logical, intent(in), optional :: add_intercept !! prepend ones if none present, default false
        integer, intent(in), optional :: max_iter    !! iteration limit, default 100
        real(dp), intent(in), optional :: tol        !! coefficient convergence tolerance, default 1e-10
        type(glm_results) :: res                    !! result object and convergence status
        call fit_glm(y,x,'binomial',res,add_intercept,max_iter,tol)
    end function glm_binomial

    function glm_poisson(y, x, add_intercept, max_iter, tol) result(res)
        !! Poisson GLM for nonnegative integer counts; canonical log link.
        real(dp), intent(in) :: y(:)                 !! response counts, length n
        real(dp), intent(in) :: x(:,:)               !! predictors, shape (n,k)
        logical, intent(in), optional :: add_intercept !! prepend intercept, default false
        integer, intent(in), optional :: max_iter    !! iteration limit, default 100
        real(dp), intent(in), optional :: tol        !! convergence tolerance, default 1e-10
        type(glm_results) :: res                    !! result object and convergence status
        call fit_glm(y,x,'poisson',res,add_intercept,max_iter,tol)
    end function glm_poisson

    subroutine fit_glm(y,x,family,res,add_intercept,max_iter,tol)
        real(dp), intent(in) :: y(:)                    !! responses, n
        real(dp), intent(in) :: x(:,:)                  !! original design matrix (n,p)
        character(len=*), intent(in) :: family        !! binomial or poisson
        type(glm_results), intent(out) :: res         !! estimated GLM
        logical, intent(in), optional :: add_intercept !! add constant when absent
        integer, intent(in), optional :: max_iter    !! IRLS limit, default 100
        real(dp), intent(in), optional :: tol        !! convergence threshold
        real(dp), allocatable :: design(:,:), beta(:), candidate(:), eta(:), mu(:), w(:), z(:)
        real(dp), allocatable :: trial_eta(:), trial_mu(:), direction(:)
        type(regression_results) :: aux
        real(dp) :: mean_y, old_ll, new_ll, alpha, tolerance, scalar
        integer :: n, k, maxit, it, j, trial, information_status
        logical :: make_const, accepted
        n=size(y)
        res%nobs=n
        res%family=family
        if (n < 3 .or. size(x,1) /= n .or. size(x,2) < 1) then
            res%message='Need y(n), x(n,k), n>=3 and k>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite response or predictor'
            return
        end if
        select case (family)
        case ('binomial')
            if (any(y /= 0.0_dp .and. y /= 1.0_dp)) then
                res%message='Bernoulli response must contain only 0 or 1'
                return
            end if
            if (all(y == 0.0_dp) .or. all(y == 1.0_dp)) then
                res%message='All-equal Bernoulli response has no finite intercept MLE'
                return
            end if
        case ('poisson')
            if (any(y < 0.0_dp) .or. any(y /= anint(y))) then
                res%message='Poisson response must contain nonnegative integer counts'
                return
            end if
            if (all(y == 0.0_dp)) then
                res%message='All-zero counts have no finite intercept MLE'
                return
            end if
        case default
            res%message='Unsupported family'
            return
        end select
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) then
            design=add_constant(x)
            res%inserted_intercept=(size(design,2) > size(x,2))
        end if
        k=size(design,2)
        if (k >= n) then
            res%message='Number of design columns must be less than n'
            return
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        if (maxit < 1 .or. .not. ieee_is_finite(tolerance) .or. tolerance <= 0.0_dp) then
            res%message='max_iter must be positive; tol finite and positive'
            return
        end if
        allocate(beta(k),eta(n),mu(n),w(n),z(n),trial_mu(n))
        beta=0.0_dp
        mean_y=sum(y)/real(n,dp)
        ! Start with sample mean for a constant-column design to improve stability.
        scalar=0.0_dp
        if (family == 'binomial') scalar=log(mean_y/(1.0_dp-mean_y))
        if (family == 'poisson') scalar=log(mean_y)
        do j=1,k
            if (design(1,j) == 0.0_dp) cycle
            if (all(design(:,j) == design(1,j))) then
                beta(j)=scalar/design(1,j)
                exit
            end if
        end do
        eta=matmul(design,beta)
        call link_inverse(eta,family,mu)
        old_ll=glm_loglike(y,mu,family)
        do it=1,maxit
            call working_data(y,eta,mu,family,w,z)
            aux=wls(z,design,w)
            if (aux%status /= 0 .or. aux%rank /= k) then
                res%message='IRLS weighted least squares failed or design is rank deficient'
                return
            end if
            direction=aux%params-beta
            accepted=.false.
            alpha=1.0_dp
            do trial=1,35
                candidate=beta+alpha*direction
                trial_eta=matmul(design,candidate)
                if (family == 'poisson' .and. maxval(trial_eta) > 30.0_dp) then
                    alpha=0.5_dp*alpha
                    cycle
                end if
                call link_inverse(trial_eta,family,trial_mu)
                new_ll=glm_loglike(y,trial_mu,family)
                if (new_ll >= old_ll-1.0e-12_dp*(1.0_dp+abs(old_ll))) then
                    accepted=.true.
                    exit
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not. accepted) then
                res%message='IRLS line search failed; data may be separated or ill-conditioned'
                return
            end if
            res%iterations=it
            beta=candidate
            eta=trial_eta
            mu=trial_mu
            old_ll=new_ll
            if (maxval(abs(alpha*direction)) <= tolerance*(1.0_dp+maxval(abs(beta)))) then
                res%converged=.true.
                exit
            end if
        end do
        if (.not. res%converged) then
            res%message='IRLS did not converge within max_iter'
            return
        end if
        call working_data(y,eta,mu,family,w,z)
        aux=wls(z,design,w)
        if (aux%status/=0 .or. aux%rank /= k) then
            res%message='Final IRLS Hessian is singular'
            res%converged=.false.
            return
        end if
        res%params=beta
        allocate(res%cov_params(k,k))
        call fisher_information_inverse(design,w,res%cov_params,information_status)
        if (information_status /= linalg_status_success) then
            res%message='Final Fisher information is not positive definite'
            res%converged=.false.
            return
        end if
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
        do j=1,k
            res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
            if (res%bse(j)<=0.0_dp) then
                res%message='Nonpositive coefficient covariance diagonal'
                res%converged=.false.
                return
            end if
        end do
        res%zvalues=beta/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        res%fittedvalues=mu
        res%resid_response=y-mu
        res%llf=glm_loglike(y,mu,family)
        res%df_resid=n-k
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(real(n,dp))*real(k,dp)
        res%pearson_chi2=sum((y-mu)**2/w)
        select case (family)
        case ('binomial')
            res%deviance=-2.0_dp*res%llf
        case ('poisson')
            res%deviance=2.0_dp*sum(mu-y)
            do j=1,n
                if (y(j)>0.0_dp) res%deviance=res%deviance+2.0_dp*y(j)*log(y(j)/mu(j))
            end do
        end select
        res%status=0
        res%message='OK'
    end subroutine fit_glm

    subroutine fisher_information_inverse(design,w,covariance,status)
        !! Invert SPD X'WX by Cholesky; SVD-based WLS handles IRLS steps.
        !! This avoids computing covariance from squared SVD roundoff errors.
        real(dp), intent(in) :: design(:,:)         !! full rank predictor matrix (n,k)
        real(dp), intent(in) :: w(:)                 !! strictly positive working weights, n
        real(dp), intent(out) :: covariance(:,:)    !! inverse observed information (k,k)
        integer, intent(out) :: status              !! linalg_status_success on success
        real(dp), allocatable :: information(:,:), lower(:,:), unit(:), intermediate(:), solution(:)
        integer :: k, i, j
        k=size(design,2)
        allocate(lower(k,k),unit(k),intermediate(k),solution(k))
        information=matmul(transpose(design),design*spread(w,2,k))
        call cholesky_lower(information,lower,status)
        if (status /= linalg_status_success) return
        covariance=0.0_dp
        do j=1,k
            unit=0.0_dp
            unit(j)=1.0_dp
            call solve_lower(lower,unit,intermediate,status)
            if (status /= linalg_status_success) return
            solution=0.0_dp
            do i=k,1,-1
                solution(i)=intermediate(i)
                if (i<k) solution(i)=solution(i)-dot_product(lower(i+1:k,i),solution(i+1:k))
                solution(i)=solution(i)/lower(i,i)
            end do
            covariance(:,j)=solution
        end do
        covariance=0.5_dp*(covariance+transpose(covariance))
        status=linalg_status_success
    end subroutine fisher_information_inverse

    subroutine working_data(y,eta,mu,family,w,z)
        real(dp), intent(in) :: y(:)           !! response values, n
        real(dp), intent(in) :: eta(:)         !! linear predictor, n
        real(dp), intent(in) :: mu(:)          !! inverse-linked means, n
        character(len=*), intent(in) :: family !! binomial or poisson
        real(dp), intent(out) :: w(:)          !! IRLS weights, n
        real(dp), intent(out) :: z(:)          !! working responses, n
        if (family == 'binomial') then
            w=mu*(1.0_dp-mu)
        else
            w=mu
        end if
        z=eta+(y-mu)/w
    end subroutine working_data

    subroutine link_inverse(eta,family,mu)
        real(dp), intent(in) :: eta(:)         !! predictor, n
        character(len=*), intent(in) :: family !! binomial-logit or poisson-log
        real(dp), intent(out) :: mu(:)         !! inverse linked means, n
        real(dp) :: e
        integer :: i
        if (family == 'poisson') then
            mu=exp(max(-30.0_dp,min(30.0_dp,eta)))
        else
            do i=1,size(eta)
                if (eta(i)>=0.0_dp) then
                    mu(i)=1.0_dp/(1.0_dp+exp(-eta(i)))
                else
                    e=exp(eta(i))
                    mu(i)=e/(1.0_dp+e)
                end if
            end do
            mu=max(1.0e-12_dp,min(1.0_dp-1.0e-12_dp,mu))
        end if
    end subroutine link_inverse

    function glm_loglike(y,mu,family) result(ll)
        real(dp), intent(in) :: y(:)           !! observations, n
        real(dp), intent(in) :: mu(:)          !! fitted means, n
        character(len=*), intent(in) :: family !! GLM family
        real(dp) :: ll                         !! log likelihood
        integer :: j
        if (family=='binomial') then
            ll=sum(y*log(mu)+(1.0_dp-y)*log(1.0_dp-mu))
        else
            ll=-sum(mu)
            do j=1,size(y)
                if (y(j)>0.0_dp) ll=ll+y(j)*log(mu(j))
                ll=ll-log_gamma(y(j)+1.0_dp)
            end do
        end if
    end function glm_loglike

    function glm_predict(self,new_exog) result(yhat)
        !! Mean predictions for new observations, using fitted inverse link.
        class(glm_results), intent(in) :: self    !! fitted GLM
        real(dp), intent(in) :: new_exog(:,:)    !! new regressors, (nnew,k or k-1)
        real(dp), allocatable :: yhat(:)         !! predicted response means, nnew
        real(dp), allocatable :: eta(:)
        integer :: k
        if (self%status /= 0) error stop 'glm_predict: model not successfully fitted'
        k=size(self%params)
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            eta=self%params(1)+matmul(new_exog,self%params(2:))
        else if (size(new_exog,2)==k) then
            eta=matmul(new_exog,self%params)
        else
            error stop 'glm_predict: unexpected number of predictor columns'
        end if
        allocate(yhat(size(eta)))
        call link_inverse(eta,self%family,yhat)
    end function glm_predict

end module statsmodels_glm
