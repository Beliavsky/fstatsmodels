! SPDX-License-Identifier: MIT
! Positive-response and compound Poisson generalized linear models.
! Independent Fortran implementation of statsmodels.genmod GLM Gamma,
! InverseGaussian, and Tweedie families, with log link and Pearson dispersion.
! The Tweedie implementation uses quasi-likelihood estimation, not its
! computationally expensive exact compound-Poisson likelihood.
module statsmodels_glm_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, ols, wls, add_constant
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results

    type :: glm_power_results
        real(dp), allocatable :: params(:)          !! Fitted regression coefficients, shape (k)
        real(dp), allocatable :: bse(:)             !! Asymptotic standard errors, shape (k)
        real(dp), allocatable :: zvalues(:)         !! Wald z statistics, shape (k)
        real(dp), allocatable :: pvalues(:)         !! Normal two-sided p-values, shape (k)
        real(dp), allocatable :: cov_params(:,:)    !! Scale times inverse Fisher information, (k,k)
        real(dp), allocatable :: fittedvalues(:)    !! Conditional means, shape (n)
        real(dp), allocatable :: resid_response(:)  !! Observed minus conditional means, shape (n)
        real(dp), allocatable :: fitted_variance(:) !! Scale * mean**var_power, shape (n)
        real(dp) :: scale = 0.0_dp                  !! Pearson dispersion estimate, chi2 / (n-k)
        real(dp) :: pearson_chi2 = 0.0_dp           !! Unscaled Pearson chi-square statistic
        real(dp) :: deviance = 0.0_dp               !! Unscaled total deviance
        real(dp) :: llf = 0.0_dp                    !! Family log likelihood; NaN for Tweedie quasi-GLM
        real(dp) :: aic = 0.0_dp                    !! -2*llf + 2*k; NaN for Tweedie quasi-GLM
        real(dp) :: bic_llf = 0.0_dp                !! -2*llf + log(n)*k; NaN for Tweedie quasi-GLM
        real(dp) :: var_power = 2.0_dp             !! Var(Y) = scale * mu**var_power
        integer :: nobs = 0                        !! Observation count
        integer :: df_resid = 0                    !! Residual degrees of freedom
        integer :: iterations = 0                  !! Accepted IRLS iterations
        integer :: status = 1                      !! Zero on convergence; positive on failure
        logical :: converged = .false.             !! Whether Fisher scoring converged
        logical :: inserted_intercept = .false.    !! Whether a leading intercept was inserted
        character(len=20) :: family = ''            !! gamma, inverse_gaussian, or tweedie
        character(len=180) :: message = 'Not fitted'
    contains
        procedure :: predict => glm_power_predict
        procedure :: variance => glm_power_variance
    end type glm_power_results
contains
    function glm_gamma_log(y, x, add_intercept, offset, exposure, max_iter, tol) result(res)
        real(dp), intent(in) :: y(:)                     !! Strictly positive outcomes (n)
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        logical, intent(in), optional :: add_intercept  !! Prepend a constant if needed, default false
        real(dp), intent(in), optional :: offset(:)     !! Additive linear-predictor offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposures multiplying the mean (n)
        integer, intent(in), optional :: max_iter       !! Maximum Fisher scoring iterations, default 200
        real(dp), intent(in), optional :: tol           !! Relative parameter convergence tolerance, default 1e-10
        type(glm_power_results) :: res                  !! Model fit, inference, diagnostics
        call fit_power_glm(y,x,2.0_dp,'gamma',res,add_intercept,offset,exposure,max_iter,tol)
    end function glm_gamma_log

    function glm_inverse_gaussian_log(y, x, add_intercept, offset, exposure, max_iter, tol) result(res)
        real(dp), intent(in) :: y(:)                     !! Strictly positive outcomes (n)
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        logical, intent(in), optional :: add_intercept  !! Prepend constant if absent, default false
        real(dp), intent(in), optional :: offset(:)     !! Offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Exposures (n), positive
        integer, intent(in), optional :: max_iter       !! Iteration limit, default 200
        real(dp), intent(in), optional :: tol           !! Relative convergence tolerance, default 1e-10
        type(glm_power_results) :: res                  !! Fitted GLM
        call fit_power_glm(y,x,3.0_dp,'inverse_gaussian',res,add_intercept,offset,exposure,max_iter,tol)
    end function glm_inverse_gaussian_log

    function glm_tweedie_log(y, x, var_power, add_intercept, offset, exposure, max_iter, tol) result(res)
        real(dp), intent(in) :: y(:)                     !! Nonnegative outcomes (n), zeros permitted
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        real(dp), intent(in) :: var_power               !! Variance power, strictly between 1 and 2
        logical, intent(in), optional :: add_intercept  !! Prepend a constant when absent
        real(dp), intent(in), optional :: offset(:)     !! Additive linear predictor (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure multipliers (n)
        integer, intent(in), optional :: max_iter       !! Maximum iterations, default 200
        real(dp), intent(in), optional :: tol           !! Relative tolerance, default 1e-10
        type(glm_power_results) :: res                  !! Estimated quasi-GLM
        call fit_power_glm(y,x,var_power,'tweedie',res,add_intercept,offset,exposure,max_iter,tol)
    end function glm_tweedie_log

    subroutine fit_power_glm(y,x,p,family,res,add_intercept,offset,exposure,max_iter,tol)
        real(dp), intent(in) :: y(:)                     !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                   !! Input design (n,k0)
        real(dp), intent(in) :: p                        !! Variance power
        character(len=*), intent(in) :: family          !! gamma, inverse_gaussian, tweedie
        type(glm_power_results), intent(out) :: res     !! Fit output
        logical, intent(in), optional :: add_intercept  !! Add intercept if absent
        real(dp), intent(in), optional :: offset(:)     !! Linear offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure (n)
        integer, intent(in), optional :: max_iter       !! Iteration cap
        real(dp), intent(in), optional :: tol           !! Relative convergence tolerance
        type(regression_results) :: aux
        real(dp), allocatable :: design(:,:), extra(:), response(:), beta(:), newbeta(:)
        real(dp), allocatable :: eta(:), mu(:), trial_mu(:), z(:), w(:), step(:)
        real(dp) :: t, tolerance, old_d, new_d, dev_change, new_eta_min, new_eta_max
        integer :: n, k, iter, maxit, ls, j
        logical :: make_intercept, accepted
        n=size(y)
        res%nobs=n
        res%var_power=p
        res%family=family
        res%message='Expected finite data with n>k, k>=1 and valid response domain'
        if (size(x,1)/=n .or. size(x,2)<1 .or. n<=size(x,2)) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (family=='tweedie') then
            res%message='Tweedie variance power must be strictly between 1 and 2'
            if (.not.ieee_is_finite(p)) return
            if (p<=1.0_dp .or. p>=2.0_dp) return
            res%message='Tweedie response must be nonnegative with at least one positive value'
            if (any(y<0.0_dp) .or. maxval(y)<=0.0_dp) return
        else
            res%message='Gamma and inverse-Gaussian responses must be strictly positive'
            if (any(y<=0.0_dp)) return
        end if
        allocate(extra(n))
        extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be an n-vector with finite entries'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=extra+offset
        end if
        if (present(exposure)) then
            res%message='Exposure must be a strictly positive, finite n-vector'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        make_intercept=.false.
        if (present(add_intercept)) make_intercept=add_intercept
        design=x
        if (make_intercept) design=add_constant(x)
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        res%message='Residual degrees of freedom must be positive'
        if (k>=n) return
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        res%message='max_iter must be positive and tol must be positive and finite'
        if (maxit<=0 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        res%message='No finite estimate: singular design or invalid likelihood'
        response=log(max(0.5_dp*(y+sum(y)/real(n,dp)),1.0e-12_dp))-extra
        aux=ols(response,design)
        if (aux%status/=0 .or. aux%rank/=k) return
        beta=aux%params
        allocate(eta(n),mu(n),trial_mu(n),z(n),w(n),step(k))
        eta=matmul(design,beta)+extra
        if (.not.all(ieee_is_finite(eta))) return
        if (maxval(eta)>40.0_dp .or. minval(eta)<-40.0_dp) return
        mu=exp(eta)
        old_d=power_deviance(y,mu,p)
        if (.not.ieee_is_finite(old_d)) return
        do iter=1,maxit
            w=mu**(2.0_dp-p)
            z=eta+(y-mu)/mu-extra
            aux=wls(z,design,w)
            if (aux%status/=0 .or. aux%rank/=k) then
                res%status=2
                res%message='IRLS weighted least-squares solve failed'
                return
            end if
            step=aux%params-beta
            accepted=.false.
            t=1.0_dp
            do ls=1,45
                newbeta=beta+t*step
                eta=matmul(design,newbeta)+extra
                new_eta_min=minval(eta)
                new_eta_max=maxval(eta)
                if (new_eta_min>=-40.0_dp .and. new_eta_max<=40.0_dp) then
                    trial_mu=exp(eta)
                    new_d=power_deviance(y,trial_mu,p)
                    if (ieee_is_finite(new_d)) then
                        if (new_d <= old_d+1.0e-12_dp*max(1.0_dp,abs(old_d))) then
                            accepted=.true.
                            exit
                        end if
                    end if
                end if
                t=0.5_dp*t
            end do
            if (.not.accepted) then
                if (maxval(abs(step))<10.0_dp*tolerance*(1.0_dp+maxval(abs(beta)))) then
                    res%converged=.true.
                    exit
                end if
                res%status=2
                res%message='Fisher scoring line search failed'
                return
            end if
            dev_change=abs(old_d-new_d)
            beta=newbeta
            mu=trial_mu
            old_d=new_d
            res%iterations=iter
            if (maxval(abs(t*step))<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                res%converged=.true.
                exit
            end if
            if (dev_change <= tolerance*max(1.0_dp,old_d)) then
                if (maxval(abs(matmul(transpose(design),(y-mu)*mu**(1.0_dp-p)))) &
                     < 1.0e-8_dp*real(n,dp)) then
                    res%converged=.true.
                    exit
                end if
            end if
            eta=matmul(design,beta)+extra
        end do
        if (.not.res%converged) then
            res%status=2
            res%message='IRLS did not converge within max_iter'
            return
        end if
        w=mu**(2.0_dp-p)
        aux=wls(log(mu)+(y-mu)/mu-extra,design,w)
        if (aux%status/=0 .or. aux%rank/=k) then
            res%status=3
            res%message='Final Fisher information matrix is singular'
            return
        end if
        res%params=beta
        res%fittedvalues=mu
        res%resid_response=y-mu
        res%df_resid=n-k
        res%pearson_chi2=sum((y-mu)**2/mu**p)
        res%scale=res%pearson_chi2/real(res%df_resid,dp)
        if (res%scale<=0.0_dp .or. .not.ieee_is_finite(res%scale)) then
            res%status=3
            res%message='Nonpositive or invalid dispersion estimate'
            return
        end if
        res%fitted_variance=res%scale*mu**p
        res%deviance=power_deviance(y,mu,p)
        res%cov_params=res%scale*aux%normalized_cov_params
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
        do j=1,k
            if (res%cov_params(j,j)<=0.0_dp) then
                res%status=3
                res%message='Nonpositive covariance diagonal'
                return
            end if
        end do
        res%bse=sqrt([(res%cov_params(j,j),j=1,k)])
        res%zvalues=beta/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        select case(family)
        case('gamma')
            res%llf=gamma_loglike(y,mu,res%scale)
        case('inverse_gaussian')
            res%llf=ig_loglike(y,mu,res%scale)
        case default
            res%llf=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(real(n,dp))*real(k,dp)
        res%status=0
        res%message='OK'
    end subroutine fit_power_glm

    pure function power_deviance(y,mu,p) result(dev)
        real(dp), intent(in) :: y(:)   !! Nonnegative response (n)
        real(dp), intent(in) :: mu(:)  !! Positive model means (n)
        real(dp), intent(in) :: p      !! Power variance parameter
        real(dp) :: dev              !! Unscaled total model deviance
        integer :: i
        real(dp) :: summand
        dev=0.0_dp
        if (p>=2.0_dp .and. p<3.0_dp) then
            do i=1,size(y)
                summand=y(i)/mu(i)-1.0_dp-log(y(i)/mu(i))
                dev=dev+2.0_dp*summand
            end do
        else if (p>=3.0_dp) then
            dev=sum((y-mu)**2/(y*mu**2))
        else
            do i=1,size(y)
                summand=y(i)**(2.0_dp-p)/((1.0_dp-p)*(2.0_dp-p)) &
                    -y(i)*mu(i)**(1.0_dp-p)/(1.0_dp-p) &
                    +mu(i)**(2.0_dp-p)/(2.0_dp-p)
                dev=dev+2.0_dp*summand
            end do
        end if
    end function power_deviance

    pure function gamma_loglike(y,mu,scale) result(ll)
        real(dp), intent(in) :: y(:)   !! Positive outcomes (n)
        real(dp), intent(in) :: mu(:)  !! Fitted means (n)
        real(dp), intent(in) :: scale  !! Positive Gamma dispersion
        real(dp) :: ll               !! Gamma log likelihood
        real(dp) :: shape
        shape=1.0_dp/scale
        ll=sum((shape-1.0_dp)*log(y)-shape*(log(mu)+log(scale)) &
               -y/(scale*mu)-log_gamma(shape))
    end function gamma_loglike

    pure function ig_loglike(y,mu,scale) result(ll)
        real(dp), intent(in) :: y(:)  !! Positive outcomes (n)
        real(dp), intent(in) :: mu(:) !! Fitted means (n)
        real(dp), intent(in) :: scale !! Positive inverse-Gaussian dispersion
        real(dp) :: ll              !! Inverse-Gaussian log likelihood
        ll=-0.5_dp*sum((y-mu)**2/(scale*y*mu**2)+log(2.0_dp*pi*scale*y**3))
    end function ig_loglike

    function glm_power_predict(self,x,offset,exposure,valid) result(mu)
        class(glm_power_results), intent(in) :: self  !! Fitted model
        real(dp), intent(in) :: x(:,:)                !! New regressor rows (m,k_input)
        real(dp), intent(in), optional :: offset(:)   !! New additive offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New exposure values (m)
        logical, intent(out), optional :: valid       !! True if inputs are valid
        real(dp), allocatable :: mu(:)                 !! Predicted conditional means (m)
        real(dp), allocatable :: design(:,:), eta(:)
        integer :: m,k
        logical :: ok
        m=size(x,1)
        ok=allocated(self%params)
        if (ok) then
            k=size(self%params)
            if (self%inserted_intercept) then
                ok=size(x,2)==k-1
            else
                ok=size(x,2)==k
            end if
        end if
        if (ok) ok=all(ieee_is_finite(x))
        if (present(offset)) then
            if (size(offset)/=m) then
                ok=.false.
            else
                if (.not.all(ieee_is_finite(offset))) ok=.false.
            end if
        end if
        if (present(exposure)) then
            if (size(exposure)/=m) then
                ok=.false.
            else
                if (.not.all(ieee_is_finite(exposure))) ok=.false.
                if (any(exposure<=0.0_dp)) ok=.false.
            end if
        end if
        allocate(mu(m))
        if (present(valid)) valid=ok
        if (.not.ok) then
            mu=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (self%inserted_intercept) then
            allocate(design(m,size(self%params)))
            design(:,1)=1.0_dp
            design(:,2:)=x
        else
            design=x
        end if
        eta=matmul(design,self%params)
        if (present(offset)) eta=eta+offset
        if (present(exposure)) eta=eta+log(exposure)
        if (maxval(eta)>40.0_dp .or. minval(eta)<-40.0_dp) then
            mu=ieee_value(0.0_dp,ieee_quiet_nan)
            if (present(valid)) valid=.false.
            return
        end if
        mu=exp(eta)
    end function glm_power_predict

    function glm_power_variance(self,x,offset,exposure,valid) result(v)
        class(glm_power_results), intent(in) :: self  !! Fitted model
        real(dp), intent(in) :: x(:,:)                !! New regressors (m,k)
        real(dp), intent(in), optional :: offset(:)   !! New offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New exposures (m)
        logical, intent(out), optional :: valid       !! True if inputs valid
        real(dp), allocatable :: v(:)                  !! Variance estimates (m)
        real(dp), allocatable :: mu(:)
        logical :: ok
        mu=self%predict(x,offset,exposure,ok)
        if (present(valid)) valid=ok
        v=self%scale*mu**self%var_power
    end function glm_power_variance
end module statsmodels_glm_power
