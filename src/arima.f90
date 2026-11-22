! SPDX-License-Identifier: MIT
! An explicitly *conditional* least-squares ARIMA estimator.
! This is not the Kalman-filter exact Gaussian MLE of statsmodels ARIMA.
module statsmodels_arima
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: arima_css, arima_results

    type :: arima_results
        !! Conditional Gaussian ARIMA(p,d,q), d=0:2. Zero presample innovations.
        integer :: p = 0                 !! AR order
        integer :: d = 0                 !! number of ordinary differences
        integer :: q = 0                 !! MA order
        integer :: nobs = 0              !! number of original observations
        integer :: n_eff = 0             !! effective likelihood observations
        integer :: iterations = 0        !! accepted optimization steps
        integer :: status = 1            !! 0 success; otherwise input/optimization error
        logical :: include_intercept = .false. !! constant in differenced-series equation
        real(dp) :: intercept = 0.0_dp   !! equation intercept (drift if d>0)
        real(dp) :: sigma2 = 0.0_dp      !! conditional SSR/n_eff
        real(dp) :: ssr = 0.0_dp         !! sum of squared innovations after burn-in
        real(dp) :: llf = 0.0_dp         !! Gaussian conditional log likelihood
        real(dp) :: aic = 0.0_dp         !! conditional AIC (includes variance parameter)
        real(dp) :: bic = 0.0_dp         !! conditional BIC (includes variance parameter)
        real(dp), allocatable :: ar(:)   !! AR coefficients phi(1:p)
        real(dp), allocatable :: ma(:)   !! MA coefficients theta(1:q), + sign convention
        real(dp), allocatable :: resid(:) !! innovations on differenced series
        real(dp), allocatable :: history(:) !! original observed levels
        real(dp), allocatable :: differenced(:) !! d-th difference of levels
        character(len=160) :: message = 'Not fitted'
        ! Fields for exact stationary ARMA likelihood (v0.5.0). Defaults keep CSS compatible.
        logical :: exact_likelihood = .false.  !! Gaussian Kalman filter, not zero-presample CSS
        logical :: diffuse_initialized = .false. !! full integrated state-space MLE, exact diffuse levels
        logical :: inference_available = .false. !! true when observed information is SPD
        real(dp) :: mean = 0.0_dp        !! mean of d-th differenced series (if included)
        real(dp), allocatable :: params(:) !! [mean if included, AR, MA]; excludes sigma2
        real(dp), allocatable :: bse(:)    !! observed-information standard errors of params
        real(dp), allocatable :: cov_params(:,:) !! observed information inverse
        real(dp), allocatable :: filtered_state(:) !! final E[s_n | data] for exact forecasts
        real(dp), allocatable :: filtered_cov(:,:) !! unit-innovation posterior state covariance
        real(dp), allocatable :: transition(:,:)   !! stable state matrix
        real(dp), allocatable :: shock_cov(:,:)    !! unit innovation state covariance R R^T
    contains
        procedure :: forecast => arima_forecast
        procedure :: forecast_variance => arima_forecast_variance
        procedure :: forecast_interval => arima_forecast_interval
    end type arima_results

contains

    function arima_css(y, p, d, q, include_intercept, max_iter, tol) result(res)
        !! Fit ARIMA using conditional nonlinear least squares (CSS).
        !! For d>=1 an intercept denotes a constant in the DIFFERENCED equation,
        !! not an intercept in levels. Defaults: constant for d=0, none for d>0.
        !! Invertible MA and stationary AR parts are enforced by step rejection.
        real(dp), intent(in) :: y(:)                 !! finite level observations, n
        integer, intent(in) :: p                     !! AR order >=0
        integer, intent(in) :: d                     !! differencing order in 0:2
        integer, intent(in) :: q                     !! MA order >=0
        logical, intent(in), optional :: include_intercept !! include constant in differences
        integer, intent(in), optional :: max_iter    !! accepted/attempted iteration cap
        real(dp), intent(in), optional :: tol        !! relative objective tolerance
        type(arima_results) :: res
        type(regression_results) :: fit
        real(dp), allocatable :: z(:), x(:,:), target(:), beta(:), candidate(:)
        real(dp), allocatable :: e(:), trial_e(:), jac(:,:), work_x(:,:), work_y(:)
        real(dp) :: ssr, trial_ssr, lambda, eps, gradsize, step_norm, delta_ssr
        real(dp) :: coef_scale
        integer :: n, m, burn, neff, k, i, j, offset, it, trial, limit
        logical :: constant, accepted, converged

        res%message = 'Invalid input'
        n = size(y)
        if (p < 0 .or. q < 0 .or. d < 0 .or. d > 2 .or. p+q > 12) return
        if (n < 5 .or. .not. all(ieee_is_finite(y))) return
        constant = (d==0)
        if (present(include_intercept)) constant=include_intercept
        limit=120
        if (present(max_iter)) limit=max_iter
        eps=1.0e-9_dp
        if (present(tol)) eps=tol
        if (limit<1 .or. .not.ieee_is_finite(eps) .or. eps<=0.0_dp) return
        z=y
        do i=1,d
            z=z(2:)-z(:size(z)-1)
        end do
        m=size(z)
        burn=max(p,q)
        neff=m-burn
        k=p+q
        if (constant) k=k+1
        if (neff <= k+2) return
        allocate(beta(k),candidate(k),e(m),trial_e(m),jac(m,k))
        beta=0.0_dp
        offset=0
        if (constant) then
            offset=1
            beta(1)=sum(z)/real(m,dp)
        end if
        if (p>0) then
            ! Use conditional AR(p) OLS estimates to initialize AR parameters.
            allocate(x(m-p,p),target(m-p))
            do j=1,p
                x(:,j)=z(p+1-j:m-j)
            end do
            target=z(p+1:m)
            fit=ols(target,x,add_intercept=constant)
            if (fit%status==0) then
                beta(1:offset+p)=fit%params
            end if
            deallocate(x,target)
        end if
        if (.not.valid_coefficients(beta,p,q,offset)) then
            ! An unconstrained OLS AR estimate can be nonstationary in short series.
            do i=1,20
                beta(offset+1:offset+p)=0.5_dp*beta(offset+1:offset+p)
                if (valid_coefficients(beta,p,q,offset)) exit
            end do
        end if
        if (.not.valid_coefficients(beta,p,q,offset)) then
            res%message='Cannot find stationary starting coefficients'
            return
        end if
        call innovations(z,beta,p,q,offset,e,jac)
        ssr=sum(e(burn+1:m)**2)
        if (.not.ieee_is_finite(ssr)) then
            res%message='Nonfinite objective at initial parameters'
            return
        end if
        lambda=1.0e-3_dp
        converged=(k==0 .or. ssr<=tiny(ssr))
        if (k>0) then
            allocate(work_x(neff+k,k),work_y(neff+k))
        end if
        do it=1,limit
            if (converged) exit
            call innovations(z,beta,p,q,offset,e,jac)
            ssr=sum(e(burn+1:m)**2)
            gradsize=maxval(abs(matmul(transpose(jac(burn+1:m,:)),e(burn+1:m))))
            if (gradsize <= eps * max(1.0_dp,ssr)) then
                converged=.true.
                exit
            end if
            accepted=.false.
            do trial=1,22
                ! Levenberg regularization using the same SVD-backed OLS backend.
                work_x=0.0_dp
                work_x(1:neff,:)=jac(burn+1:m,:)
                work_y=0.0_dp
                work_y(1:neff)=-e(burn+1:m)
                do j=1,k
                    coef_scale=max(sum(jac(burn+1:m,j)**2),1.0e-12_dp)
                    work_x(neff+j,j)=sqrt(lambda*coef_scale)
                end do
                fit=ols(work_y,work_x)
                if (fit%status/=0) then
                    res%message='Damped linear least-squares step failed'
                    return
                end if
                candidate=beta+fit%params
                if (valid_coefficients(candidate,p,q,offset)) then
                    call innovations(z,candidate,p,q,offset,trial_e)
                    trial_ssr=sum(trial_e(burn+1:m)**2)
                    if (ieee_is_finite(trial_ssr)) then
                        if (trial_ssr < ssr) then
                            accepted=.true.
                            exit
                        end if
                    end if
                end if
                lambda=min(lambda*10.0_dp,1.0e16_dp)
            end do
            if (.not.accepted) then
                ! Near a stationary point, the step may no longer improve SSR.
                converged=(gradsize <= sqrt(eps)*max(1.0_dp,ssr))
                exit
            end if
            step_norm=maxval(abs(candidate-beta))
            delta_ssr=ssr-trial_ssr
            beta=candidate
            e=trial_e
            ssr=trial_ssr
            res%iterations=it
            lambda=max(lambda*0.3_dp,1.0e-12_dp)
            converged=delta_ssr<=eps*max(1.0_dp,ssr) .and. &
                step_norm<=sqrt(eps)*max(1.0_dp,maxval(abs(beta)))
        end do
        if (.not.converged) then
            res%message='CSS optimizer did not converge; increase max_iter'
            return
        end if
        call innovations(z,beta,p,q,offset,e)
        ssr=sum(e(burn+1:m)**2)
        if (.not.ieee_is_finite(ssr) .or. ssr<=0.0_dp) then
            res%message='Degenerate or nonfinite innovation variance'
            return
        end if
        res%p=p
        res%d=d
        res%q=q
        res%nobs=n
        res%n_eff=neff
        res%include_intercept=constant
        if (constant) res%intercept=beta(1)
        res%ar=beta(offset+1:offset+p)
        res%ma=beta(offset+p+1:offset+p+q)
        res%sigma2=ssr/real(neff,dp)
        res%ssr=ssr
        res%llf=-0.5_dp*real(neff,dp)*(log(2.0_dp*pi)+log(res%sigma2)+1.0_dp)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k+1,dp)
        res%bic=-2.0_dp*res%llf+log(real(neff,dp))*real(k+1,dp)
        res%resid=e
        res%history=y
        res%differenced=z
        res%status=0
        res%message='OK (conditional least squares, not exact Gaussian MLE)'
    end function arima_css

    subroutine innovations(z,beta,p,q,offset,e,jac)
        !! ARMA innovations with zero presample z and shocks. Optionally return
        !! analytic Jacobian of innovations wrt [constant, AR, MA] coefficients.
        real(dp), intent(in) :: z(:)             !! differenced observations, m
        real(dp), intent(in) :: beta(:)          !! [constant], AR, MA coefficients
        integer, intent(in) :: p                 !! AR order
        integer, intent(in) :: q                 !! MA order
        integer, intent(in) :: offset            !! 1 with constant, otherwise 0
        real(dp), intent(out) :: e(:)            !! innovations, m
        real(dp), intent(out), optional :: jac(:,:) !! innovation Jacobian, (m,k)
        integer :: t, j
        e=0.0_dp
        if (present(jac)) jac=0.0_dp
        do t=1,size(z)
            e(t)=z(t)
            if (offset==1) then
                e(t)=e(t)-beta(1)
                if (present(jac)) jac(t,1)=-1.0_dp
            end if
            do j=1,p
                if (t>j) then
                    e(t)=e(t)-beta(offset+j)*z(t-j)
                    if (present(jac)) jac(t,offset+j)=-z(t-j)
                end if
            end do
            do j=1,q
                if (t>j) then
                    e(t)=e(t)-beta(offset+p+j)*e(t-j)
                    if (present(jac)) jac(t,offset+p+j)=-e(t-j)
                end if
            end do
            if (present(jac)) then
                do j=1,q
                    if (t>j) jac(t,:)=jac(t,:)-beta(offset+p+j)*jac(t-j,:)
                end do
            end if
        end do
    end subroutine innovations

    pure logical function valid_coefficients(beta,p,q,offset) result(ok)
        !! Stationarity/invertibility are required for the AR/MA polynomials.
        real(dp), intent(in) :: beta(:)           !! fitted coefficients
        integer, intent(in) :: p                  !! AR order
        integer, intent(in) :: q                  !! MA order
        integer, intent(in) :: offset             !! 1 if intercept
        ok=.false.
        if (.not.all(ieee_is_finite(beta))) return
        if (.not.stable_ar(beta(offset+1:offset+p))) return
        if (.not.stable_ar(-beta(offset+p+1:offset+p+q))) return
        ok=.true.
    end function valid_coefficients

    pure logical function stable_ar(phi) result(ok)
        !! Schur / reverse Levinson recursion, |reflection coefficients| < 1.
        real(dp), intent(in) :: phi(:)             !! AR coefficients, length p
        real(dp) :: a(size(phi)), b(size(phi)), reflection, denom
        integer :: k, j
        ok=.false.
        a=phi
        do k=size(phi),1,-1
            reflection=a(k)
            if (.not.ieee_is_finite(reflection)) return
            if (abs(reflection)>=0.999999_dp) return
            denom=1.0_dp-reflection*reflection
            b=a
            do j=1,k-1
                a(j)=(b(j)+reflection*b(k-j))/denom
            end do
        end do
        ok=.true.
    end function stable_ar

    function arima_forecast(self,steps) result(pred)
        !! Recursive conditional mean on original (undifferenced) scale.
        class(arima_results), intent(in) :: self !! fitted model
        integer, intent(in) :: steps               !! nonnegative horizon
        real(dp), allocatable :: pred(:)           !! forecast levels, length steps
        real(dp), allocatable :: z(:), y(:), shock(:)
        real(dp) :: zhat
        integer :: t, j, h, n, m
        if (self%status/=0) error stop 'arima_forecast: model not fitted'
        if (steps<0) error stop 'arima_forecast: steps must be nonnegative'
        allocate(pred(steps))
        n=size(self%history)
        m=size(self%differenced)
        if (self%exact_likelihood .and. self%diffuse_initialized) then
            ! State contains the original level, its integration state(s),
            ! and the stationary ARMA block. Forecast in observation levels.
            block
                real(dp) :: state(size(self%filtered_state))
                state=self%filtered_state
                do h=1,steps
                    state=matmul(self%transition,state)
                    state(1:self%d)=state(1:self%d)+self%mean
                    pred(h)=state(1)
                end do
            end block
            return
        end if
        if (self%exact_likelihood) then
            ! Exact forecasts condition on the filtered ARMA state, not on
            ! zero-presample recursion residuals (which are different).
            block
                real(dp) :: state(size(self%filtered_state))
                state = self%filtered_state
                y=[self%history,spread(0.0_dp,1,steps)]
                do h=1,steps
                    state=matmul(self%transition,state)
                    zhat=self%mean+state(1)
                    select case(self%d)
                    case(0)
                        y(n+h)=zhat
                    case(1)
                        y(n+h)=y(n+h-1)+zhat
                    case(2)
                        y(n+h)=2.0_dp*y(n+h-1)-y(n+h-2)+zhat
                    end select
                    pred(h)=y(n+h)
                end do
            end block
            return
        end if
        z=[self%differenced,spread(0.0_dp,1,steps)]
        shock=[self%resid,spread(0.0_dp,1,steps)]
        y=[self%history,spread(0.0_dp,1,steps)]
        do h=1,steps
            t=m+h
            zhat=self%intercept
            do j=1,self%p
                if (t>j) zhat=zhat+self%ar(j)*z(t-j)
            end do
            do j=1,self%q
                if (t>j) zhat=zhat+self%ma(j)*shock(t-j)
            end do
            z(t)=zhat
            select case(self%d)
            case(0)
                y(n+h)=zhat
            case(1)
                y(n+h)=y(n+h-1)+zhat
            case(2)
                y(n+h)=2.0_dp*y(n+h-1)-y(n+h-2)+zhat
            end select
            pred(h)=y(n+h)
        end do
    end function arima_forecast
    function arima_forecast_variance(self,steps) result(variance)
        !! Forecast error variance for exact ARIMA on the ORIGINAL level scale.
        !! Treats estimated parameters as fixed; excludes parameter uncertainty.
        class(arima_results), intent(in) :: self !! exact fitted result
        integer, intent(in) :: steps             !! horizon, >= 0
        real(dp), allocatable :: variance(:)     !! forecast-error variance, length steps
        real(dp), allocatable :: future_cov(:,:), state_cov(:,:,:), cross(:,:), weight(:)
        real(dp), allocatable :: nextcov(:,:)
        integer :: n, h, i, j, k
        if (self%status/=0 .or. .not.self%exact_likelihood) &
            error stop 'forecast_variance: requires a successful arima_mle result'
        if (steps<0) error stop 'forecast_variance: steps must be nonnegative'
        allocate(variance(steps))
        variance=0.0_dp
        if (steps==0) return
        if (self%diffuse_initialized) then
            ! The integrated level is explicitly in state element 1. Its
            ! predictive variance already accumulates all integration and
            ! ARMA cross-covariances; no post-filter reintegration required.
            block
                real(dp) :: pmat(size(self%filtered_cov,1),size(self%filtered_cov,2))
                pmat=self%filtered_cov
                do h=1,steps
                    pmat=matmul(matmul(self%transition,pmat),transpose(self%transition))+self%shock_cov
                    pmat=0.5_dp*(pmat+transpose(pmat))
                    variance(h)=self%sigma2*max(0.0_dp,pmat(1,1))
                end do
            end block
            return
        end if
        n=size(self%transition,1)
        allocate(future_cov(steps,steps), state_cov(n,n,steps), cross(n,n), nextcov(n,n), weight(steps))
        nextcov=self%filtered_cov
        do h=1,steps
            nextcov=matmul(matmul(self%transition,nextcov),transpose(self%transition))+self%shock_cov
            state_cov(:,:,h)=nextcov
        end do
        future_cov=0.0_dp
        do i=1,steps
            cross=state_cov(:,:,i)
            future_cov(i,i)=cross(1,1)
            do j=i+1,steps
                cross=matmul(cross,transpose(self%transition))
                future_cov(i,j)=cross(1,1)
                future_cov(j,i)=future_cov(i,j)
            end do
        end do
        do h=1,steps
            weight=0.0_dp
            select case(self%d)
            case(0)
                weight(h)=1.0_dp
            case(1)
                weight(1:h)=1.0_dp
            case(2)
                do k=1,h
                    weight(k)=real(h-k+1,dp)
                end do
            end select
            variance(h)=self%sigma2*dot_product(weight,matmul(future_cov,weight))
            variance(h)=max(variance(h),0.0_dp)
        end do
    end function arima_forecast_variance

    function arima_forecast_interval(self,steps,alpha) result(bounds)
        !! Pointwise Gaussian 1-alpha predictive intervals for future levels.
        !! Conditional on fitted coefficients and sigma2 (parameter uncertainty excluded).
        class(arima_results), intent(in) :: self !! exact fitted result
        integer, intent(in) :: steps             !! horizon, >=0
        real(dp), intent(in), optional :: alpha  !! two-sided significance, default 0.05
        real(dp), allocatable :: bounds(:,:)     !! shape (steps,2), lower/upper
        real(dp), allocatable :: pred(:), var(:)
        real(dp) :: significance, critical
        significance=0.05_dp
        if (present(alpha)) significance=alpha
        if (.not.ieee_is_finite(significance) .or. significance<=0.0_dp .or. significance>=1.0_dp) &
            error stop 'forecast_interval: alpha must be strictly between 0 and 1'
        pred=self%forecast(steps)
        var=self%forecast_variance(steps)
        critical=normal_ppf(1.0_dp-0.5_dp*significance)
        allocate(bounds(steps,2))
        bounds(:,1)=pred-critical*sqrt(var)
        bounds(:,2)=pred+critical*sqrt(var)
    end function arima_forecast_interval
end module statsmodels_arima
