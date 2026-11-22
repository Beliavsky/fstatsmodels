! SPDX-License-Identifier: MIT
! Iterative feasible generalized least squares with AR(p) disturbances.
! Numerical conventions follow statsmodels.regression.linear_model.GLSAR (0.14.6).
module statsmodels_glsar
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : pinv
    use statsmodels_regression, only : regression_results, ols
    implicit none
    private
    integer, parameter :: dp = real64
    public :: glsar_results, glsar_fit, glsar, glsar_fit_given_rho
    public :: glsar_whiten_vector, glsar_whiten_matrix, glsar_yule_walker

    type :: glsar_results
        !! The intercept is never automatically inserted in X.
        type(regression_results) :: regression       !! final OLS on the AR-whitened observations
        real(dp), allocatable :: params(:)            !! regression coefficients, (k)
        real(dp), allocatable :: rho(:)               !! final AR coefficients, (p)
        real(dp), allocatable :: bse(:)               !! estimated standard errors, (k)
        real(dp), allocatable :: pvalues(:)           !! two-sided Student-t probabilities, (k)
        real(dp), allocatable :: cov_params(:,:)      !! parameter covariance, (k,k)
        real(dp), allocatable :: resid(:)             !! unwhitened residuals, length n
        real(dp), allocatable :: wresid(:)            !! AR-whitened residuals, length n-p
        real(dp), allocatable :: fittedvalues(:)      !! fitted values on original X, length n
        real(dp), allocatable :: params_history(:,:)  !! parameter vectors at successive fits, (k, n_fits)
        real(dp), allocatable :: rho_history(:,:)     !! initial and updated rho, (p, n_rho_steps+1)
        real(dp) :: ssr = 0.0_dp                      !! whitened residual sum of squares
        real(dp) :: scale = 0.0_dp                    !! ssr / (n-p-rank(Xwhitened))
        real(dp) :: llf = 0.0_dp                      !! conditional Gaussian likelihood
        real(dp) :: aic = 0.0_dp                      !! model Akaike criterion
        real(dp) :: bic = 0.0_dp                      !! model Bayesian criterion
        real(dp) :: ar_sigma = 0.0_dp                 !! final Yule-Walker innovation scale, if estimated
        integer :: nobs = 0                          !! original sample size
        integer :: nobs_effective = 0                !! whitened sample size (n-p)
        integer :: order = 0                         !! AR lag order p
        integer :: iterations = 0                    !! iteration count in statsmodels convention
        integer :: n_fits = 0                        !! actual number of GLS solves
        integer :: df_resid = 0                      !! residual degrees of freedom
        integer :: status = 1                        !! zero on success; nonzero on invalid/failed fit
        logical :: converged = .false.               !! statsmodels iterative convergence criterion met
        character(len=160) :: message = 'Not fitted' !! result status
    contains
        procedure :: predict => glsar_predict
    end type glsar_results

    interface glsar
        module procedure glsar_fit
    end interface glsar

contains

    function glsar_fit(y, x, order, maxiter, rtol, rho_init) result(res)
        !! Feasible GLSAR, updating AR(p) coefficients from full-sample residuals.
        !! Uses adjusted, demeaned Yule-Walker equations, as in statsmodels.
        real(dp), intent(in) :: y(:)                !! dependent variable, length n
        real(dp), intent(in) :: x(:,:)              !! regressors (n,k), including intercept if wanted
        integer, intent(in), optional :: order      !! AR lag order (default 1, 0 gives ordinary OLS)
        integer, intent(in), optional :: maxiter    !! maximum GLS fits, default 3
        real(dp), intent(in), optional :: rtol      !! relative convergence tolerance, default 1e-4
        real(dp), intent(in), optional :: rho_init(:) !! user-supplied initial AR coefficients, length p
        type(glsar_results) :: res                  !! fit and AR-coefficient history
        integer :: p, m
        real(dp) :: tol
        real(dp), allocatable :: initial(:)
        p = 1
        if (present(order)) p = order
        m = 3
        if (present(maxiter)) m = maxiter
        tol = 1.0e-4_dp
        if (present(rtol)) tol = rtol
        res%message = 'AR order must be nonnegative'
        if (p < 0) return
        allocate(initial(p))
        initial = 0.0_dp
        if (present(rho_init)) then
            res%message = 'Initial AR coefficient vector must have length p'
            if (size(rho_init) /= p) return
            initial = rho_init
        end if
        call fit_glsar(y, x, initial, m, tol, .true., res)
    end function glsar_fit

    function glsar_fit_given_rho(y, x, rho) result(res)
        !! One GLS fit with fixed user-supplied AR(p) coefficients; no iteration.
        real(dp), intent(in) :: y(:)                !! dependent variable (n)
        real(dp), intent(in) :: x(:,:)              !! regressors (n,k)
        real(dp), intent(in) :: rho(:)              !! fixed AR coefficients (p)
        type(glsar_results) :: res                  !! conditional GLS fit
        call fit_glsar(y, x, rho, 1, 1.0e-4_dp, .false., res)
    end function glsar_fit_given_rho

    subroutine fit_glsar(y, x, initial, maxiter, rtol, update, res)
        real(dp), intent(in) :: y(:)                    !! observed responses, length n
        real(dp), intent(in) :: x(:,:)                  !! design matrix (n,k)
        real(dp), intent(in) :: initial(:)              !! initial AR coefficients (p)
        integer, intent(in) :: maxiter                  !! maximum fit count, at least 1
        real(dp), intent(in) :: rtol                    !! relative convergence tolerance
        logical, intent(in) :: update                  !! whether to perform Yule-Walker iterations
        type(glsar_results), intent(out) :: res         !! GLSAR output
        type(regression_results) :: fitted
        real(dp), allocatable :: rho(:), next_rho(:), previous(:), whitened_y(:), whitened_x(:,:)
        real(dp), allocatable :: full_residual(:), history_params(:,:), history_rho(:,:)
        real(dp) :: sigma, difference
        integer :: n, k, p, i, j, fit_count, rho_count, yw_status
        logical :: converged

        n = size(y)
        k = size(x,2)
        p = size(initial)
        res%nobs = n
        res%order = p
        res%nobs_effective = n - p
        res%message = 'Require n > p+k, k >= 1, and size(X,1) == size(y)'
        if (k < 1 .or. size(x,1) /= n .or. n <= p + k) return
        res%message = 'maxiter must be at least one'
        if (maxiter < 1) return
        res%message = 'rtol must be finite and positive'
        if (.not. ieee_is_finite(rtol)) return
        if (rtol <= 0.0_dp) return
        res%message = 'y, X and initial AR coefficients must be finite'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) return
        if (.not. all(ieee_is_finite(initial))) return
        rho = initial
        allocate(previous(k), history_params(k,maxiter), history_rho(p,maxiter))
        fit_count = 0
        rho_count = 1
        history_rho(:,1) = rho
        converged = .false.
        sigma = ieee_value(0.0_dp, ieee_quiet_nan)

        if (update) then
            do i = 1, maxiter - 1
                call fit_once(y, x, rho, fitted)
                if (fitted%status /= 0) then
                    res%message = 'Whitened least-squares fit failed: '//trim(fitted%message)
                    return
                end if
                if (fitted%rank /= k) then
                    res%status = 2
                    res%message = 'Whitened regression design is rank deficient'
                    return
                end if
                fit_count = fit_count + 1
                history_params(:,fit_count) = fitted%params
                if (i > 1) then
                    difference = 0.0_dp
                    do j = 1, k
                        if (previous(j) == 0.0_dp) then
                            if (fitted%params(j) /= 0.0_dp) difference = huge(1.0_dp)
                        else
                            difference = max(difference, abs((previous(j) - fitted%params(j))/previous(j)))
                        end if
                    end do
                    if (difference < rtol) then
                        converged = .true.
                        exit
                    end if
                end if
                previous = fitted%params
                full_residual = y - matmul(x, fitted%params)
                call glsar_yule_walker(full_residual, p, next_rho, sigma, yw_status)
                if (yw_status /= 0) then
                    res%status = 3
                    res%message = 'Yule-Walker AR estimation failed'
                    return
                end if
                rho = next_rho
                rho_count = rho_count + 1
                history_rho(:,rho_count) = rho
            end do
        end if

        ! Always do the final GLS fit.  If iteration converged, statsmodels
        ! repeats the last fit without updating rho; retain this convention.
        call fit_once(y, x, rho, fitted)
        if (fitted%status /= 0) then
            res%message = 'Final whitened least-squares fit failed: '//trim(fitted%message)
            return
        end if
        if (fitted%rank /= k) then
            res%status = 2
            res%message = 'Final whitened design is rank deficient'
            return
        end if
        fit_count = fit_count + 1
        history_params(:,fit_count) = fitted%params
        res%iterations = fit_count
        if (converged) res%iterations = fit_count - 1
        res%n_fits = fit_count
        res%converged = converged
        res%rho = rho
        res%params_history = history_params(:,1:merge(fit_count-1,fit_count,converged))
        res%rho_history = history_rho(:,1:rho_count)
        res%regression = fitted
        res%params = fitted%params
        res%bse = fitted%bse
        res%pvalues = fitted%pvalues
        res%cov_params = fitted%cov_params
        res%fittedvalues = matmul(x, fitted%params)
        res%resid = y - res%fittedvalues
        res%wresid = fitted%resid
        res%ssr = fitted%ssr
        res%scale = fitted%scale
        res%llf = fitted%llf
        res%aic = fitted%aic
        res%bic = fitted%bic
        res%df_resid = fitted%df_resid
        res%ar_sigma = sigma
        res%status = 0
        res%message = 'OK'
    end subroutine fit_glsar

    subroutine fit_once(y, x, rho, fit)
        real(dp), intent(in) :: y(:)                   !! original responses, length n
        real(dp), intent(in) :: x(:,:)                 !! original regressors (n,k)
        real(dp), intent(in) :: rho(:)                 !! AR coefficient vector (p)
        type(regression_results), intent(out) :: fit !! OLS fit on AR-whitened data
        real(dp), allocatable :: wy(:), wx(:,:)
        wy = glsar_whiten_vector(y, rho)
        wx = glsar_whiten_matrix(x, rho)
        fit = ols(wy, wx, use_t=.true.)
    end subroutine fit_once

    function glsar_whiten_vector(y, rho) result(out)
        !! Apply y(t) - sum_{j=1}^p rho(j)*y(t-j); discard first p rows.
        real(dp), intent(in) :: y(:)       !! sequence, length n
        real(dp), intent(in) :: rho(:)     !! AR coefficients, length p
        real(dp), allocatable :: out(:)    !! n-p transformed observations
        integer :: n, p, lag
        n = size(y)
        p = size(rho)
        if (p >= n) then
            allocate(out(0))
            return
        end if
        out = y(p+1:n)
        do lag = 1, p
            out = out - rho(lag)*y(p+1-lag:n-lag)
        end do
    end function glsar_whiten_vector

    function glsar_whiten_matrix(x, rho) result(out)
        !! Whiten each design column with the same fixed AR(p) lag polynomial.
        real(dp), intent(in) :: x(:,:)     !! regressor matrix (n,k)
        real(dp), intent(in) :: rho(:)     !! AR coefficients, length p
        real(dp), allocatable :: out(:,:)  !! transformed design (n-p,k)
        integer :: n, p, lag
        n = size(x,1)
        p = size(rho)
        if (p >= n) then
            allocate(out(0,size(x,2)))
            return
        end if
        out = x(p+1:n,:)
        do lag = 1, p
            out = out - rho(lag)*x(p+1-lag:n-lag,:)
        end do
    end function glsar_whiten_matrix

    subroutine glsar_yule_walker(residual, order, rho, sigma, status, method)
        !! Adjusted demeaned Yule-Walker covariance convention of statsmodels.
        real(dp), intent(in) :: residual(:)     !! unwhitened model residuals (n)
        integer, intent(in) :: order             !! autoregressive order p, 0<=p<n
        real(dp), allocatable, intent(out) :: rho(:) !! estimated AR coefficients, length p
        real(dp), intent(out) :: sigma            !! sqrt estimated innovation variance (NaN if nonpositive)
        integer, intent(out) :: status            !! 0 success, 1 invalid inputs, 2 SVD failure
        character(len=*), intent(in), optional :: method !! adjusted (default), mle
        real(dp), allocatable :: centered(:), acov(:), toeplitz(:,:), inverse(:,:)
        integer :: n, p, lag, i, j, svd_status
        character(len=12) :: scheme
        real(dp) :: innovation
        n = size(residual)
        p = order
        sigma = ieee_value(0.0_dp, ieee_quiet_nan)
        status = 1
        if (p < 0 .or. p >= n .or. n < 2) return
        if (.not. all(ieee_is_finite(residual))) return
        scheme = 'adjusted'
        if (present(method)) scheme = method
        if (scheme /= 'adjusted' .and. scheme /= 'mle') return
        allocate(rho(p))
        rho = 0.0_dp
        centered = residual - sum(residual)/real(n,dp)
        allocate(acov(0:p))
        acov(0) = dot_product(centered,centered)/real(n,dp)
        if (p == 0) then
            sigma = sqrt(max(0.0_dp,acov(0)))
            status = 0
            return
        end if
        do lag = 1, p
            if (scheme == 'adjusted') then
                acov(lag) = dot_product(centered(1:n-lag),centered(1+lag:n))/real(n-lag,dp)
            else
                acov(lag) = dot_product(centered(1:n-lag),centered(1+lag:n))/real(n,dp)
            end if
        end do
        allocate(toeplitz(p,p),inverse(p,p))
        do i = 1, p
            do j = 1, p
                toeplitz(i,j) = acov(abs(i-j))
            end do
        end do
        call pinv(toeplitz, inverse, svd_status)
        status = 2
        if (svd_status /= linalg_status_success) return
        rho = matmul(inverse,acov(1:p))
        innovation = acov(0)-dot_product(acov(1:p),rho)
        if (innovation > 0.0_dp) sigma = sqrt(innovation)
        if (.not. all(ieee_is_finite(rho))) return
        status = 0
    end subroutine glsar_yule_walker

    function glsar_predict(self, xnew) result(yhat)
        !! Predictions on the original (unwhitened) regressor scale.
        class(glsar_results), intent(in) :: self !! fitted GLSAR result
        real(dp), intent(in) :: xnew(:,:)          !! predictor rows (m,k)
        real(dp), allocatable :: yhat(:)           !! conditional means (m)
        yhat = spread(ieee_value(0.0_dp,ieee_quiet_nan),1,size(xnew,1))
        if (self%status /= 0) return
        if (size(xnew,2) /= size(self%params)) return
        if (.not. all(ieee_is_finite(xnew))) return
        yhat = matmul(xnew,self%params)
    end function glsar_predict

end module statsmodels_glsar
