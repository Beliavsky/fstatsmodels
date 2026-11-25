! SPDX-License-Identifier: MIT
! Independent Fortran implementation of the Durbin-Levinson AR(p) estimator
! statsmodels.tsa.arima.estimators.durbin_levinson and of the standalone
! statsmodels.tsa.arima.estimators.yule_walker AR estimator.
!
! The biased and lag-adjusted sample autocovariances are calculated explicitly;
! one recursion yields AR coefficients and innovations variances at every order.
! No external linear-algebra or optimization package is required.
module statsmodels_ar_moment_estimators
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: ar_moment_results, durbin_levinson_ar_fit, yule_walker_ar_fit

    type :: ar_moment_results
        !! Estimates of AR models of orders zero through `order`.
        integer :: status = 1                           !! 0 successful; 1 invalid data; 2 invalid order; 3 singular
        integer :: nobs = 0                             !! number of observations
        integer :: order = 0                            !! maximum fitted AR order
        logical :: demean = .true.                      !! subtract the sample mean before computing covariances
        logical :: adjusted = .false.                   !! divide lag-k cross product by n-k, not n
        character(len=180) :: message = 'Not fitted'
        real(dp) :: mean = 0.0_dp                       !! sample mean if demean, else zero
        real(dp) :: intercept = 0.0_dp                  !! implied final AR intercept
        real(dp) :: sigma2 = 0.0_dp                     !! final innovation variance
        real(dp), allocatable :: ar(:)                   !! fitted AR(order) coefficients
        real(dp), allocatable :: coefficients(:,:)       !! coefficients(1:k,k), at each order k (p,p)
        real(dp), allocatable :: reflection(:)           !! reflection coefficients 0:p, reflection(0)=1
        real(dp), allocatable :: variance_path(:)        !! innovation variances 0:p
        real(dp), allocatable :: autocovariance(:)       !! autocovariances for lags 0:p
        real(dp), allocatable :: history(:)              !! original input series
        real(dp), allocatable :: fittedvalues(:)         !! one-step predictions, first p undefined
        real(dp), allocatable :: resid(:)                !! one-step residuals, first p undefined
    contains
        procedure :: forecast => ar_moment_forecast
        procedure :: coefficients_at_order => ar_moment_coefficients_at_order
    end type ar_moment_results

contains

    function durbin_levinson_ar_fit(x, ar_order, demean, adjusted) result(res)
        !! Fit all AR orders from 0 through p using Durbin-Levinson recursions.
        !! For each order k the coefficient vector is res%coefficients(1:k,k).
        real(dp), intent(in) :: x(:)                    !! finite, time-ordered observations
        integer, intent(in), optional :: ar_order       !! maximum order 0 <= p < n, default 0
        logical, intent(in), optional :: demean         !! subtract sample mean, default true
        logical, intent(in), optional :: adjusted       !! use divisor n-lag, default false
        type(ar_moment_results) :: res
        real(dp), allocatable :: centered(:)
        real(dp) :: cov, numerator, kappa, nan, current, term
        integer :: n, p, i, k, j, lag

        n = size(x)
        res%nobs = n
        p = 0
        if (present(ar_order)) p = ar_order
        res%order = p
        if (present(demean)) res%demean = demean
        if (present(adjusted)) res%adjusted = adjusted
        res%message = 'Require finite input containing at least one observation'
        if (n < 1) return
        if (.not.all(ieee_is_finite(x))) return
        res%message = 'AR order must satisfy 0 <= p < nobs'
        if (p < 0 .or. p >= n) then
            res%status = 2
            return
        end if
        if (res%demean) res%mean = sum(x)/real(n, dp)
        res%message = 'Nonfinite centered observations'
        if (.not.ieee_is_finite(res%mean)) return
        allocate(centered(n))
        centered = x - res%mean
        if (.not.all(ieee_is_finite(centered))) return
        allocate(res%autocovariance(0:p),res%variance_path(0:p), &
            res%reflection(0:p),res%coefficients(p,p),res%ar(p))
        res%coefficients = 0.0_dp
        res%reflection = 0.0_dp
        res%reflection(0) = 1.0_dp
        res%variance_path = 0.0_dp
        res%ar = 0.0_dp
        do lag = 0, p
            cov = dot_product(centered(1:n-lag),centered(1+lag:n))
            if (res%adjusted) then
                res%autocovariance(lag) = cov/real(n-lag,dp)
            else
                res%autocovariance(lag) = cov/real(n,dp)
            end if
        end do
        if (.not.all(ieee_is_finite(res%autocovariance))) then
            res%message = 'Autocovariance computation overflowed'
            return
        end if
        res%variance_path(0) = res%autocovariance(0)
        if (p > 0 .and. res%variance_path(0) <= 0.0_dp) then
            res%status = 3
            res%message = 'Lag-zero covariance must be positive for p > 0'
            return
        end if
        ! For p=0, statsmodels permits zero variance, e.g. a constant series.
        do k = 1, p
            numerator = res%autocovariance(k)
            if (k > 1) then
                do j = 1, k-1
                    numerator = numerator - res%coefficients(j,k-1)*res%autocovariance(k-j)
                end do
            end if
            if (res%variance_path(k-1) <= 0.0_dp) then
                res%status = 3
                res%message = 'Nonpositive innovation variance'
                return
            end if
            kappa = numerator/res%variance_path(k-1)
            if (.not.ieee_is_finite(kappa)) then
                res%status = 3
                res%message = 'Nonfinite reflection coefficient'
                return
            end if
            res%reflection(k) = kappa
            res%coefficients(k,k) = kappa
            if (k > 1) then
                do j = 1, k-1
                    res%coefficients(j,k) = res%coefficients(j,k-1) - &
                        kappa*res%coefficients(k-j,k-1)
                end do
            end if
            current = res%variance_path(k-1)*(1.0_dp-kappa**2)
            if (.not.ieee_is_finite(current) .or. current <= 0.0_dp) then
                res%status = 3
                res%message = 'Nonpositive innovation variance (adjusted covariances may be indefinite)'
                return
            end if
            res%variance_path(k) = current
        end do
        if (p > 0) res%ar = res%coefficients(1:p,p)
        res%sigma2 = res%variance_path(p)
        res%intercept = res%mean*(1.0_dp-sum(res%ar))
        res%message = 'Nonfinite output'
        if (.not.ieee_is_finite(res%sigma2) .or. .not.all(ieee_is_finite(res%ar)) .or. &
            .not.ieee_is_finite(res%intercept)) return
        allocate(res%history(n),res%fittedvalues(n),res%resid(n))
        res%history = x
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        res%fittedvalues = nan
        res%resid = nan
        do i = p+1, n
            term = res%intercept
            do j = 1,p
                term = term + res%ar(j)*x(i-j)
            end do
            res%fittedvalues(i) = term
            res%resid(i) = x(i)-term
        end do
        res%status = 0
        res%message = 'ok'
    end function durbin_levinson_ar_fit

    function yule_walker_ar_fit(x, ar_order, demean, adjusted) result(res)
        !! Yule-Walker fit for AR(p): same moment equations as the final
        !! Durbin-Levinson estimate; outputs its entire recursion as a bonus.
        real(dp), intent(in) :: x(:)                    !! finite time series, length n
        integer, intent(in), optional :: ar_order       !! order 0 <= p < n, default zero
        logical, intent(in), optional :: demean         !! subtract sample mean, default true
        logical, intent(in), optional :: adjusted       !! lag-adjusted covariance, default false
        type(ar_moment_results) :: res
        res = durbin_levinson_ar_fit(x,ar_order,demean,adjusted)
    end function yule_walker_ar_fit

    function ar_moment_coefficients_at_order(self, order, valid) result(ar)
        !! Retrieve AR coefficients estimated for order k, k=0...p.
        class(ar_moment_results), intent(in) :: self     !! fitted AR moment result
        integer, intent(in) :: order                    !! desired AR order, 0..p
        logical, intent(out), optional :: valid         !! true if order and fit are valid
        real(dp), allocatable :: ar(:)                  !! AR coefficients, length k
        logical :: ok
        ok = self%status == 0 .and. order>=0 .and. order<=self%order
        allocate(ar(0))
        if (ok .and. order > 0) ar=self%coefficients(1:order,order)
        if (present(valid)) valid=ok
    end function ar_moment_coefficients_at_order

    function ar_moment_forecast(self, steps, valid) result(pred)
        !! Return conditional means for 1...steps, recursively applying AR(p).
        class(ar_moment_results), intent(in) :: self     !! successfully fitted result
        integer, intent(in) :: steps                    !! nonnegative forecast horizon
        logical, intent(out), optional :: valid         !! successful prediction
        real(dp), allocatable :: pred(:), augmented(:)
        real(dp) :: next_value
        logical :: ok
        integer :: h, j, n, p
        ok = self%status == 0 .and. steps>=0
        allocate(pred(0))
        if (present(valid)) valid=ok
        if (.not.ok) return
        n=self%nobs
        p=self%order
        allocate(augmented(n+steps))
        augmented(1:n)=self%history
        deallocate(pred)
        allocate(pred(steps))
        do h=1,steps
            next_value=self%intercept
            do j=1,p
                next_value=next_value + self%ar(j)*augmented(n+h-j)
            end do
            pred(h)=next_value
            augmented(n+h)=next_value
        end do
    end function ar_moment_forecast
end module statsmodels_ar_moment_estimators
