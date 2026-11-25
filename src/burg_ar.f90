! SPDX-License-Identifier: MIT
! Independent Fortran translation of
! statsmodels.tsa.arima.estimators.burg and statsmodels.regression.linear_model.burg.
! Uses the existing Burg PACF recursion, then converts reflection coefficients
! into AR(p) coefficients by the step-up (Levinson-Durbin) recursion.
module statsmodels_burg_ar
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_pacf_burg, only : pacf_burg_result, pacf_burg_results
    implicit none
    private
    integer, parameter :: dp = real64
    public :: burg_ar_fit, burg_ar, burg_ar_results

    type :: burg_ar_results
        !! AR(p) Burg fit; sigma2 follows statsmodels, not conditional SSR/n.
        integer :: order = 0                       !! requested AR order p
        integer :: nobs = 0                        !! number of observations
        integer :: status = 1                      !! 0 success, 1 data, 2 order, 3 degenerate recursion
        logical :: demean = .true.                 !! whether sample mean is subtracted in Burg recursion
        real(dp) :: mean = 0.0_dp                  !! sample mean, or zero if demean is false
        real(dp) :: intercept = 0.0_dp             !! mean * (1 - sum(ar)); for forecasting
        real(dp) :: sigma2 = 0.0_dp                !! Burg innovation variance at lag p
        real(dp), allocatable :: ar(:)              !! AR coefficients, indices 1:p
        real(dp), allocatable :: pacf(:)            !! Burg reflection coefficients, indices 0:p
        real(dp), allocatable :: variance_path(:)   !! Burg innovation variances, indices 0:p
        real(dp), allocatable :: history(:)         !! original time series, length nobs
        real(dp), allocatable :: fittedvalues(:)    !! one-step fitted means; first p are NaN
        real(dp), allocatable :: resid(:)           !! one-step errors; first p are NaN
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: forecast => burg_ar_forecast
    end type burg_ar_results

contains

    function burg_ar_fit(x, ar_order, demean) result(res)
        !! Fit an AR(p) model by the Burg method.
        !! Corresponds to statsmodels.tsa.arima.estimators.burg.
        !! p=0 uses the population variance around the sample mean, even if
        !! demean=.false., following statsmodels' special case.
        real(dp), intent(in) :: x(:)                !! finite, time-ordered observations
        integer, intent(in), optional :: ar_order   !! nonnegative AR order; default zero
        logical, intent(in), optional :: demean     !! remove sample mean; default true
        type(burg_ar_results) :: res
        type(pacf_burg_results) :: pacf_fit
        real(dp), allocatable :: previous(:), updated(:)
        real(dp) :: reflection, nan, total_mean, prediction
        integer :: n, p, i, k, j

        n = size(x)
        res%nobs = n
        if (present(demean)) res%demean = demean
        p = 0
        if (present(ar_order)) p = ar_order
        res%order = p
        allocate(res%ar(0), res%pacf(0), res%variance_path(0))
        if (n < 1 .or. .not.all(ieee_is_finite(x))) then
            res%message = 'At least one finite observation is required'
            return
        end if
        if (p < 0 .or. p >= n) then
            res%status = 2
            res%message = 'AR order must satisfy 0 <= ar_order < nobs'
            return
        end if
        total_mean = sum(x)/real(n,dp)
        if (.not.ieee_is_finite(total_mean)) then
            res%message = 'Mean is not finite'
            return
        end if
        res%mean = 0.0_dp
        if (res%demean) res%mean = total_mean
        allocate(res%history(n))
        res%history(:) = x
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%fittedvalues(n),res%resid(n))
        res%fittedvalues = nan
        res%resid = nan
        if (p == 0) then
            ! statsmodels.tsa.arima.estimators.burg returns np.var(endog).
            res%sigma2 = sum((x - total_mean)**2)/real(n,dp)
            if (.not.ieee_is_finite(res%sigma2)) then
                res%message = 'Sample variance is not finite'
                return
            end if
            deallocate(res%pacf,res%variance_path)
            allocate(res%pacf(0:0),res%variance_path(0:0))
            res%pacf(0) = 1.0_dp
            res%variance_path(0) = res%sigma2
            res%intercept = res%mean
            res%fittedvalues = res%mean
            res%resid = x - res%mean
            res%status = 0
            res%message = 'ok'
            return
        end if

        pacf_fit = pacf_burg_result(x,nlags=p,demean=res%demean)
        if (pacf_fit%status /= 0) then
            res%status = pacf_fit%status
            res%message = pacf_fit%message
            return
        end if
        deallocate(res%pacf,res%variance_path,res%ar)
        allocate(res%pacf(0:p),res%variance_path(0:p),res%ar(p))
        res%pacf = pacf_fit%pacf
        res%variance_path = pacf_fit%sigma2
        res%sigma2 = res%variance_path(p)
        res%ar = 0.0_dp
        do k = 1, p
            reflection = res%pacf(k)
            if (.not.ieee_is_finite(reflection) .or. abs(reflection) > 1.0_dp) then
                res%status = 3
                res%message = 'Invalid Burg reflection coefficient'
                return
            end if
            if (k > 1) then
                previous = res%ar(1:k-1)
                updated = previous
                do j = 1, k-1
                    updated(j) = previous(j) - reflection*previous(k-j)
                end do
                res%ar(1:k-1) = updated
            end if
            res%ar(k) = reflection
        end do
        res%intercept = res%mean*(1.0_dp-sum(res%ar))
        if (.not.all(ieee_is_finite(res%ar)) .or. .not.ieee_is_finite(res%sigma2) .or. &
            .not.ieee_is_finite(res%intercept) .or. res%sigma2 < 0.0_dp) then
            res%status = 3
            res%message = 'Nonfinite or negative variance in Burg estimate'
            return
        end if
        do i = p+1, n
            prediction = res%intercept
            do j = 1, p
                prediction = prediction + res%ar(j)*x(i-j)
            end do
            res%fittedvalues(i) = prediction
            res%resid(i) = x(i) - prediction
        end do
        res%status = 0
        res%message = 'ok'
    end function burg_ar_fit

    function burg_ar(x, order, demean, sigma2, status) result(ar)
        !! Array-valued interface corresponding to statsmodels.linear_model.burg.
        !! Unlike that Python API, order=0 is accepted (empty AR coefficient array).
        real(dp), intent(in) :: x(:)                    !! finite time-ordered observations
        integer, intent(in), optional :: order          !! nonnegative AR order, default zero
        logical, intent(in), optional :: demean         !! remove sample mean, default true
        real(dp), intent(out), optional :: sigma2        !! innovation variance, zero on failure
        integer, intent(out), optional :: status        !! 0 if successful
        real(dp), allocatable :: ar(:)                   !! AR coefficients, length p (empty on error)
        type(burg_ar_results) :: result

        result = burg_ar_fit(x,ar_order=order,demean=demean)
        if (result%status == 0) then
            ar = result%ar
        else
            allocate(ar(0))
        end if
        if (present(sigma2)) then
            sigma2 = 0.0_dp
            if (result%status == 0) sigma2 = result%sigma2
        end if
        if (present(status)) status = result%status
    end function burg_ar

    function burg_ar_forecast(self, steps, valid) result(pred)
        !! Conditional AR forecast E[y(n+h) | y(1:n)] for h=1,...,steps.
        class(burg_ar_results), intent(in) :: self     !! previously successful Burg fit
        integer, intent(in) :: steps                   !! number of future observations, >=0
        logical, intent(out), optional :: valid       !! true on successful prediction
        real(dp), allocatable :: pred(:)                !! conditional mean forecasts, length steps
        real(dp), allocatable :: values(:)
        real(dp) :: forecast_value
        integer :: h, j, n, p

        if (present(valid)) valid = .false.
        allocate(pred(0))
        if (self%status /= 0 .or. steps < 0 .or. .not.allocated(self%history)) return
        n = self%nobs
        p = self%order
        if (p > n .or. steps > huge(n) - n) return
        deallocate(pred)
        allocate(pred(steps))
        if (steps == 0) then
            if (present(valid)) valid = .true.
            return
        end if
        allocate(values(n+steps))
        values(1:n) = self%history
        do h = 1, steps
            forecast_value = self%intercept
            do j = 1, p
                forecast_value = forecast_value + self%ar(j)*values(n+h-j)
            end do
            pred(h) = forecast_value
            values(n+h) = forecast_value
        end do
        if (.not.all(ieee_is_finite(pred))) then
            deallocate(pred)
            allocate(pred(0))
            return
        end if
        if (present(valid)) valid = .true.
    end function burg_ar_forecast

end module statsmodels_burg_ar
