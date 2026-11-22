! SPDX-License-Identifier: MIT
! Innovations-method, non-maximum-likelihood MA(q) parameter estimation.
!
! Corresponds to statsmodels.tsa.arima.estimators.innovations.innovations.
module statsmodels_innovations_estimator
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_innovations, only : innovations_algo, innovations_results
    implicit none
    private
    integer, parameter :: dp = real64

    public :: innovations, innovations_ma_fit, innovations_estimation_results

    type :: innovations_estimation_results
        !! Estimates for MA orders 0 through ma_order.
        !! The i-th Fortran row corresponds to the MA(i-1) model.
        real(dp), allocatable :: ma(:,:)      !! (ma_order+1, ma_order); leading coefficients for each order
        real(dp), allocatable :: sigma2(:)    !! (ma_order+1); innovation variance for orders 0, ..., ma_order
        real(dp), allocatable :: acov(:)      !! (ma_order+1); biased sample autocovariance, lags 0, ..., ma_order
        real(dp) :: mean = 0.0_dp            !! mean removed at estimator level if demean=.true.
        integer :: ma_order = 0             !! maximum requested MA order
        integer :: nobs = 0                 !! number of observations
        integer :: status = 1               !! 0=success, 1=invalid data, 2=invalid order, 3=recursion failure
        character(len=160) :: message = 'Not evaluated' !! status description
    contains
        procedure :: coefficients => innovations_coefficients
    end type innovations_estimation_results

contains

    function innovations(endog, ma_order, demean) result(fit)
        !! Estimate all consecutive MA orders from 0 to ma_order using
        !! sample autocovariances and the finite-order innovations recursion.
        !!
        !! Statsmodels 0.14.6 calls acovf with its default demean=True after
        !! optional preliminary demeaning. Hence the sample autocovariances
        !! are centered even if the estimator's demean=False is selected.
        !! This convention is reproduced for reference compatibility.
        real(dp), intent(in) :: endog(:)         !! observed stationary, finite time series (nobs)
        integer, intent(in), optional :: ma_order !! largest MA order, 0 <= ma_order < nobs; default 0
        logical, intent(in), optional :: demean  !! remove sample mean before acovf; default true
        type(innovations_estimation_results) :: fit
        type(innovations_results) :: weights
        real(dp), allocatable :: centered(:)
        integer :: n, q, lag, order
        real(dp) :: sample_mean
        logical :: remove_mean

        n = size(endog)
        q = 0
        if (present(ma_order)) q = ma_order
        fit%nobs = n
        fit%ma_order = q
        if (n < 2) then
            fit%status = 1
            fit%message = 'At least two observations are required'
            return
        end if
        if (q < 0 .or. q >= n) then
            fit%status = 2
            fit%message = 'ma_order must lie between zero and nobs-1'
            return
        end if
        if (.not.all(ieee_is_finite(endog))) then
            fit%status = 1
            fit%message = 'All observations must be finite'
            return
        end if
        remove_mean = .true.
        if (present(demean)) remove_mean = demean
        sample_mean = sum(endog)/real(n,dp)
        if (remove_mean) fit%mean = sample_mean

        ! Calling Python acovf(endog, fft=True) always centers internally,
        ! whether or not an initial demeaning was performed by innovations().
        centered = endog-sample_mean
        allocate(fit%acov(q+1))
        do lag = 0,q
            fit%acov(lag+1) = dot_product(centered(1:n-lag), centered(lag+1:n))/real(n,dp)
        end do
        if (.not.all(ieee_is_finite(fit%acov)) .or. fit%acov(1) <= 0.0_dp) then
            fit%status = 1
            fit%message = 'Nonpositive or nonfinite sample variance'
            return
        end if

        weights = innovations_algo(fit%acov, nobs=q+1, rtol=0.0_dp)
        if (weights%status /= 0) then
            fit%status = 3
            fit%message = weights%message
            return
        end if
        allocate(fit%ma(q+1,q),fit%sigma2(q+1))
        fit%ma = 0.0_dp
        fit%sigma2 = weights%sigma2
        do order = 1,q
            ! Leading entries are coefficients for increasing lag order.
            fit%ma(order+1,1:order) = weights%theta(order+1,1:order)
        end do
        fit%status = 0
        fit%message = 'ok'
    end function innovations

    function innovations_ma_fit(endog, ma_order, demean) result(fit)
        !! Descriptive alias for innovations(), with identical arguments.
        real(dp), intent(in) :: endog(:)          !! observed stationary time series (nobs)
        integer, intent(in), optional :: ma_order !! largest fitted moving average order
        logical, intent(in), optional :: demean   !! estimator-level demeaning (default true)
        type(innovations_estimation_results) :: fit

        fit = innovations(endog,ma_order,demean)
    end function innovations_ma_fit

    function innovations_coefficients(self, order) result(coeff)
        !! Return the MA coefficients for a requested order (zero-based).
        class(innovations_estimation_results), intent(in) :: self !! successful estimator results
        integer, intent(in) :: order                       !! MA order, 0 <= order <= ma_order
        real(dp), allocatable :: coeff(:)                 !! coefficients of length order, empty for MA(0)

        if (self%status /= 0 .or. order < 0 .or. order > self%ma_order) then
            allocate(coeff(0))
        else
            coeff = self%ma(order+1,1:order)
        end if
    end function innovations_coefficients
end module statsmodels_innovations_estimator
