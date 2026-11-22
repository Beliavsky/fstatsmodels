! SPDX-License-Identifier: MIT
! Diebold-Mariano equal-predictive-accuracy test.
! Independent implementation of statsmodels 0.15.1 conventions, including
! Bartlett / uniform HAC kernels and Harvey-Leybourne-Newbold correction.
module statsmodels_diebold_mariano
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_student_t, only : t_cdf, t_sf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.4142135623730950488016887242097_dp
    public :: diebold_mariano_results, diebold_mariano_test, diebold_mariano_from_losses
    public :: diebold_mariano_from_diff

    type :: diebold_mariano_results
        !! Forecast-A minus forecast-B loss: positive means forecast B is better.
        real(dp) :: statistic = 0.0_dp                !! DM statistic, corrected if requested
        real(dp) :: raw_statistic = 0.0_dp            !! DM statistic without small-sample correction
        real(dp) :: pvalue = 0.0_dp                   !! normal or Student-t tail probability
        real(dp) :: mean_loss_diff = 0.0_dp           !! average of loss A minus loss B
        real(dp) :: long_run_variance = 0.0_dp        !! HAC variance of loss differential
        real(dp) :: variance_mean = 0.0_dp            !! HAC variance of its sample mean
        real(dp) :: harvey_adj_factor = 1.0_dp        !! 1 when correction is not requested
        real(dp) :: mean_loss_a = 0.0_dp              !! average loss under first forecast
        real(dp) :: mean_loss_b = 0.0_dp              !! average loss under second forecast
        integer :: nobs = 0                          !! number of forecast pairs
        integer :: lags = 0                          !! number of autocovariance lags
        integer :: horizon = 1                       !! forecast horizon (positive)
        integer :: status = 1                        !! 0=success, 1=invalid input, 2=undefined variance
        character(len=12) :: criterion = ''           !! mse/mad/mae/mape/poly/custom
        character(len=12) :: kernel = 'bartlett'      !! bartlett or uniform
        character(len=12) :: alternative = 'two-sided'!! two-sided, larger, smaller
        character(len=160) :: message = 'Not evaluated' !! diagnostic message
    end type diebold_mariano_results

contains

    function diebold_mariano_test(y, forecast_a, forecast_b, lags, criterion, power, &
        harvey_adj, horizon, alternative, kernel) result(fit)
        !! Compare mean prediction losses of two forecasts, with a HAC covariance.
        !! 'larger': mean loss(A) > mean loss(B); 'smaller': opposite.
        real(dp), intent(in) :: y(:)                       !! observed outcomes, length T
        real(dp), intent(in) :: forecast_a(:)              !! first forecast, length T
        real(dp), intent(in) :: forecast_b(:)              !! second forecast, length T
        integer, intent(in), optional :: lags             !! HAC lag order, default depends on kernel and horizon
        character(len=*), intent(in), optional :: criterion !! mse, mad, mae, mape, poly
        real(dp), intent(in), optional :: power           !! exponent for criterion='poly', default 2
        logical, intent(in), optional :: harvey_adj       !! use HLN small-sample correction (default false)
        integer, intent(in), optional :: horizon          !! forecast horizon (default 1)
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        character(len=*), intent(in), optional :: kernel  !! bartlett (default) or uniform
        type(diebold_mariano_results) :: fit
        real(dp), allocatable :: a(:), b(:)
        character(len=:), allocatable :: mode
        real(dp) :: exponent
        integer :: n

        n = size(y)
        fit%nobs = n
        fit%message = 'Observed and forecast series must have equal size'
        if (size(forecast_a) /= n .or. size(forecast_b) /= n) return
        fit%message = 'Observed series and forecasts must be finite'
        if (.not. all(ieee_is_finite(y))) return
        if (.not. all(ieee_is_finite(forecast_a))) return
        if (.not. all(ieee_is_finite(forecast_b))) return
        mode = 'mse'
        if (present(criterion)) mode = trim(adjustl(criterion))
        fit%message = 'criterion must be mse, mad, mae, mape or poly'
        select case (mode)
        case ('mse', 'mad', 'mae', 'mape', 'poly')
        case default
            return
        end select
        exponent = 2.0_dp
        if (present(power)) exponent = power
        fit%message = 'power must be finite'
        if (.not. ieee_is_finite(exponent)) return
        allocate(a(n), b(n))
        select case (mode)
        case ('mse')
            a = (y - forecast_a)**2
            b = (y - forecast_b)**2
        case ('mad', 'mae')
            a = abs(y - forecast_a)
            b = abs(y - forecast_b)
        case ('mape')
            fit%message = 'MAPE is undefined if an observation is zero'
            if (any(y == 0.0_dp)) return
            a = abs((y - forecast_a) / y)
            b = abs((y - forecast_b) / y)
        case ('poly')
            a = abs(y - forecast_a)**exponent
            b = abs(y - forecast_b)**exponent
        end select
        fit%message = 'Forecast losses must be finite'
        if (.not. all(ieee_is_finite(a))) return
        if (.not. all(ieee_is_finite(b))) return
        fit = diebold_mariano_from_diff(a - b, lags, harvey_adj, horizon, alternative, kernel)
        fit%criterion = mode
        if (fit%status == 0) then
            fit%mean_loss_a = sum(a) / real(n, dp)
            fit%mean_loss_b = sum(b) / real(n, dp)
        end if
    end function diebold_mariano_test

    function diebold_mariano_from_losses(loss_a, loss_b, lags, harvey_adj, horizon, &
        alternative, kernel) result(fit)
        !! Caller-supplied per-observation losses (custom criteria).
        real(dp), intent(in) :: loss_a(:)                 !! first model losses, length T
        real(dp), intent(in) :: loss_b(:)                 !! second model losses, length T
        integer, intent(in), optional :: lags            !! HAC lag order
        logical, intent(in), optional :: harvey_adj      !! Harvey adjustment
        integer, intent(in), optional :: horizon         !! forecast horizon
        character(len=*), intent(in), optional :: alternative !! comparison direction
        character(len=*), intent(in), optional :: kernel !! HAC kernel
        type(diebold_mariano_results) :: fit
        integer :: n
        n = size(loss_a)
        fit%nobs = n
        fit%message = 'Loss arrays must have equal length'
        if (size(loss_b) /= n) return
        fit%message = 'Loss arrays must contain only finite values'
        if (.not. all(ieee_is_finite(loss_a))) return
        if (.not. all(ieee_is_finite(loss_b))) return
        fit = diebold_mariano_from_diff(loss_a - loss_b, lags, harvey_adj, horizon, alternative, kernel)
        if (fit%status == 0) then
            fit%mean_loss_a = sum(loss_a) / real(n, dp)
            fit%mean_loss_b = sum(loss_b) / real(n, dp)
        end if
    end function diebold_mariano_from_losses

    function diebold_mariano_from_diff(diff, lags, harvey_adj, horizon, &
        alternative, kernel) result(fit)
        !! Test whether the sample mean of a loss-differential time series is zero.
        !! Matches statsmodels 0.15.1 OLS HAC estimator with use_correction=False.
        real(dp), intent(in) :: diff(:)                  !! loss A minus loss B per observation
        integer, intent(in), optional :: lags           !! HAC lag order, default based on h and kernel
        logical, intent(in), optional :: harvey_adj     !! apply small-sample correction
        integer, intent(in), optional :: horizon        !! forecast horizon, default 1
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        character(len=*), intent(in), optional :: kernel !! bartlett/uniform
        type(diebold_mariano_results) :: fit
        integer :: n, h, lag_count, j
        logical :: adjusted
        real(dp) :: average, gamma, long_run_var, weight, factor, test_stat
        character(len=:), allocatable :: name, alt

        n = size(diff)
        fit%nobs = n
        fit%criterion = 'custom'
        fit%message = 'At least two observations are required'
        if (n < 2) return
        fit%message = 'Loss differential must be finite'
        if (.not. all(ieee_is_finite(diff))) return
        h = 1
        if (present(horizon)) h = horizon
        fit%horizon = h
        fit%message = 'Forecast horizon must be positive'
        if (h < 1) return
        adjusted = .false.
        if (present(harvey_adj)) adjusted = harvey_adj
        name = 'bartlett'
        if (present(kernel)) name = trim(adjustl(kernel))
        fit%message = 'HAC kernel must be bartlett or uniform'
        if (name /= 'bartlett' .and. name /= 'uniform') return
        fit%kernel = name
        alt = 'two-sided'
        if (present(alternative)) alt = trim(adjustl(alternative))
        fit%message = 'Alternative must be two-sided, larger or smaller'
        if (alt /= 'two-sided' .and. alt /= 'larger' .and. alt /= 'smaller') return
        fit%alternative = alt
        fit%message = 'Forecast horizon must be less than nobs when using auto lags or Harvey adjustment'
        if (h >= n .and. (adjusted .or. .not. present(lags))) return

        if (present(lags)) then
            lag_count = lags
        else if (name == 'uniform') then
            lag_count = h - 1
        else
            lag_count = max(h - 1, ceiling(real(n, dp)**(1.0_dp / 3.0_dp)))
        end if
        fit%lags = lag_count
        fit%message = 'HAC lag count must be nonnegative and smaller than nobs'
        if (lag_count < 0 .or. lag_count >= n) return
        fit%message = 'For uniform HAC the lag count must be smaller than nobs-1'
        if (name == 'uniform' .and. lag_count >= n - 1) return

        fit%message = 'Constant loss differential: variance and test are undefined'
        if (maxval(diff) - minval(diff) <= sqrt(epsilon(1.0_dp)) * maxval(abs(diff))) return

        average = sum(diff) / real(n, dp)
        fit%message = 'Mean loss differential is nonfinite'
        if (.not. ieee_is_finite(average)) return
        long_run_var = sum((diff - average)**2) / real(n, dp)
        do j = 1, lag_count
            gamma = dot_product(diff(1:n-j) - average, diff(j+1:n) - average) / real(n, dp)
            if (name == 'bartlett') then
                weight = 1.0_dp - real(j, dp) / real(lag_count + 1, dp)
            else
                weight = 1.0_dp
            end if
            long_run_var = long_run_var + 2.0_dp * weight * gamma
        end do
        fit%long_run_variance = long_run_var
        fit%message = 'Nonpositive or nonfinite HAC long-run variance'
        fit%status = 2
        if (.not. ieee_is_finite(long_run_var)) return
        if (long_run_var <= 0.0_dp) return
        fit%variance_mean = long_run_var / real(n, dp)
        test_stat = average / sqrt(fit%variance_mean)
        fit%raw_statistic = test_stat
        factor = 1.0_dp
        if (adjusted) then
            factor = sqrt((real(n + 1 - 2*h, dp) + &
                real(h, dp) * real(h - 1, dp) / real(n, dp)) / real(n, dp))
            test_stat = factor * test_stat
        end if
        fit%message = 'Nonfinite test statistic'
        if (.not. ieee_is_finite(test_stat)) return
        fit%harvey_adj_factor = factor
        fit%statistic = test_stat
        fit%mean_loss_diff = average
        if (adjusted) then
            select case (alt)
            case ('two-sided')
                fit%pvalue = 2.0_dp * t_sf(abs(test_stat), real(n - 1, dp))
            case ('larger')
                fit%pvalue = t_sf(test_stat, real(n - 1, dp))
            case ('smaller')
                fit%pvalue = t_cdf(test_stat, real(n - 1, dp))
            end select
        else
            select case (alt)
            case ('two-sided')
                fit%pvalue = erfc(abs(test_stat) / sqrt_two)
            case ('larger')
                fit%pvalue = 0.5_dp * erfc(test_stat / sqrt_two)
            case ('smaller')
                fit%pvalue = 0.5_dp * erfc(-test_stat / sqrt_two)
            end select
        end if
        if (.not. ieee_is_finite(fit%pvalue)) return
        fit%pvalue = max(0.0_dp, min(1.0_dp, fit%pvalue))
        fit%status = 0
        fit%message = 'OK'
    end function diebold_mariano_from_diff
end module statsmodels_diebold_mariano
