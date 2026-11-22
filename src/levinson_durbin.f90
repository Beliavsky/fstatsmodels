! SPDX-License-Identifier: MIT
! Independent Fortran implementation of statsmodels.tsa.stattools.levinson_durbin.
! The complete Yule-Walker / Levinson-Durbin recursion, including intermediate
! AR coefficients, reflection coefficients (PACF), and innovation variances.
module statsmodels_levinson_durbin
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: levinson_durbin, levinson_durbin_result, levinson_durbin_results

    type :: levinson_durbin_results
        !! The five statsmodels return values plus validation metadata.
        real(dp) :: sigma_v = 0.0_dp             !! innovation variance for AR(nlags)
        real(dp), allocatable :: arcoefs(:)      !! AR(nlags) coefficients, indices 1:nlags
        real(dp), allocatable :: pacf(:)         !! reflection coefficients, indices 0:nlags
        real(dp), allocatable :: sigma(:)        !! intermediate variances, indices 0:nlags
        real(dp), allocatable :: phi(:,:)        !! AR coefficients phi(j,k), both indices 0:nlags
        integer :: nlags = 0                    !! highest autoregression order computed
        integer :: nobs = 0                     !! input series or autocovariance length
        logical :: isacov = .false.             !! input interpreted as autocovariances
        integer :: status = 1                   !! 0 success, 1 data, 2 lag order, 3 degenerate covariance
        character(len=160) :: message = 'Invalid input'
    end type levinson_durbin_results

contains

    function levinson_durbin(s, nlags, isacov) result(res)
        !! Return the complete Levinson-Durbin recursion of order nlags.
        !!
        !! With isacov=.false. (default), s is a time series. Its autocovariances
        !! are calculated after demeaning, dividing all lags by n (not n-lag),
        !! exactly as statsmodels acovf(adjusted=False, fft=False).
        !! With isacov=.true., s(1) is lag-zero covariance, s(2) lag one, etc.
        !!
        !! The phi and sigma arrays match statsmodels' full intermediate arrays:
        !! phi(0,:) and phi(:,0) are zero and sigma(0) is a zero placeholder for
        !! nlags > 0. pacf(0) is one. At nlags=0, unlike legacy Python, this
        !! implementation returns sigma_v=sigma(0)=lag-zero covariance.
        real(dp), intent(in) :: s(:)           !! time-ordered data or lag-0 onward covariance
        integer, intent(in), optional :: nlags !! maximum AR order (default 10, may be 0)
        logical, intent(in), optional :: isacov !! true if s holds autocovariances (default false)
        type(levinson_durbin_results) :: res
        real(dp), allocatable :: cov(:), centered(:)
        real(dp) :: gamma0, reflection, denom
        integer :: p, n, k, j, lag

        n = size(s)
        res%nobs = n
        if (present(isacov)) res%isacov = isacov
        p = 10
        if (present(nlags)) p = nlags
        if (p < 0) then
            res%status = 2
            res%message = 'nlags must be nonnegative'
            return
        end if
        if (res%isacov) then
            if (n <= p) then
                res%status = 2
                res%message = 'At least nlags+1 autocovariances are required'
                return
            end if
        else
            if (n < 2) then
                res%message = 'At least two time-series observations are required'
                return
            end if
            if (p >= n) then
                res%status = 2
                res%message = 'nlags must be smaller than the sample size'
                return
            end if
        end if
        if (.not.all(ieee_is_finite(s))) then
            res%message = 'Input values must be finite'
            return
        end if
        allocate(cov(0:p))
        if (res%isacov) then
            cov = s(1:p+1)
        else
            centered = s - sum(s)/real(n,dp)
            if (.not.all(ieee_is_finite(centered))) then
                res%message = 'Centered series contains nonfinite values'
                return
            end if
            do lag = 0, p
                cov(lag) = dot_product(centered(1:n-lag), centered(1+lag:n))/real(n,dp)
            end do
        end if
        if (.not.all(ieee_is_finite(cov))) then
            res%message = 'Autocovariance calculation was nonfinite'
            return
        end if
        gamma0 = cov(0)
        if (gamma0 <= 0.0_dp) then
            res%status = 3
            res%message = 'Lag-zero covariance must be strictly positive'
            return
        end if
        res%nlags = p
        allocate(res%arcoefs(p),res%pacf(0:p),res%sigma(0:p),res%phi(0:p,0:p))
        res%arcoefs = 0.0_dp
        res%pacf = ieee_value(0.0_dp,ieee_quiet_nan)
        res%sigma = 0.0_dp
        res%phi = 0.0_dp
        res%pacf(0) = 1.0_dp
        if (p == 0) then
            res%sigma(0) = gamma0
            res%sigma_v = gamma0
            res%status = 0
            res%message = 'ok'
            return
        end if
        res%phi(1,1) = cov(1)/gamma0
        res%sigma(1) = gamma0 - res%phi(1,1)*cov(1)
        res%pacf(1) = res%phi(1,1)
        if (.not.ieee_is_finite(res%sigma(1)) .or. res%sigma(1) <= 0.0_dp) then
            res%status = 3
            res%message = 'Singular or nonpositive first innovation variance'
            return
        end if
        do k = 2, p
            denom = res%sigma(k-1)
            reflection = cov(k) - dot_product(res%phi(1:k-1,k-1),cov(k-1:1:-1))
            reflection = reflection/denom
            if (.not.ieee_is_finite(reflection)) then
                res%status = 3
                res%message = 'Nonfinite reflection coefficient'
                return
            end if
            res%phi(k,k) = reflection
            do j = 1, k-1
                res%phi(j,k) = res%phi(j,k-1) - reflection*res%phi(k-j,k-1)
            end do
            res%sigma(k) = denom*(1.0_dp-reflection**2)
            res%pacf(k) = reflection
            if (.not.ieee_is_finite(res%sigma(k)) .or. res%sigma(k) <= 0.0_dp) then
                res%status = 3
                res%message = 'Singular or nonpositive innovation variance'
                return
            end if
        end do
        res%arcoefs = res%phi(1:p,p)
        res%sigma_v = res%sigma(p)
        if (.not.all(ieee_is_finite(res%arcoefs)) .or. &
            .not.all(ieee_is_finite(res%pacf)) .or. &
            .not.all(ieee_is_finite(res%sigma))) then
            res%status = 3
            res%message = 'Nonfinite autoregressive recursion output'
            return
        end if
        res%status = 0
        res%message = 'ok'
    end function levinson_durbin

    function levinson_durbin_result(s, nlags, isacov) result(res)
        !! Named result-style interface, consistent with other Fortran modules.
        real(dp), intent(in) :: s(:)            !! time series or autocovariance sequence
        integer, intent(in), optional :: nlags  !! requested highest lag; default 10
        logical, intent(in), optional :: isacov !! whether s contains autocovariances
        type(levinson_durbin_results) :: res

        res = levinson_durbin(s,nlags,isacov)
    end function levinson_durbin_result

end module statsmodels_levinson_durbin
