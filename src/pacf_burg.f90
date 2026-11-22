! SPDX-License-Identifier: MIT
! Burg partial autocorrelations and innovation variances, corresponding to
! statsmodels.tsa.stattools.pacf_burg. This is an independent Fortran port.
module statsmodels_pacf_burg
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: pacf_burg, pacf_burg_result, pacf_burg_results

    type :: pacf_burg_results
        !! Burg PACF and residual variance for AR orders zero through nlags.
        real(dp), allocatable :: pacf(:)         !! partial autocorrelations, indices 0:nlags
        real(dp), allocatable :: sigma2(:)       !! innovation variances, indices 0:nlags
        integer :: nlags = 0                    !! maximum included lag, not the array length
        integer :: nobs = 0                     !! length of the input data
        logical :: demean = .true.              !! whether input was centered
        integer :: status = 1                   !! 0 OK; 1 invalid data; 2 lags; 3 undefined recursion
        character(len=160) :: message = 'Invalid input'
    end type pacf_burg_results

contains

    function pacf_burg(x, nlags, demean, sigma2, status) result(pacf)
        !! Burg PACF array with optional innovation variance and diagnostic status.
        real(dp), intent(in) :: x(:)                !! time-ordered observations, n >= 2
        integer, intent(in), optional :: nlags      !! maximum lag, default min(int(10*log10(n)),n-1)
        logical, intent(in), optional :: demean    !! subtract full sample mean (default true)
        real(dp), allocatable, intent(out), optional :: sigma2(:) !! innovation variances, 0:nlags
        integer, intent(out), optional :: status   !! 0 success; 1 data; 2 lags; 3 degeneracy
        real(dp), allocatable :: pacf(:)           !! partial autocorrelations, 0:nlags
        type(pacf_burg_results) :: res

        res = pacf_burg_result(x, nlags, demean)
        pacf = res%pacf
        if (present(sigma2)) sigma2 = res%sigma2
        if (present(status)) status = res%status
    end function pacf_burg

    function pacf_burg_result(x, nlags, demean) result(res)
        !! Compute Burg's recursive reflection coefficients, matching statsmodels.
        real(dp), intent(in) :: x(:)               !! time-ordered observations, n >= 2
        integer, intent(in), optional :: nlags     !! highest lag; zero/negative maps to one (Python)
        logical, intent(in), optional :: demean   !! subtract mean (default true)
        type(pacf_burg_results) :: res
        real(dp), allocatable :: u(:), v(:), last_u(:), last_v(:), d(:), centered(:)
        real(dp) :: nan, numerator
        integer :: n, p, i

        n = size(x)
        res%nobs = n
        if (present(demean)) res%demean = demean
        allocate(res%pacf(0), res%sigma2(0))
        if (n < 2) then
            res%message = 'At least two observations are required'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'Observations must be finite'
            return
        end if
        p = min(int(10.0_dp*log10(real(n,dp))),n-1)
        if (present(nlags)) p = nlags
        p = max(p,1)  ! statsmodels sets p = max(p, 1)
        if (p > n-1) then
            res%status = 2
            res%message = 'nlags cannot exceed nobs - 1'
            return
        end if
        res%nlags = p
        deallocate(res%pacf, res%sigma2)
        allocate(res%pacf(0:p), res%sigma2(0:p), d(0:p))
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        res%pacf = nan
        res%sigma2 = nan
        res%pacf(0) = 1.0_dp
        centered = x
        if (res%demean) centered = x - sum(x)/real(n,dp)
        if (.not.all(ieee_is_finite(centered))) then
            res%message = 'Centered observations must be finite'
            return
        end if
        allocate(u(n), v(n), last_u(n), last_v(n))
        u = centered(n:1:-1)
        v = u
        d(0) = 2.0_dp*dot_product(centered,centered)
        res%sigma2(0) = d(0)/(2.0_dp*real(n,dp))
        d(1) = dot_product(u(1:n-1),u(1:n-1)) + dot_product(v(2:n),v(2:n))
        if (d(1) <= 0.0_dp .or. .not.ieee_is_finite(d(1))) then
            res%status = 3
            res%message = 'Burg denominator is zero or nonfinite at lag 1'
            return
        end if
        res%pacf(1) = 2.0_dp*dot_product(v(2:n),u(1:n-1))/d(1)
        res%sigma2(1) = (1.0_dp-res%pacf(1)**2)*d(1)/(2.0_dp*real(n-1,dp))
        do i=1,p-1
            last_u = u
            last_v = v
            u(2:n) = last_u(1:n-1) - res%pacf(i)*last_v(2:n)
            v(2:n) = last_v(2:n) - res%pacf(i)*last_u(1:n-1)
            d(i+1) = (1.0_dp-res%pacf(i)**2)*d(i)-v(i+1)**2-u(n)**2
            if (d(i+1) <= 0.0_dp .or. .not.ieee_is_finite(d(i+1))) then
                res%status = 3
                res%message = 'Burg denominator is zero or nonfinite at higher lag'
                return
            end if
            numerator = dot_product(v(i+2:n),u(i+1:n-1))
            res%pacf(i+1) = 2.0_dp*numerator/d(i+1)
            res%sigma2(i+1) = (1.0_dp-res%pacf(i+1)**2)*d(i+1) &
                / (2.0_dp*real(n-i-1,dp))
        end do
        res%status = 0
        res%message = 'ok'
        if (.not.all(ieee_is_finite(res%pacf)) .or. .not.all(ieee_is_finite(res%sigma2))) then
            res%status = 3
            res%message = 'Burg calculation generated nonfinite values'
        end if
    end function pacf_burg_result

end module statsmodels_pacf_burg
