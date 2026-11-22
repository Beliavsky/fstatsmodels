! SPDX-License-Identifier: MIT
! Independent Fortran implementation of the finite-order innovations recursion
! used by statsmodels.tsa.stattools.innovations_algo / innovations_filter.
module statsmodels_innovations
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: innovations_algo, innovations_algo_values, innovations_filter
    public :: innovations_results

    type :: innovations_results
        !! Zero-mean linear prediction from a finite autocovariance sequence.
        real(dp), allocatable :: theta(:,:) !! coefficients (observation, lag), (nobs,q)
        real(dp), allocatable :: sigma2(:)  !! prediction-error variance, length nobs
        integer :: nobs = 0               !! number of predictions requested
        integer :: q = 0                  !! largest nonzero covariance lag
        integer :: converged_at = -1      !! 0-based index of final computed row, -1 if none
        integer :: status = 1            !! 0=success; 1=data; 2=arguments; 3=nonpositive variance
        character(len=160) :: message = 'Invalid input'
    end type innovations_results

contains

    function innovations_algo(acov, nobs, rtol) result(res)
        !! Return innovations coefficients and variances from autocovariances.
        !!
        !! Array convention: acov(1)=gamma(0); theta(i,j) multiplies the
        !! innovation at observation i-j in predicting observation i.
        !! The nobs-by-q theta layout matches Python statsmodels (not a
        !! triangular matrix of size nobs). Explicit trailing zero
        !! autocovariances do not increase q.
        real(dp), intent(in) :: acov(:)             !! covariance gamma(0), gamma(1), ..., gamma(m)
        integer, intent(in), optional :: nobs       !! number of output periods; default size(acov)
        real(dp), intent(in), optional :: rtol      !! convergence tolerance; default 0 (no early stop)
        type(innovations_results) :: res
        integer :: n, q, i, k, j, kstart, lastnonzero
        real(dp) :: relative_tolerance, sub, variance, g0

        n = size(acov)
        res%nobs = n
        if (present(nobs)) res%nobs = nobs
        relative_tolerance = 0.0_dp
        if (present(rtol)) relative_tolerance = rtol
        if (n < 1 .or. .not.all(ieee_is_finite(acov))) then
            res%message = 'At least one finite autocovariance is required'
            return
        end if
        if (res%nobs < 1 .or. .not.ieee_is_finite(relative_tolerance) .or. relative_tolerance < 0.0_dp) then
            res%status = 2
            res%message = 'nobs must be positive and rtol must be nonnegative and finite'
            return
        end if
        g0 = acov(1)
        if (g0 <= 0.0_dp) then
            res%status = 3
            res%message = 'Autocovariance at lag zero must be positive'
            return
        end if
        lastnonzero = 1
        do j = 2, n
            if (acov(j) /= 0.0_dp) lastnonzero = j
        end do
        q = lastnonzero-1
        res%q = q
        allocate(res%theta(res%nobs,q),res%sigma2(res%nobs))
        res%theta = 0.0_dp
        res%sigma2 = 0.0_dp
        res%sigma2(1) = g0
        res%converged_at = 0

        ! The integer indices i, k, j are zero-based like the mathematical
        ! recursion. Every Fortran array subscript adds one to row indices.
        do i = 1, res%nobs-1
            kstart = max(i-q,0)
            do k = kstart, i-1
                sub = 0.0_dp
                do j = kstart, k-1
                    sub = sub + res%theta(k+1,k-j)*res%theta(i+1,i-j)*res%sigma2(j+1)
                end do
                variance = res%sigma2(k+1)
                if (.not.ieee_is_finite(variance) .or. variance <= 0.0_dp) then
                    res%status = 3
                    res%message = 'Nonpositive variance in innovations recursion'
                    return
                end if
                res%theta(i+1,i-k) = (acov(i-k+1)-sub)/variance
            end do
            res%sigma2(i+1) = g0
            do j = kstart, i-1
                res%sigma2(i+1) = res%sigma2(i+1)-res%theta(i+1,i-j)**2*res%sigma2(j+1)
            end do
            if (.not.ieee_is_finite(res%sigma2(i+1)) .or. res%sigma2(i+1) <= 0.0_dp) then
                res%status = 3
                res%message = 'Nonpositive prediction variance in innovations recursion'
                return
            end if
            res%converged_at = i
            ! Python statsmodels checks ten-step convergence, then fills
            ! all subsequent rows with the last coefficient and variance.
            if (i >= 10) then
                if (res%sigma2(i-9)-res%sigma2(i+1) < g0*relative_tolerance) then
                    res%theta(i+2:res%nobs,:) = spread(res%theta(i+1,:),1,res%nobs-i-1)
                    res%sigma2(i+2:res%nobs) = res%sigma2(i+1)
                    exit
                end if
            end if
        end do
        if (.not.all(ieee_is_finite(res%theta)) .or. .not.all(ieee_is_finite(res%sigma2))) then
            res%status = 3
            res%message = 'Nonfinite result of innovations recursion'
            return
        end if
        res%status = 0
        res%message = 'ok'
    end function innovations_algo

    subroutine innovations_algo_values(acov, theta, sigma2, nobs, rtol, status)
        !! Convenient array-output version of innovations_algo.
        real(dp), intent(in) :: acov(:)                  !! autocovariances starting at lag zero
        real(dp), allocatable, intent(out) :: theta(:,:) !! (nobs,q) innovation coefficients
        real(dp), allocatable, intent(out) :: sigma2(:)  !! nobs prediction-error variances
        integer, intent(in), optional :: nobs           !! output length, default size(acov)
        real(dp), intent(in), optional :: rtol           !! early-convergence relative threshold
        integer, intent(out), optional :: status        !! zero success, nonzero failure
        type(innovations_results) :: res

        res = innovations_algo(acov,nobs,rtol)
        if (allocated(res%theta)) then
            theta = res%theta
            sigma2 = res%sigma2
        else
            allocate(theta(0,0),sigma2(0))
        end if
        if (present(status)) status = res%status
    end subroutine innovations_algo_values

    function innovations_filter(endog, theta, status) result(innovations)
        !! Filter a centered series using the time-varying innovation weights.
        !! The caller is responsible for demeaning endog, if appropriate.
        real(dp), intent(in) :: endog(:)         !! observed zero-mean series, nobs
        real(dp), intent(in) :: theta(:,:)       !! innovations weights, shape (nobs,q)
        integer, intent(out), optional :: status !! zero success; nonzero invalid inputs
        real(dp), allocatable :: innovations(:)  !! prediction errors, nobs
        integer :: n, q, i, j, ierr

        n = size(endog)
        q = size(theta,2)
        allocate(innovations(n))
        ierr = 1
        innovations = ieee_value(0.0_dp,ieee_quiet_nan)
        if (n > 0 .and. size(theta,1) == n) then
            if (all(ieee_is_finite(endog)) .and. all(ieee_is_finite(theta))) then
                innovations(1) = endog(1)
                ierr = 0
                do i = 2, n
                    innovations(i) = endog(i)
                    do j = 1, min(i-1,q)
                        innovations(i) = innovations(i)-theta(i,j)*innovations(i-j)
                    end do
                    if (.not.ieee_is_finite(innovations(i))) then
                        ierr = 2
                        exit
                    end if
                end do
            end if
        end if
        if (ierr /= 0) innovations = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = ierr
    end function innovations_filter

end module statsmodels_innovations
