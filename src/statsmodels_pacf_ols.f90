! SPDX-License-Identifier: MIT
! Independent Fortran implementation of statsmodels.tsa.stattools.pacf_ols.
! Each partial autocorrelation is the last least-squares AR coefficient.
module statsmodels_pacf_ols
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : svd_lstsq
    implicit none
    private
    integer, parameter :: dp = real64
    public :: pacf_ols, pacf_ols_result, pacf_ols_results

    type :: pacf_ols_results
        !! Lag zero through nlags, with an explicit failure status.
        real(dp), allocatable :: pacf(:)         !! index 0:nlags, lag-zero value is 1
        integer :: nlags = 0                    !! largest requested lag
        integer :: nobs = 0                     !! observations in input series
        logical :: efficient = .true.           !! lag-specific sample and intercept
        logical :: adjusted = .false.           !! multiply lag k by n/(n-k)
        integer :: status = 1                   !! 0 OK, 1 data, 2 lags, 3 numerical failure
        character(len=160) :: message = 'Invalid input'
    end type pacf_ols_results

contains

    function pacf_ols(x, nlags, efficient, adjusted, status) result(pacf)
        !! Least-squares partial autocorrelations, lag 0 through nlags.
        real(dp), intent(in) :: x(:)                 !! finite, time-ordered observations
        integer, intent(in), optional :: nlags       !! 0..n/2; default max(1,min(int(10log10(n)),n/2))
        logical, intent(in), optional :: efficient   !! use each lag's full sample and intercept (default true)
        logical, intent(in), optional :: adjusted    !! scale lag k by n/(n-k) (default false)
        integer, intent(out), optional :: status     !! 0 OK, 1 data, 2 lags, 3 numerical failure
        real(dp), allocatable :: pacf(:)             !! lag-indexed values (assignment may reset lower bound)
        type(pacf_ols_results) :: res

        res = pacf_ols_result(x, nlags, efficient, adjusted)
        pacf = res%pacf
        if (present(status)) status = res%status
    end function pacf_ols

    function pacf_ols_result(x, nlags, efficient, adjusted) result(res)
        !! Compute the last coefficient of AR(k) least-squares fits for each k.
        !! Efficient=True uses observations k+1:n and an intercept for AR(k).
        !! Efficient=False centers x and uses observations p+1:n without an intercept.
        real(dp), intent(in) :: x(:)                 !! finite, time-ordered observations
        integer, intent(in), optional :: nlags       !! maximum lag p, 0 <= p <= n/2
        logical, intent(in), optional :: efficient   !! lag-dependent sample with intercept (default true)
        logical, intent(in), optional :: adjusted    !! multiply by n/(n-k) (default false)
        type(pacf_ols_results) :: res
        real(dp), allocatable :: centered(:), design(:,:), response(:,:), coefficients(:,:)
        real(dp) :: nan
        integer :: n, p, k, j, row, nrows, ncols, first, status_svd

        n = size(x)
        res%nobs = n
        if (present(efficient)) res%efficient = efficient
        if (present(adjusted)) res%adjusted = adjusted
        allocate(res%pacf(0))
        if (n < 2) then
            res%message = 'At least two observations are required'
            return
        end if
        if (.not.all(ieee_is_finite(x))) then
            res%message = 'Observations must be finite'
            return
        end if
        p = max(1, min(int(10.0_dp * log10(real(n,dp))), n/2))
        if (present(nlags)) p = nlags
        if (p < 0 .or. p > n/2) then
            res%status = 2
            res%message = 'nlags must be between zero and nobs/2'
            return
        end if
        res%nlags = p
        deallocate(res%pacf)
        allocate(res%pacf(0:p))
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        res%pacf = nan
        res%pacf(0) = 1.0_dp
        if (p == 0) then
            res%status = 0
            res%message = 'ok'
            return
        end if
        if (.not.res%efficient) then
            centered = x - sum(x)/real(n,dp)
            if (.not.all(ieee_is_finite(centered))) then
                res%message = 'Centered observations must be finite'
                return
            end if
        end if
        do k = 1, p
            if (res%efficient) then
                first = k+1
                ncols = k+1  ! constant plus k lagged values
            else
                first = p+1
                ncols = k  ! globally demeaned series, no constant
            end if
            nrows = n-first+1
            allocate(design(nrows,ncols),response(nrows,1),coefficients(ncols,1))
            do row = 1, nrows
                if (res%efficient) then
                    design(row,1) = 1.0_dp
                    do j = 1, k
                        design(row,j+1) = x(first+row-1-j)
                    end do
                    response(row,1) = x(first+row-1)
                else
                    do j = 1, k
                        design(row,j) = centered(first+row-1-j)
                    end do
                    response(row,1) = centered(first+row-1)
                end if
            end do
            ! This minimum-norm SVD solve also supports the underdetermined n=2 case.
            ! The default relative singular-value cutoff matches numpy.linalg.lstsq.
            call svd_lstsq(design, response, coefficients, status_svd)
            if (status_svd /= linalg_status_success) then
                res%status = 3
                res%message = 'Least-squares SVD failed to converge'
                return
            end if
            res%pacf(k) = coefficients(ncols,1)
            if (res%adjusted) res%pacf(k) = res%pacf(k) * real(n,dp)/real(n-k,dp)
            deallocate(design,response,coefficients)
        end do
        if (.not.all(ieee_is_finite(res%pacf))) then
            res%status = 3
            res%message = 'Nonfinite OLS partial autocorrelation'
            return
        end if
        res%status = 0
        res%message = 'ok'
    end function pacf_ols_result

end module statsmodels_pacf_ols
