! SPDX-License-Identifier: MIT
! BDS (Broock-Dechert-Scheinkman) test of i.i.d. time-series observations.
! Matches the correlation-integral and asymptotic-variance definitions
! used in statsmodels.tsa._bds (Python statsmodels 0.14.6).
module statsmodels_bds
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: bds_results, bds, bds_test, bds_values

    type :: bds_results
        !! BDS statistics, probabilities and intermediate quantities for m=2:max_dim.
        integer :: status = 1                     !! 0=success, 1=invalid input, 2=undefined variance
        character(len=160) :: message = 'Not computed' !! outcome or diagnostic
        integer :: nobs = 0                      !! number of input time-series observations
        integer :: max_dim = 0                   !! largest embedding dimension evaluated
        real(dp) :: epsilon = 0.0_dp             !! distance threshold used
        real(dp) :: k = 0.0_dp                   !! triple-probability estimate
        real(dp), allocatable :: statistic(:)     !! BDS Z-statistic at m=2:max_dim
        real(dp), allocatable :: pvalue(:)        !! two-sided asymptotic normal p-values
        real(dp), allocatable :: correlation_sum(:) !! C_m(epsilon) for m=1:max_dim
        real(dp), allocatable :: truncated_correlation(:) !! C_1 on tail for m=2:max_dim
        real(dp), allocatable :: variance(:)      !! asymptotic BDS effect variances
        real(dp), allocatable :: effect(:)        !! C_m - C_1(tail)**m
    end type bds_results

contains

    function bds(x, max_dim, epsilon, distance) result(fit)
        !! Test the i.i.d. null using the BDS nonlinear dependence statistic.
        real(dp), intent(in) :: x(:)               !! length n finite observed series
        integer, intent(in), optional :: max_dim   !! largest embedding, 2 <= m < n (default 2)
        real(dp), intent(in), optional :: epsilon  !! explicit positive distance threshold
        real(dp), intent(in), optional :: distance !! multiple of sample standard deviation (default 1.5)
        type(bds_results) :: fit                   !! statistics and diagnostic result
        integer :: n, md, lag, i, j, run, upto, m, kidx
        integer(int64), allocatable :: degree(:), right_count(:), difference(:), pair_count(:)
        integer(int64) :: running, n_pairs
        real(dp) :: eps, scale, mean_x, sigma2, c, kmoment, tmp, v, denominator

        n = size(x)
        md = 2
        if (present(max_dim)) md = max_dim
        fit%nobs = n
        fit%max_dim = md
        fit%message = 'max_dim must satisfy 2 <= max_dim < size(x)'
        if (md < 2 .or. md >= n) return
        fit%message = 'x must contain only finite real values'
        if (.not. all(ieee_is_finite(x))) return
        scale = 1.5_dp
        if (present(distance)) scale = distance
        fit%message = 'distance must be finite and strictly positive'
        if (.not. ieee_is_finite(scale)) return
        if (scale <= 0.0_dp) return

        if (present(epsilon)) then
            eps = epsilon
        else
            mean_x = sum(x) / real(n, dp)
            sigma2 = sum((x - mean_x)**2) / real(n - 1, dp)
            eps = scale * sqrt(sigma2)
        end if
        fit%message = 'epsilon must be finite and strictly positive; constant data cannot use automatic epsilon'
        if (.not. ieee_is_finite(eps)) return
        if (eps <= 0.0_dp) return
        fit%epsilon = eps
        allocate(fit%statistic(md - 1), fit%pvalue(md - 1), fit%correlation_sum(md), &
            fit%truncated_correlation(md - 1), fit%variance(md - 1), fit%effect(md - 1))
        fit%statistic = 0.0_dp
        fit%pvalue = 0.0_dp
        fit%correlation_sum = 0.0_dp
        fit%truncated_correlation = 0.0_dp
        fit%variance = 0.0_dp
        fit%effect = 0.0_dp
        allocate(degree(n), right_count(n), difference(md + 1), pair_count(md))
        degree = 1_int64                ! include the diagonal i == j, as in statsmodels
        right_count = 0_int64          ! number of close pairs with larger index
        difference = 0_int64

        ! Iterate over each upper diagonal of the implicit pairwise indicator
        ! matrix. A run of r close pairs ending at time i contributes a pair
        ! to every embedding dimension 1:min(r,max_dim). Range differences
        ! accumulate all C_m numerators in O(n**2) time and O(n+max_dim)
        ! memory, without allocating the n-by-n indicator matrix.
        do lag = 1, n - 1
            run = 0
            do i = 1, n - lag
                j = i + lag
                if (abs(x(i) - x(j)) < eps) then
                    degree(i) = degree(i) + 1_int64
                    degree(j) = degree(j) + 1_int64
                    right_count(i) = right_count(i) + 1_int64
                    run = run + 1
                    upto = min(md, run)
                    difference(1) = difference(1) + 1_int64
                    difference(upto + 1) = difference(upto + 1) - 1_int64
                else
                    run = 0
                end if
            end do
        end do

        running = 0_int64
        do m = 1, md
            running = running + difference(m)
            pair_count(m) = running
            n_pairs = int(n - m + 1, int64) * int(n - m, int64) / 2_int64
            fit%correlation_sum(m) = real(pair_count(m), dp) / real(n_pairs, dp)
        end do

        ! Number of admissible (i,j) pairs when the first m-1 observations
        ! have been omitted, as required by the statsmodels implementation.
        running = sum(right_count)
        do m = 2, md
            running = running - right_count(m - 1)
            n_pairs = int(n - m + 1, int64) * int(n - m, int64) / 2_int64
            fit%truncated_correlation(m - 1) = real(running, dp) / real(n_pairs, dp)
        end do

        ! Statsmodels _var uses indicator row sums INCLUDING the diagonal.
        ! Convert to real before squaring to avoid integer overflow.
        kmoment = (sum(real(degree, dp)**2) - 3.0_dp * real(sum(degree), dp) + 2.0_dp * real(n, dp)) &
            / (real(n, dp) * real(n - 1, dp) * real(n - 2, dp))
        fit%k = kmoment
        c = fit%correlation_sum(1)
        fit%status = 2
        fit%message = 'BDS asymptotic variance is zero, negative, or non-finite'
        do m = 2, md
            tmp = 0.0_dp
            do kidx = 1, m - 1
                tmp = tmp + kmoment**(m - kidx) * c**(2*kidx)
            end do
            v = 4.0_dp * (kmoment**m + 2.0_dp*tmp + real((m - 1)**2, dp)*c**(2*m) &
                - real(m*m, dp)*kmoment*c**(2*m - 2))
            fit%variance(m - 1) = v
            if (.not. ieee_is_finite(v)) return
            if (v <= 0.0_dp) return
            fit%effect(m - 1) = fit%correlation_sum(m) - fit%truncated_correlation(m - 1)**m
            denominator = sqrt(v)
            fit%statistic(m - 1) = sqrt(real(n - m + 1, dp)) * fit%effect(m - 1) / denominator
            fit%pvalue(m - 1) = erfc(abs(fit%statistic(m - 1))/sqrt(2.0_dp))
        end do
        fit%status = 0
        fit%message = 'OK'
    end function bds

    function bds_test(x, max_dim, epsilon, distance) result(fit)
        !! Descriptive alias of bds.
        real(dp), intent(in) :: x(:)               !! input observations
        integer, intent(in), optional :: max_dim   !! maximum embedding dimension (default 2)
        real(dp), intent(in), optional :: epsilon  !! explicit positive threshold
        real(dp), intent(in), optional :: distance !! default 1.5 standard deviations
        type(bds_results) :: fit                   !! BDS result
        fit = bds(x, max_dim, epsilon, distance)
    end function bds_test

    subroutine bds_values(x, statistics, pvalues, max_dim, epsilon, distance, status)
        !! Convenience interface returning the statistic and probability arrays.
        real(dp), intent(in) :: x(:)                   !! input time-series observations
        real(dp), allocatable, intent(out) :: statistics(:) !! statistics for m=2:max_dim
        real(dp), allocatable, intent(out) :: pvalues(:)   !! two-sided p-values
        integer, intent(in), optional :: max_dim        !! maximum embedding dimension (default 2)
        real(dp), intent(in), optional :: epsilon       !! explicit positive threshold
        real(dp), intent(in), optional :: distance      !! default 1.5 standard deviations
        integer, intent(out), optional :: status        !! 0 indicates success
        type(bds_results) :: fit
        fit = bds(x, max_dim, epsilon, distance)
        if (present(status)) status = fit%status
        if (allocated(fit%statistic)) then
            statistics = fit%statistic
            pvalues = fit%pvalue
        else
            allocate(statistics(0), pvalues(0))
        end if
    end subroutine bds_values

end module statsmodels_bds
