! SPDX-License-Identifier: MIT
! Jonckheere-Terpstra ordered k-sample rank test.
! Independent Fortran implementation of the public statsmodels 0.15 method.
! Sorted tie-block algorithm and Kendall tau-b tie-adjusted asymptotic variance.
module statsmodels_jonckheere_terpstra
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.4142135623730950488016887242097_dp
    public :: jonckheere_terpstra, jonckheere_terpstra_samples
    public :: jonckheere_terpstra_results, ordered_sample

    type :: ordered_sample
        !! An individual sample. Its position in an array specifies its order.
        real(dp), allocatable :: values(:)  !! Finite values of one nonempty group
    end type ordered_sample

    type :: jonckheere_terpstra_results
        !! Tie-adjusted ordered-k-sample test and Kendall tau-b effect size.
        real(dp) :: statistic = 0.0_dp     !! Sum of pairwise U statistics; ties count one half
        real(dp) :: pvalue = 0.0_dp        !! Normal approximation under the selected alternative
        real(dp) :: zstat = 0.0_dp         !! (2*J - pairs_between) / sqrt(var_s)
        real(dp) :: mean_null = 0.0_dp    !! Half the number of between-group pairs
        real(dp) :: var_null = 0.0_dp     !! Null variance of J (var_s / 4)
        real(dp) :: concordant_minus_discordant = 0.0_dp !! 2*J - between-group pairs
        real(dp) :: tau = 0.0_dp           !! Kendall's tau-b (ordered labels against observations)
        integer :: nobs = 0              !! Number of observations across all groups
        integer :: n_groups = 0          !! Number of ordered samples
        integer, allocatable :: counts(:) !! Sample sizes in ascending label/order
        integer, allocatable :: labels(:) !! Original ascending integer group labels
        character(len=12) :: distribution = 'normal' !! Reference distribution
        character(len=12) :: alternative = 'larger'   !! larger, smaller, two-sided
        integer :: status = 1            !! 0=success, 1=invalid input, 2=undefined variance
        character(len=160) :: message = 'Not evaluated' !! Diagnostic text
    end type jonckheere_terpstra_results
contains
    function jonckheere_terpstra(values, groups, alternative) result(fit)
        !! Ordered k-sample test for independent samples in a flattened layout.
        !! Integer group labels are ordered ascending; use the samples interface
        !! for an arbitrary order unrelated to the numerical label values.
        real(dp), intent(in) :: values(:) !! Pooled finite observations, length n >= 2
        integer, intent(in) :: groups(:)  !! Ordered integer group labels, length n
        character(len=*), intent(in), optional :: alternative !! larger/smaller/two-sided; default larger
        type(jonckheere_terpstra_results) :: fit
        integer, allocatable :: sorted_groups(:), sample_ids(:), order(:)
        integer, allocatable :: prev_counts(:), block_counts(:)
        integer :: n, ng, i, g, start, stop, loc, lower_prev, lower_block
        real(dp) :: nreal, xtie, x0, x1, ytie, y0, y1, m, var_s, between, total_pairs, denom, tiesize
        character(len=:), allocatable :: alt

        n = size(values)
        fit%nobs = n
        fit%message = 'values and groups must have the same length of at least two'
        if (n < 2 .or. size(groups) /= n) return
        fit%message = 'all observations must be finite'
        if (.not. all(ieee_is_finite(values))) return
        alt = 'larger'
        if (present(alternative)) alt = trim(adjustl(alternative))
        fit%message = 'alternative must be two-sided, larger or smaller'
        if (alt /= 'two-sided' .and. alt /= 'larger' .and. alt /= 'smaller') return
        fit%alternative = alt

        sorted_groups = groups
        call merge_sort_integers(sorted_groups)
        ng = 1
        do i = 2, n
            if (sorted_groups(i) /= sorted_groups(i - 1)) ng = ng + 1
        end do
        fit%message = 'at least two ordered groups are required'
        if (ng < 2) return
        fit%n_groups = ng
        allocate(fit%counts(ng), fit%labels(ng))
        fit%counts = 0
        fit%labels(1) = sorted_groups(1)
        g = 1
        do i = 2, n
            if (sorted_groups(i) /= sorted_groups(i - 1)) then
                g = g + 1
                fit%labels(g) = sorted_groups(i)
            end if
        end do
        allocate(sample_ids(n), prev_counts(ng), block_counts(ng))
        do i = 1, n
            loc = binary_find(fit%labels, groups(i))
            sample_ids(i) = loc
            fit%counts(loc) = fit%counts(loc) + 1
        end do

        call merge_sort_observations(values, order)
        prev_counts = 0
        ytie = 0.0_dp
        y0 = 0.0_dp
        y1 = 0.0_dp
        start = 1
        do while (start <= n)
            stop = start + 1
            do while (stop <= n)
                if (values(order(stop)) /= values(order(start))) exit
                stop = stop + 1
            end do
            block_counts = 0
            do i = start, stop - 1
                g = sample_ids(order(i))
                block_counts(g) = block_counts(g) + 1
            end do
            lower_prev = 0
            lower_block = 0
            do g = 1, ng
                fit%statistic = fit%statistic + real(block_counts(g), dp) * &
                    (real(lower_prev, dp) + 0.5_dp * real(lower_block, dp))
                lower_prev = lower_prev + prev_counts(g)
                lower_block = lower_block + block_counts(g)
            end do
            tiesize = real(stop - start, dp)
            if (stop - start > 1) then
                ytie = ytie + tiesize * (tiesize - 1.0_dp) / 2.0_dp
                y0 = y0 + tiesize * (tiesize - 1.0_dp) * (tiesize - 2.0_dp)
                y1 = y1 + tiesize * (tiesize - 1.0_dp) * (2.0_dp * tiesize + 5.0_dp)
            end if
            prev_counts = prev_counts + block_counts
            start = stop
        end do

        xtie = 0.0_dp
        x0 = 0.0_dp
        x1 = 0.0_dp
        do g = 1, ng
            tiesize = real(fit%counts(g), dp)
            xtie = xtie + tiesize * (tiesize - 1.0_dp) / 2.0_dp
            x0 = x0 + tiesize * (tiesize - 1.0_dp) * (tiesize - 2.0_dp)
            x1 = x1 + tiesize * (tiesize - 1.0_dp) * (2.0_dp * tiesize + 5.0_dp)
        end do
        nreal = real(n, dp)
        total_pairs = nreal * (nreal - 1.0_dp) / 2.0_dp
        between = total_pairs - xtie
        fit%mean_null = between / 2.0_dp
        fit%concordant_minus_discordant = 2.0_dp * fit%statistic - between
        m = nreal * (nreal - 1.0_dp)
        var_s = (m * (2.0_dp * nreal + 5.0_dp) - x1 - y1) / 18.0_dp
        var_s = var_s + 2.0_dp * xtie * ytie / m
        if (n > 2) var_s = var_s + x0 * y0 / (9.0_dp * m * (nreal - 2.0_dp))
        fit%message = 'asymptotic variance is zero or negative; completely tied observations'
        if (.not. ieee_is_finite(var_s)) then
            fit%status = 2
            return
        end if
        if (var_s <= 0.0_dp) then
            fit%status = 2
            return
        end if
        fit%var_null = var_s / 4.0_dp
        fit%zstat = fit%concordant_minus_discordant / sqrt(var_s)
        denom = (total_pairs - xtie) * (total_pairs - ytie)
        if (denom > 0.0_dp) then
            fit%tau = fit%concordant_minus_discordant / sqrt(denom)
        else
            fit%tau = ieee_value(0.0_dp, ieee_quiet_nan)
        end if
        select case (alt)
        case ('two-sided')
            fit%pvalue = erfc(abs(fit%zstat) / sqrt_two)
        case ('larger')
            fit%pvalue = 0.5_dp * erfc(fit%zstat / sqrt_two)
        case ('smaller')
            fit%pvalue = 0.5_dp * erfc(-fit%zstat / sqrt_two)
        end select
        fit%status = 0
        fit%message = 'OK'
    end function jonckheere_terpstra

    function jonckheere_terpstra_samples(samples, alternative) result(fit)
        !! Match the Python sequence-of-samples interface; sequence order matters.
        type(ordered_sample), intent(in) :: samples(:) !! At least two allocated, nonempty samples
        character(len=*), intent(in), optional :: alternative !! larger/smaller/two-sided
        type(jonckheere_terpstra_results) :: fit
        real(dp), allocatable :: values(:)
        integer, allocatable :: groups(:)
        integer :: k, n, i, pos, ni

        k = size(samples)
        fit%message = 'at least two ordered samples are required'
        if (k < 2) return
        n = 0
        do i = 1, k
            fit%message = 'all samples must have allocated values'
            if (.not. allocated(samples(i)%values)) return
            fit%message = 'all samples must be nonempty'
            ni = size(samples(i)%values)
            if (ni <= 0) return
            fit%message = 'total number of observations is too large'
            if (ni > huge(n) - n) return
            n = n + ni
        end do
        allocate(values(n), groups(n))
        pos = 1
        do i = 1, k
            ni = size(samples(i)%values)
            values(pos:pos + ni - 1) = samples(i)%values
            groups(pos:pos + ni - 1) = i
            pos = pos + ni
        end do
        fit = jonckheere_terpstra(values, groups, alternative)
    end function jonckheere_terpstra_samples

    integer function binary_find(a, key) result(pos)
        integer, intent(in) :: a(:) !! Strictly increasing labels
        integer, intent(in) :: key  !! Existing label to locate
        integer :: left, right, mid
        left = 1
        right = size(a)
        pos = 0
        do while (left <= right)
            mid = left + (right - left) / 2
            if (a(mid) == key) then
                pos = mid
                return
            else if (a(mid) < key) then
                left = mid + 1
            else
                right = mid - 1
            end if
        end do
    end function binary_find

    subroutine merge_sort_integers(a)
        integer, intent(inout) :: a(:) !! Integer values, sorted ascending in place
        integer, allocatable :: buf(:)
        integer :: width, left, mid, right, i, j, k, n
        n = size(a)
        allocate(buf(n))
        width = 1
        do while (width < n)
            left = 1
            do while (left <= n)
                mid = left + min(width, n - left + 1) - 1
                right = mid + min(width, n - mid)
                i = left
                j = mid + 1
                do k = left, right
                    if (i > mid) then
                        buf(k) = a(j)
                        j = j + 1
                    else if (j > right) then
                        buf(k) = a(i)
                        i = i + 1
                    else if (a(i) <= a(j)) then
                        buf(k) = a(i)
                        i = i + 1
                    else
                        buf(k) = a(j)
                        j = j + 1
                    end if
                end do
                left = right + 1
            end do
            a = buf
            if (width > n / 2) exit
            width = 2 * width
        end do
    end subroutine merge_sort_integers

    subroutine merge_sort_observations(values, order)
        real(dp), intent(in) :: values(:)  !! Finite observations whose indices are sorted
        integer, allocatable, intent(out) :: order(:) !! Stable ascending order of observations
        integer, allocatable :: buf(:)
        integer :: width, left, mid, right, i, j, k, n
        n = size(values)
        allocate(order(n), buf(n))
        order = [(i, i = 1, n)]
        width = 1
        do while (width < n)
            left = 1
            do while (left <= n)
                mid = left + min(width, n - left + 1) - 1
                right = mid + min(width, n - mid)
                i = left
                j = mid + 1
                do k = left, right
                    if (i > mid) then
                        buf(k) = order(j)
                        j = j + 1
                    else if (j > right) then
                        buf(k) = order(i)
                        i = i + 1
                    else if (values(order(i)) <= values(order(j))) then
                        buf(k) = order(i)
                        i = i + 1
                    else
                        buf(k) = order(j)
                        j = j + 1
                    end if
                end do
                left = right + 1
            end do
            order = buf
            if (width > n / 2) exit
            width = 2 * width
        end do
    end subroutine merge_sort_observations
end module statsmodels_jonckheere_terpstra
