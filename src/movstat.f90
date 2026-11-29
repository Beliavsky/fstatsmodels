! SPDX-License-Identifier: MIT
! Moving statistics following statsmodels.sandbox.tsa.movstat.
! Endpoint replication, aligned windows, and incremental algorithms.
module statsmodels_movstat
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: movmean, movmoment, movvar, movorder

    interface movmean
        module procedure movmean_1d, movmean_2d
    end interface
    interface movmoment
        module procedure movmoment_1d, movmoment_2d
    end interface
    interface movvar
        module procedure movvar_1d, movvar_2d
    end interface
    interface movorder
        module procedure movorder_rank_1d, movorder_rank_2d
        module procedure movorder_name_1d, movorder_name_2d
    end interface

    ! For a raw moment, hi and lo are a compensated, power-of-two scaled sum.
    ! For a variance, they are the high and low parts of the mean, and sd is
    ! the population standard deviation. Storing sd avoids overflow of M2.
    type :: aggregate
        integer(int64) :: count = 0_int64
        integer :: exp2 = 0
        real(dp) :: hi = 0.0_dp, lo = 0.0_dp, sd = 0.0_dp
    end type aggregate
contains
    function movmean_1d(x, windowsize, lag) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x))
        y = movmoment_1d(x, 1, windowsize, lag)
    end function movmean_1d

    function movmean_2d(x, windowsize, lag) result(y)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x,1),size(x,2))
        y = movmoment_2d(x, 1, windowsize, lag)
    end function movmean_2d

    function movmoment_1d(x, k, windowsize, lag) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: k
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x))
        real(dp), allocatable :: power(:)
        integer :: w, left
        call window_spec(windowsize, lag, w, left)
        if (k < 0) error stop 'movmoment: k must be nonnegative'
        if (any(.not. ieee_is_finite(x))) error stop 'movmoment: nonfinite data'
        select case (k)
        case (0)
            y = 1.0_dp
        case (1)
            call sliding_moment(x, w, left, .false., 0, y)
        case default
            power = x**k
            if (any(.not. ieee_is_finite(power))) error stop 'movmoment: nonfinite power'
            call sliding_moment(power, w, left, .false., 0, y)
        end select
    end function movmoment_1d

    function movmoment_2d(x, k, windowsize, lag) result(y)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: k
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x,1),size(x,2))
        integer :: j, w, left
        ! Validate even when the matrix has zero columns.
        call window_spec(windowsize, lag, w, left)
        if (k < 0) error stop 'movmoment: k must be nonnegative'
        do j = 1, size(x,2)
            y(:,j) = movmoment_1d(x(:,j), k, windowsize, lag)
        end do
    end function movmoment_2d

    function movvar_1d(x, windowsize, lag, ddof) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        integer, intent(in), optional :: ddof
        real(dp) :: y(size(x))
        integer :: w, left, df
        call window_spec(windowsize, lag, w, left)
        df = 0
        if (present(ddof)) df = ddof
        if (df < 0 .or. df >= w) error stop 'movvar: require 0 <= ddof < windowsize'
        if (any(.not. ieee_is_finite(x))) error stop 'movvar: nonfinite data'
        call sliding_moment(x, w, left, .true., df, y)
    end function movvar_1d

    function movvar_2d(x, windowsize, lag, ddof) result(y)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        integer, intent(in), optional :: ddof
        real(dp) :: y(size(x,1),size(x,2))
        integer :: j, w, left, df
        call window_spec(windowsize, lag, w, left)
        df = 0
        if (present(ddof)) df = ddof
        if (df < 0 .or. df >= w) error stop 'movvar: require 0 <= ddof < windowsize'
        do j = 1, size(x,2)
            y(:,j) = movvar_1d(x(:,j), windowsize, lag, ddof)
        end do
    end function movvar_2d

    subroutine window_spec(windowsize, lag, w, left)
        integer, intent(in), optional :: windowsize
        character(len=*), intent(in), optional :: lag
        integer, intent(out) :: w
        integer, intent(out) :: left
        w = 3
        if (present(windowsize)) w = windowsize
        if (w <= 0) error stop 'movstat: window size must be positive'
        left = w - 1
        if (.not. present(lag)) return
        select case (lag)
        case ('lagged')
            left = w - 1
        case ('centered')
            left = w/2
        case ('leading')
            left = 0
        case default
            error stop 'movstat: lag must be lagged, centered, or leading'
        end select
    end subroutine window_spec

    subroutine two_sum(a, b, s, e)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(out) :: s
        real(dp), intent(out) :: e
        real(dp) :: z
        s = a + b
        z = s - a
        e = (a - (s - z)) + (b - z)
    end subroutine two_sum

    function repeated(x, count, variance_mode) result(a)
        real(dp), intent(in) :: x
        integer(int64), intent(in) :: count
        logical, intent(in) :: variance_mode
        type(aggregate) :: a
        real(dp) :: v, c, t, vh, vl, ch, cl
        a = aggregate()
        a%count = count
        if (variance_mode) then
            a%hi = x
        else
            ! Leave ample headroom for up to huge(default integer) observations.
            a%exp2 = max(0, exponent(x) - 900)
            v = scale(x, -a%exp2)
            c = real(count,dp)
            a%hi = v*c
            ! Exact product correction for repeated endpoint values (Dekker
            ! splitting). v has exponent <= 900; the splitter cannot overflow.
            if (count > 1_int64 .and. abs(v) >= tiny(v)) then
                t = 134217729.0_dp*v
                vh = t - (t-v)
                vl = v-vh
                t = 134217729.0_dp*c
                ch = t - (t-c)
                cl = c-ch
                a%lo = ((vh*ch-a%hi)+vh*cl+vl*ch)+vl*cl
            end if
        end if
    end function repeated

    function combine(a, b, variance_mode) result(c)
        type(aggregate), intent(in) :: a
        type(aggregate), intent(in) :: b
        logical, intent(in) :: variance_mode
        type(aggregate) :: c
        real(dp) :: ah, al, bh, bl, s, e, wa, wb, delta, factor, term
        if (a%count == 0_int64) then
            c = b
            return
        else if (b%count == 0_int64) then
            c = a
            return
        end if
        c = aggregate()
        c%count = a%count + b%count
        if (.not. variance_mode) then
            c%exp2 = max(a%exp2,b%exp2)
            ah = scale(a%hi, a%exp2-c%exp2)
            al = scale(a%lo, a%exp2-c%exp2)
            bh = scale(b%hi, b%exp2-c%exp2)
            bl = scale(b%lo, b%exp2-c%exp2)
            call two_sum(ah, bh, s, e)
            call two_sum(s, (al+bl)+e, c%hi, c%lo)
        else
            wa = real(a%count,dp)/real(c%count,dp)
            wb = real(b%count,dp)/real(c%count,dp)
            factor = sqrt(wa*wb)
            ! Use the larger group as the reference for the mean update.
            ! Compensated mean offsets preserve small variation on large levels.
            if (a%count >= b%count) then
                ah = a%hi
                al = a%lo
                bh = b%hi
                bl = b%lo
                term = wb
            else
                ah = b%hi
                al = b%lo
                bh = a%hi
                bl = a%lo
                term = wa
            end if
            ! Avoid overflow in a difference of opposite very large means.
            if (abs(ah) > huge(ah)/2.0_dp .or. abs(bh) > huge(bh)/2.0_dp) then
                if ((ah < 0.0_dp .and. bh > 0.0_dp) .or. (ah > 0.0_dp .and. bh < 0.0_dp)) then
                    call two_sum((1.0_dp-term)*ah, term*bh, s, e)
                    call two_sum(s, e+(1.0_dp-term)*al+term*bl, c%hi, c%lo)
                    delta = (factor*bh-factor*ah)+factor*(bl-al)
                else
                    delta = (bh-ah)+(bl-al)
                    call two_sum(ah, term*delta, s, e)
                    call two_sum(s, e+al, c%hi, c%lo)
                    delta = factor*delta
                end if
            else
                delta = (bh-ah)+(bl-al)
                call two_sum(ah, term*delta, s, e)
                call two_sum(s, e+al, c%hi, c%lo)
                delta = factor*delta
            end if
            c%sd = hypot(hypot(sqrt(wa)*a%sd, sqrt(wb)*b%sd), delta)
        end if
    end function combine

    subroutine sliding_moment(x, w, left, variance_mode, ddof, y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: w
        integer, intent(in) :: left
        logical, intent(in) :: variance_mode
        integer, intent(in) :: ddof
        real(dp), intent(out) :: y(:)
        type(aggregate), allocatable :: front(:), back(:)
        type(aggregate) :: a, b
        integer :: n, i, j, nf, nb, lo, hi, newlo, newhi
        integer(int64) :: start, finish, nleft, nright
        real(dp) :: adj
        n = size(x)
        if (n == 0) return
        if (w == 1) then
            if (variance_mode) then
                y = 0.0_dp
            else
                y = x
            end if
            return
        end if
        ! Two aggregate stacks implement a sliding queue. Each observation is
        ! pushed, transferred and popped at most once; no subtractive update.
        ! Padding multiplicities are merged separately, not stored individually.
        allocate(front(min(n,w)), back(min(n,w)))
        nf = 0
        nb = 0
        lo = 1
        hi = 0
        adj = sqrt(real(w,dp)/real(w-ddof,dp))
        do i = 1, n
            start = int(i,int64)-int(left,int64)
            finish = start+int(w,int64)-1_int64
            newlo = int(max(1_int64,start))
            newhi = int(min(int(n,int64),finish))
            if (lo < newlo) then
                if (nf == 0) then
                    do j = hi, lo, -1
                        a = repeated(x(j), 1_int64, variance_mode)
                        if (nf > 0) a = combine(a, front(nf), variance_mode)
                        nf = nf+1
                        front(nf) = a
                    end do
                    nb = 0
                end if
                nf = nf-1
                lo = lo+1
            end if
            do j = hi+1, newhi
                a = repeated(x(j), 1_int64, variance_mode)
                if (nb > 0) a = combine(back(nb), a, variance_mode)
                nb = nb+1
                back(nb) = a
            end do
            hi = newhi
            a = aggregate()
            if (nf > 0) a = front(nf)
            if (nb > 0) a = combine(a, back(nb), variance_mode)
            nleft = max(0_int64,1_int64-start)
            nright = max(0_int64,finish-int(n,int64))
            if (nleft > 0_int64) then
                b = repeated(x(1), nleft, variance_mode)
                a = combine(b, a, variance_mode)
            end if
            if (nright > 0_int64) then
                b = repeated(x(n), nright, variance_mode)
                a = combine(a, b, variance_mode)
            end if
            if (variance_mode) then
                y(i) = (a%sd*adj)**2
            else
                y(i) = scale((a%hi+a%lo)/real(a%count,dp), a%exp2)
            end if
        end do
    end subroutine sliding_moment

    integer function named_rank(order, w) result(k)
        character(len=*), intent(in), optional :: order
        integer, intent(in) :: w
        k = (w-1)/2
        if (.not. present(order)) return
        select case (order)
        case ('med','median')
            k = (w-1)/2
        case ('min')
            k = 0
        case ('max')
            k = w-1
        case default
            error stop 'movorder: order must be min, med, median, max, or an integer rank'
        end select
    end function named_rank

    function movorder_name_1d(x, order, windsize, lag) result(y)
        real(dp), intent(in) :: x(:)
        character(len=*), intent(in), optional :: order
        integer, intent(in), optional :: windsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x))
        integer :: w, left
        call window_spec(windsize, lag, w, left)
        y = movorder_rank_1d(x, named_rank(order,w), w, lag)
    end function movorder_name_1d

    function movorder_name_2d(x, order, windsize, lag) result(y)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in), optional :: order
        integer, intent(in), optional :: windsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x,1),size(x,2))
        integer :: w, left
        call window_spec(windsize, lag, w, left)
        y = movorder_rank_2d(x, named_rank(order,w), w, lag)
    end function movorder_name_2d

    function movorder_rank_1d(x, order, windsize, lag) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: order
        integer, intent(in), optional :: windsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x))
        integer :: w, left
        call window_spec(windsize, lag, w, left)
        if (order < 0 .or. order >= w) error stop 'movorder: zero-based rank outside window'
        if (any(.not. ieee_is_finite(x))) error stop 'movorder: nonfinite data'
        call sliding_order(x, w, left, order, y)
    end function movorder_rank_1d

    function movorder_rank_2d(x, order, windsize, lag) result(y)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: order
        integer, intent(in), optional :: windsize
        character(len=*), intent(in), optional :: lag
        real(dp) :: y(size(x,1),size(x,2))
        integer :: j, w, left
        call window_spec(windsize, lag, w, left)
        if (order < 0 .or. order >= w) error stop 'movorder: zero-based rank outside window'
        do j = 1, size(x,2)
            y(:,j) = movorder_rank_1d(x(:,j), order, w, lag)
        end do
    end function movorder_rank_2d

    recursive subroutine merge_sort(x, index, work, lo, hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: index(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: m, i, j, k
        if (hi <= lo) return
        m = lo+(hi-lo)/2
        call merge_sort(x, index, work, lo, m)
        call merge_sort(x, index, work, m+1, hi)
        if (x(index(m)) <= x(index(m+1))) return
        i = lo
        j = m+1
        do k = lo, hi
            if (i > m) then
                work(k) = index(j)
                j = j+1
            else if (j > hi) then
                work(k) = index(i)
                i = i+1
            else if (x(index(i)) <= x(index(j))) then
                work(k) = index(i)
                i = i+1
            else
                work(k) = index(j)
                j = j+1
            end if
        end do
        index(lo:hi) = work(lo:hi)
    end subroutine merge_sort

    subroutine tree_add(tree, pos, change)
        integer(int64), intent(inout) :: tree(:)
        integer, intent(in) :: pos
        integer(int64), intent(in) :: change
        integer(int64) :: j
        j = int(pos,int64)
        do while (j <= size(tree,kind=int64))
            tree(j) = tree(j)+change
            j = j+iand(j,-j)
        end do
    end subroutine tree_add

    integer function tree_select(tree, rank, topbit) result(pos)
        integer(int64), intent(in) :: tree(:)
        integer(int64), intent(in) :: rank
        integer(int64), intent(in) :: topbit
        integer(int64) :: j, bit, k, next
        j = 0_int64
        k = rank
        bit = topbit
        do while (bit > 0_int64)
            next = j+bit
            if (next <= size(tree,kind=int64)) then
                if (tree(next) <= k) then
                    k = k-tree(next)
                    j = next
                end if
            end if
            bit = bit/2_int64
        end do
        pos = int(j+1_int64)
    end function tree_select

    subroutine sliding_order(x, w, left, order, y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: w
        integer, intent(in) :: left
        integer, intent(in) :: order
        real(dp), intent(out) :: y(:)
        integer, allocatable :: index(:), position(:), work(:)
        integer(int64), allocatable :: tree(:)
        integer :: n, i, lo, hi, old, new, j
        integer(int64) :: start, finish, topbit, nn
        n = size(x)
        if (n == 0) return
        if (w == 1 .or. n == 1) then
            y = x
            return
        end if
        ! Sort the observed values once, then maintain a Fenwick count tree.
        ! Tied values may occupy adjacent separate ranks; selected values agree.
        allocate(index(n),position(n),work(n),tree(n))
        index = [(i,i=1,n)]
        call merge_sort(x, index, work, 1, n)
        do i = 1, n
            position(index(i)) = i
        end do
        deallocate(work)
        tree = 0_int64
        nn = int(n,int64)
        topbit = 1_int64
        do while (topbit <= nn/2_int64)
            topbit = 2_int64*topbit
        end do
        start = 1_int64-int(left,int64)
        finish = start+int(w,int64)-1_int64
        lo = int(max(1_int64,start))
        hi = int(min(nn,finish))
        do i = lo, hi
            call tree_add(tree, position(i), 1_int64)
        end do
        if (start < 1_int64) call tree_add(tree, position(1), 1_int64-start)
        if (finish > nn) call tree_add(tree, position(n), finish-nn)
        do i = 1, n
            j = tree_select(tree, int(order,int64), topbit)
            y(i) = x(index(j))
            if (i == n) exit
            old = int(max(1_int64,min(nn,start)))
            new = int(max(1_int64,min(nn,finish+1_int64)))
            if (old /= new) then
                call tree_add(tree, position(old), -1_int64)
                call tree_add(tree, position(new), 1_int64)
            end if
            start = start+1_int64
            finish = finish+1_int64
        end do
    end subroutine sliding_order
end module statsmodels_movstat
