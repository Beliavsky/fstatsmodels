! SPDX-License-Identifier: MIT
! Independent Fortran implementation of statsmodels.stats.inter_rater (BSD-3-Clause).
! Agreement measures use statsmodels 0.14.6 normalization and variance conventions.
module statsmodels_inter_rater
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.414213562373095048801688724209698_dp
    real(dp), parameter :: z975 = 1.959963984540054235524594430520552_dp

    public :: rater_counts_results, kappa_results
    public :: aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa

    public :: krippendorff_alpha

    interface krippendorff_alpha
        module procedure krippendorff_alpha_real
        module procedure krippendorff_alpha_integer
    end interface krippendorff_alpha

    type :: rater_counts_results
        !! Output of conversion of raw categorical ratings to count tables.
        integer, allocatable :: counts(:,:)      !! rows: subject or rater 1, columns: categories or rater 2
        integer, allocatable :: categories(:)    !! sorted original labels or 0:n_cat-1
        integer :: status = 1                    !! 0=success, 1=invalid data / dimensions
        character(len=160) :: message = 'Not calculated'
    end type rater_counts_results

    type :: kappa_results
        !! Cohen's kappa and asymptotic inference matching Python statsmodels.
        real(dp) :: kappa = 0.0_dp                !! agreement beyond chance
        real(dp) :: kappa_max = 0.0_dp            !! maximum given the marginal distributions
        real(dp) :: var_kappa = 0.0_dp            !! asymptotic variance, unrestricted
        real(dp) :: var_kappa0 = 0.0_dp           !! asymptotic variance under zero agreement
        real(dp) :: std_kappa = 0.0_dp            !! square root of var_kappa
        real(dp) :: std_kappa0 = 0.0_dp           !! square root of var_kappa0
        real(dp) :: z_value = 0.0_dp              !! kappa / std_kappa0
        real(dp) :: pvalue_one_sided = 0.0_dp     !! P(N(0,1) >= z_value)
        real(dp) :: pvalue_two_sided = 0.0_dp     !! P(|N(0,1)| >= |z_value|)
        real(dp) :: kappa_low = 0.0_dp            !! default 95% confidence lower endpoint
        real(dp) :: kappa_upp = 0.0_dp            !! default 95% confidence upper endpoint
        real(dp), allocatable :: weights(:,:)    !! weight distances, only for weighted kappa
        logical :: weighted = .false.            !! true when wt/weights were specified
        integer :: status = 1                    !! 0=success, 1=invalid input, 2=degenerate
        character(len=160) :: message = 'Not calculated'
    end type kappa_results

    interface fleiss_kappa
        module procedure fleiss_kappa_real
        module procedure fleiss_kappa_integer
    end interface fleiss_kappa

    interface randolph_kappa
        module procedure randolph_kappa_real
        module procedure randolph_kappa_integer
    end interface randolph_kappa

    interface cohens_kappa
        module procedure cohens_kappa_real
        module procedure cohens_kappa_integer
        module procedure cohens_kappa_matrix
        module procedure cohens_kappa_integer_matrix
    end interface cohens_kappa

contains

    function krippendorff_alpha_integer(data, level) result(alpha)
        !! Convenience overload for complete integer ratings.
        integer, intent(in) :: data(:,:)
        character(len=*), optional, intent(in) :: level
        real(dp) :: alpha

        alpha = krippendorff_alpha_real(real(data, dp), level)
    end function krippendorff_alpha_integer

    function krippendorff_alpha_real(data, level) result(alpha)
        !! Subjects in rows, raters in columns; NaNs denote missing ratings.
        !! Compute half the observed and expected disagreement sums directly,
        !! without a subject-by-category or category-by-category matrix.
        real(dp), intent(in) :: data(:,:)
        character(len=*), optional, intent(in) :: level
        real(dp) :: alpha
        character(len=:), allocatable :: method
        integer, allocatable :: offsets(:), frequency(:), local(:), touched(:)
        real(dp), allocatable :: ratings(:), values(:)
        integer :: ns, nr, n, nc, m, i, j, k, a, b, nt, previous, e
        real(dp) :: x, origin, center, pair_sum, observed, expected, correction, term, tmp

        alpha = ieee_value(0.0_dp, ieee_quiet_nan)
        method = 'nominal'
        if (present(level)) method = trim(level)
        do i = 1, len(method)
            k = iachar(method(i:i))
            if (k >= iachar('A') .and. k <= iachar('Z')) method(i:i) = achar(k+iachar('a')-iachar('A'))
        end do
        select case (method)
        case ('nominal', 'ordinal', 'interval', 'ratio')
        case default
            return
        end select
        if (size(data, kind=int64) >= int(huge(n), int64)) return
        ns = size(data, 1)
        nr = size(data, 2)
        if (ns == 0 .or. nr == 0) return
        allocate(offsets(0:ns))
        offsets(0) = 0
        ! Validate all observed entries, including unpaired ratings (as upstream).
        do i = 1, ns
            m = 0
            do j = 1, nr
                x = data(i,j)
                if (ieee_is_nan(x)) cycle
                if (.not. ieee_is_finite(x)) return
                if (method == 'ratio') then
                    if (x < 0.0_dp) return
                end if
                m = m + 1
            end do
            offsets(i) = offsets(i-1)
            if (m >= 2) offsets(i) = offsets(i) + m
        end do
        n = offsets(ns)
        if (n < 2) return
        allocate(ratings(n), values(n), frequency(n))
        k = 0
        do i = 1, ns
            if (offsets(i) == offsets(i-1)) cycle
            do j = 1, nr
                if (ieee_is_nan(data(i,j))) cycle
                k = k + 1
                ratings(k) = data(i,j)
            end do
        end do
        values = ratings
        call sort_real_ratings(values)
        nc = 1
        frequency(1) = 1
        do i = 2, n
            if (values(i) == values(nc)) then
                frequency(nc) = frequency(nc) + 1
            else
                nc = nc + 1
                values(nc) = values(i)
                frequency(nc) = 1
            end if
        end do
        if (nc < 2) return

        observed = 0.0_dp
        correction = 0.0_dp
        if (method == 'ordinal' .or. method == 'interval') then
            if (method == 'ordinal') then
                ! Midpoints of the cumulative frequency intervals give exactly
                ! Krippendorff's ordinal dissimilarity on subtraction.
                do i = 1, n
                    ratings(i) = real(find_real_rating(values(:nc), ratings(i)), dp)
                end do
                previous = 0
                do i = 1, nc
                    values(i) = real(previous, dp) + 0.5_dp*real(frequency(i), dp)
                    previous = previous + frequency(i)
                end do
                do i = 1, n
                    ratings(i) = values(int(ratings(i)))
                end do
            else
                ! Exact power-of-two rescaling avoids overflow in squared
                ! differences while retaining differences between close ratings.
                e = exponent(maxval(abs(values(:nc))))
                ratings = scale(ratings, -e)
                values(:nc) = scale(values(:nc), -e)
            end if
            ! For any weights w, sum_{i<j} w_i*w_j*(x_i-x_j)^2 =
            ! sum(w) * sum(w_i*(x_i-weighted_mean)^2). Shift first for stability.
            origin = values(1)
            center = sum(real(frequency(:nc), dp)*(values(:nc)-origin))/real(n, dp)
            expected = real(n, dp)*sum(real(frequency(:nc), dp)*((values(:nc)-origin)-center)**2)
            do i = 1, ns
                a = offsets(i-1) + 1
                b = offsets(i)
                m = b - a + 1
                if (m < 2) cycle
                origin = ratings(a)
                center = sum(ratings(a:b)-origin)/real(m, dp)
                pair_sum = real(m, dp)*sum(((ratings(a:b)-origin)-center)**2)
                call add_disagreement(observed, correction, pair_sum/real(m-1, dp))
            end do
        else
            ! Compact within-subject counts. Clear only the categories touched
            ! in each row, not all nc categories for every subject.
            allocate(local(nc), touched(min(nc,nr)))
            local = 0
            do i = 1, ns
                a = offsets(i-1) + 1
                b = offsets(i)
                m = b - a + 1
                if (m < 2) cycle
                nt = 0
                do j = a, b
                    k = find_real_rating(values(:nc), ratings(j))
                    if (local(k) == 0) then
                        nt = nt + 1
                        touched(nt) = k
                    end if
                    local(k) = local(k) + 1
                end do
                pair_sum = 0.0_dp
                previous = 0
                tmp = 0.0_dp
                do j = 1, nt
                    a = touched(j)
                    if (method == 'nominal') then
                        pair_sum = pair_sum + real(local(a), dp)*real(previous, dp)
                        previous = previous + local(a)
                    else
                        do k = 1, j-1
                            b = touched(k)
                            term = real(local(a), dp)*real(local(b), dp)*ratio_distance2(values(a), values(b))
                            call add_disagreement(pair_sum, tmp, term)
                        end do
                    end if
                end do
                local(touched(:nt)) = 0
                call add_disagreement(observed, correction, pair_sum/real(m-1, dp))
            end do
            expected = 0.0_dp
            correction = 0.0_dp
            previous = 0
            do i = 1, nc
                if (method == 'nominal') then
                    expected = expected + real(frequency(i), dp)*real(previous, dp)
                    previous = previous + frequency(i)
                else
                    do j = 1, i-1
                        term = real(frequency(i), dp)*real(frequency(j), dp)*ratio_distance2(values(i), values(j))
                        call add_disagreement(expected, correction, term)
                    end do
                end if
            end do
        end if
        if (expected <= 0.0_dp) return
        alpha = 1.0_dp - (real(n-1, dp)*observed)/expected
    end function krippendorff_alpha_real

    subroutine add_disagreement(total, correction, term)
        real(dp), intent(inout) :: total
        real(dp), intent(inout) :: correction
        real(dp), intent(in) :: term
        real(dp) :: adjusted, updated

        adjusted = term - correction
        updated = total + adjusted
        correction = (updated - total) - adjusted
        total = updated
    end subroutine add_disagreement

    pure function ratio_distance2(x, y) result(d)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        real(dp) :: d, a, b

        a = min(x,y)
        b = max(x,y)
        d = 0.0_dp
        if (b > 0.0_dp) d = (((b-a)/b)/(1.0_dp+a/b))**2
    end function ratio_distance2

    subroutine sort_real_ratings(a)
        !! In-place heapsort of validated finite rating values.
        real(dp), intent(inout) :: a(:)
        integer :: n, l, ir, i, j
        real(dp) :: pivot

        n = size(a)
        if (n <= 1) return
        l = n/2 + 1
        ir = n
        do
            if (l > 1) then
                l = l - 1
                pivot = a(l)
            else
                pivot = a(ir)
                a(ir) = a(1)
                ir = ir - 1
                if (ir == 1) then
                    a(1) = pivot
                    exit
                end if
            end if
            i = l
            do while (i <= ir/2)
                j = 2*i
                if (j < ir) then
                    if (a(j) < a(j+1)) j = j + 1
                end if
                if (pivot >= a(j)) exit
                a(i) = a(j)
                i = j
            end do
            a(i) = pivot
        end do
    end subroutine sort_real_ratings

    pure integer function find_real_rating(values, x) result(idx)
        real(dp), intent(in) :: values(:)
        real(dp), intent(in) :: x
        integer :: lo, hi, mid

        lo = 1
        hi = size(values)
        idx = 0
        do while (lo <= hi)
            mid = lo + (hi-lo)/2
            if (x < values(mid)) then
                hi = mid - 1
            else if (x > values(mid)) then
                lo = mid + 1
            else
                idx = mid
                return
            end if
        end do
    end function find_real_rating


    function aggregate_raters(data, n_cat) result(out)
        !! Transform ratings (subject,rater) into count-per-category rows.
        !! With absent n_cat, all distinct integer labels are sorted and compacted.
        integer, intent(in) :: data(:,:)          !! raw categorical ratings (subjects, raters)
        integer, optional, intent(in) :: n_cat    !! explicit labels 0,...,n_cat-1
        type(rater_counts_results) :: out
        integer, allocatable :: labels(:)
        integer :: n, k, nc, i, j, idx

        n = size(data, 1)
        k = size(data, 2)
        if (n < 1 .or. k < 1) then
            out%message = 'A nonempty subject-by-rater array is required'
            return
        end if
        call get_categories(data, n_cat, labels, out%status)
        if (out%status /= 0) then
            out%message = 'Invalid explicit category count or category labels'
            return
        end if
        nc = size(labels)
        allocate(out%counts(n,nc))
        out%counts = 0
        do i=1,n
            do j=1,k
                if (present(n_cat)) then
                    idx = data(i,j) + 1
                else
                    idx = find_label(labels, data(i,j))
                end if
                if (idx < 1 .or. idx > nc) then
                    out%status = 1
                    out%message = 'Category could not be mapped to an index'
                    return
                end if
                out%counts(i,idx) = out%counts(i,idx) + 1
            end do
        end do
        out%categories = labels
        out%status = 0
        out%message = 'OK'
    end function aggregate_raters

    function to_table(data, n_cat) result(out)
        !! Convert two integer raters' raw category labels into a square table.
        !! Only 2-rater tables are returned: rater 1 indexes rows, rater 2 columns.
        integer, intent(in) :: data(:,:)          !! (subjects, 2), integer category labels
        integer, optional, intent(in) :: n_cat    !! explicit 0-based number of categories
        type(rater_counts_results) :: out
        integer, allocatable :: labels(:)
        integer :: n, nc, i, a, b

        n = size(data,1)
        if (n < 1 .or. size(data,2) /= 2) then
            out%message = 'to_table requires one or more subjects and exactly two raters'
            return
        end if
        call get_categories(data, n_cat, labels, out%status)
        if (out%status /= 0) then
            out%message = 'Invalid category count or category labels'
            return
        end if
        nc = size(labels)
        allocate(out%counts(nc,nc))
        out%counts = 0
        do i=1,n
            if (present(n_cat)) then
                a = data(i,1) + 1
                b = data(i,2) + 1
            else
                a = find_label(labels, data(i,1))
                b = find_label(labels, data(i,2))
            end if
            if (a < 1 .or. b < 1 .or. a > nc .or. b > nc) then
                out%status = 1
                out%message = 'Category could not be mapped to an index'
                return
            end if
            out%counts(a,b) = out%counts(a,b) + 1
        end do
        out%categories = labels
        out%status = 0
        out%message = 'OK'
    end function to_table

    subroutine get_categories(data, n_cat, labels, status)
        integer, intent(in) :: data(:,:)          !! source label matrix
        integer, optional, intent(in) :: n_cat    !! number of consecutive categories, zero based
        integer, allocatable, intent(out) :: labels(:) !! categories actually represented (or 0:n_cat-1)
        integer, intent(out) :: status            !! zero on valid input
        integer, allocatable :: unique(:)
        integer :: count, k, j

        status = 1
        if (present(n_cat)) then
            if (n_cat < 1) return
            if (any(data < 0) .or. any(data >= n_cat)) return
            allocate(labels(n_cat))
            labels = [(j-1, j=1,n_cat)]
        else
            allocate(unique(size(data)))
            unique = reshape(data,[size(data)])
            ! Heapsort keeps large rating datasets O(N log N), and does not
            ! assume nonnegative or consecutive category labels.
            call sort_integer_labels(unique)
            count = 0
            do k=1,size(unique)
                if (k == 1) then
                    count = 1
                    unique(count) = unique(k)
                else if (unique(k) /= unique(count)) then
                    count = count + 1
                    unique(count) = unique(k)
                end if
            end do
            allocate(labels(count))
            labels = unique(:count)
        end if
        status = 0
    end subroutine get_categories

    subroutine sort_integer_labels(a)
        !! In-place ascending heapsort for arbitrary integer category values.
        integer, intent(inout) :: a(:)            !! values to sort
        integer :: n, l, ir, i, j, pivot
        n=size(a)
        if (n<=1) return
        l=n/2+1
        ir=n
        do
            if (l>1) then
                l=l-1
                pivot=a(l)
            else
                pivot=a(ir)
                a(ir)=a(1)
                ir=ir-1
                if (ir==1) then
                    a(1)=pivot
                    exit
                end if
            end if
            i=l
            j=2*l
            do while (j<=ir)
                if (j<ir) then
                    if (a(j)<a(j+1)) j=j+1
                end if
                if (pivot<a(j)) then
                    a(i)=a(j)
                    i=j
                    j=2*j
                else
                    exit
                end if
            end do
            a(i)=pivot
        end do
    end subroutine sort_integer_labels

    integer function find_label(labels, value) result(idx)
        integer, intent(in) :: labels(:)          !! sorted distinct labels
        integer, intent(in) :: value              !! label to locate
        integer :: lo, hi, mid
        lo = 1
        hi = size(labels)
        idx = 0
        do while (lo <= hi)
            mid = lo + (hi-lo)/2
            if (labels(mid) < value) then
                lo = mid + 1
            else if (labels(mid) > value) then
                hi = mid - 1
            else
                idx = mid
                return
            end if
        end do
    end function find_label

    real(dp) function fleiss_kappa_integer(table, method, status) result(kappa)
        integer, intent(in) :: table(:,:)             !! category counts by subject
        character(len=*), optional, intent(in) :: method !! 'fleiss' or 'randolph'/'uniform'
        integer, optional, intent(out) :: status      !! zero for valid estimate
        kappa = fleiss_kappa_real(real(table, dp), method, status)
    end function fleiss_kappa_integer

    real(dp) function randolph_kappa_integer(table, status) result(kappa)
        integer, intent(in) :: table(:,:)             !! category counts by subject
        integer, optional, intent(out) :: status      !! zero for valid estimate
        kappa = fleiss_kappa_real(real(table,dp), 'randolph', status)
    end function randolph_kappa_integer

    real(dp) function randolph_kappa_real(table, status) result(kappa)
        real(dp), intent(in) :: table(:,:)            !! category counts by subject
        integer, optional, intent(out) :: status      !! zero for valid estimate
        kappa = fleiss_kappa_real(table, 'randolph', status)
    end function randolph_kappa_real

    real(dp) function fleiss_kappa_real(table, method, status) result(kappa)
        !! Fleiss / Randolph (free-marginal) multi-rater kappa coefficient.
        real(dp), intent(in) :: table(:,:)            !! number per category, (subject,category)
        character(len=*), optional, intent(in) :: method !! 'fleiss', 'randolph', or 'uniform'
        integer, optional, intent(out) :: status      !! 0=success, 1=invalid, 2=degenerate
        real(dp), allocatable :: sums(:), catfreq(:)
        real(dp) :: nrat, nall, po, pe
        integer :: nsub, ncat, st, i
        character(len=:), allocatable :: met

        st = 1
        kappa = ieee_value(0.0_dp, ieee_quiet_nan)
        nsub = size(table,1)
        ncat = size(table,2)
        if (nsub < 1 .or. ncat < 2) goto 900
        if (.not. all(ieee_is_finite(table))) goto 900
        if (any(table < 0.0_dp)) goto 900
        sums = sum(table,dim=2)
        nrat = sums(1)
        if (nrat <= 1.0_dp) goto 900
        if (maxval(abs(sums - nrat)) > 1.0e-12_dp*max(1.0_dp,nrat)) goto 900
        nall = real(nsub,dp)*nrat
        catfreq = sum(table,dim=1)/nall
        po = 0.0_dp
        do i=1,nsub
            po = po + (sum(table(i,:)**2)-nrat)/(nrat*(nrat-1.0_dp))
        end do
        po = po/real(nsub,dp)
        met='fleiss'
        if (present(method)) met=trim(adjustl(method))
        if (met=='fleiss') then
            pe = sum(catfreq**2)
        else if (index(met,'rand')==1 .or. index(met,'unif')==1) then
            pe = 1.0_dp/real(ncat,dp)
        else
            goto 900
        end if
        st = 2
        if (abs(1.0_dp-pe) <= 16.0_dp*epsilon(1.0_dp)) goto 900
        kappa = (po - pe)/(1.0_dp - pe)
        st = 0
900     if (present(status)) status = st
    end function fleiss_kappa_real

    function cohens_kappa_integer(table, weights, wt) result(out)
        integer, intent(in) :: table(:,:)             !! two-rater table of counts (K,K)
        real(dp), optional, intent(in) :: weights(:)  !! scores for linear/quadratic, distances for toeplitz
        character(len=*), optional, intent(in) :: wt  !! linear/ca, quadratic/fc, toeplitz
        type(kappa_results) :: out
        out = cohens_kappa_real(real(table,dp), weights, wt)
    end function cohens_kappa_integer

    function cohens_kappa_real(table, weights, wt) result(out)
        real(dp), intent(in) :: table(:,:)            !! two-rater nonnegative counts (K,K)
        real(dp), optional, intent(in) :: weights(:)  !! category scores or Toeplitz distances
        character(len=*), optional, intent(in) :: wt  !! linear/ca, quadratic/fc, toeplitz
        type(kappa_results) :: out
        real(dp), allocatable :: w(:,:), scores(:)
        real(dp) :: diff, span
        character(len=:), allocatable :: met
        integer :: k, i, j

        if (.not. present(weights) .and. .not. present(wt)) then
            out = cohens_kappa_impl(table)
            return
        end if
        k = size(table,1)
        if (k < 2 .or. size(table,2) /= k) then
            out%message = 'A square contingency table with K>=2 is required'
            return
        end if
        if (present(weights)) then
            if (size(weights) /= k .or. .not. all(ieee_is_finite(weights))) then
                out%message = 'Category score vector must have K finite values'
                return
            end if
            scores = weights
        else
            allocate(scores(k))
            scores = [(real(i-1,dp), i=1,k)]
        end if
        met = 'linear'
        if (present(wt)) met = trim(adjustl(wt))
        allocate(w(k,k))
        if (met=='toeplitz') then
            do j=1,k
                do i=1,k
                    w(i,j) = scores(abs(i-j)+1)
                end do
            end do
        else if (met=='linear' .or. met=='ca' .or. met=='quadratic' .or. met=='fc') then
            span = scores(k) - scores(1)
            if (abs(span) <= 16.0_dp*epsilon(1.0_dp)) then
                out%status = 2
                out%message = 'Category score range is zero'
                return
            end if
            do j=1,k
                do i=1,k
                    diff = scores(i) - scores(j)
                    if (met=='linear' .or. met=='ca') then
                        w(i,j) = abs(diff)/span
                    else
                        w(i,j) = (diff/span)**2
                    end if
                end do
            end do
        else
            out%message = 'Unknown wt: use linear/ca, quadratic/fc, or toeplitz'
            return
        end if
        out = cohens_kappa_impl(table,w)
    end function cohens_kappa_real

    function cohens_kappa_integer_matrix(table, weights) result(out)
        integer, intent(in) :: table(:,:)            !! two-rater contingency counts
        real(dp), intent(in) :: weights(:,:)          !! direct distance penalty matrix
        type(kappa_results) :: out
        out = cohens_kappa_impl(real(table,dp), weights)
    end function cohens_kappa_integer_matrix

    function cohens_kappa_matrix(table, weights) result(out)
        real(dp), intent(in) :: table(:,:)            !! two-rater contingency counts
        real(dp), intent(in) :: weights(:,:)          !! direct distance penalty matrix
        type(kappa_results) :: out
        out = cohens_kappa_impl(table, weights)
    end function cohens_kappa_matrix

    function cohens_kappa_impl(table, weights) result(out)
        !! Cohen's kappa, including statsmodels' exact large-sample variance formulae.
        real(dp), intent(in) :: table(:,:)            !! two-rater nonnegative counts
        real(dp), optional, intent(in) :: weights(:,:) !! distance weights; absent gives simple kappa
        type(kappa_results) :: out
        real(dp), allocatable :: prob(:,:), row(:), col(:), w(:,:), w_row(:), w_col(:)
        real(dp) :: nobs, pe, po, den, wexp, term_a, term_b, term_c, fac
        real(dp) :: q, pi, pj, variance_tol
        integer :: k, i, j

        k = size(table,1)
        if (k < 2 .or. size(table,2) /= k) then
            out%message = 'A square contingency table with at least two categories is required'
            return
        end if
        if (.not. all(ieee_is_finite(table))) then
            out%message = 'Counts must be finite'
            return
        end if
        if (any(table < 0.0_dp)) then
            out%message = 'Counts cannot be negative'
            return
        end if
        nobs = sum(table)
        if (.not. ieee_is_finite(nobs) .or. nobs <= 0.0_dp) then
            out%message = 'Positive finite total count is required'
            return
        end if
        prob = table/nobs
        row = sum(prob,dim=2)
        col = sum(prob,dim=1)
        pe = sum(row*col)
        den = 1.0_dp - pe
        out%status = 2
        if (den <= 16.0_dp*epsilon(1.0_dp)) then
            out%message = 'Chance agreement is unity (kappa undefined)'
            return
        end if
        po = 0.0_dp
        do i=1,k
            po=po+prob(i,i)
        end do
        out%kappa_max = (sum(min(row,col))-pe)/den
        out%weighted = present(weights)
        if (.not. out%weighted) then
            out%kappa = (po-pe)/den
            term_a=0.0_dp
            term_b=0.0_dp
            do j=1,k
                do i=1,k
                    if (i==j) then
                        term_a=term_a+prob(i,i)*(1.0_dp-(row(i)+col(i))*(1.0_dp-out%kappa))**2
                    else
                        term_b=term_b+prob(i,j)*(col(i)+row(j))**2
                    end if
                end do
            end do
            term_b=(1.0_dp-out%kappa)**2*term_b
            term_c=(out%kappa-pe*(1.0_dp-out%kappa))**2
            out%var_kappa = (term_a+term_b-term_c)/(den**2*nobs)
            term_c=sum(row*col*(row+col))
            out%var_kappa0=(pe+pe**2-term_c)/(den**2*nobs)
        else
            if (any(shape(weights)/=shape(table))) then
                out%status=1
                out%message = 'Weight matrix shape must match the contingency table'
                return
            end if
            if (.not. all(ieee_is_finite(weights))) then
                out%status=1
                out%message = 'Weights must be finite'
                return
            end if
            w=weights
            wexp=0.0_dp
            q=0.0_dp
            do j=1,k
                do i=1,k
                    wexp=wexp+w(i,j)*row(i)*col(j)
                    q=q+w(i,j)*prob(i,j)
                end do
            end do
            if (abs(wexp)<=16.0_dp*epsilon(1.0_dp)) then
                out%message='Expected weighted disagreement is zero'
                return
            end if
            out%kappa = 1.0_dp-q/wexp
            out%weights = w
            w = 1.0_dp - w
            w_row = matmul(w,col)
            w_col = matmul(transpose(w),row)
            wexp = dot_product(row,w_row)
            den = 1.0_dp-wexp
            if (abs(den)<=16.0_dp*epsilon(1.0_dp)) then
                out%message='Expected weighted agreement equals unity'
                return
            end if
            term_a=0.0_dp
            term_b=0.0_dp
            do j=1,k
                do i=1,k
                    pi=w(i,j)-(w_col(j)+w_row(i))*(1.0_dp-out%kappa)
                    term_a=term_a+prob(i,j)*pi*pi
                    pj=w(i,j)-(w_col(j)+w_row(i))
                    term_b=term_b+row(i)*col(j)*pj*pj
                end do
            end do
            fac = 1.0_dp/(den**2*nobs)
            out%var_kappa = (term_a-(out%kappa-wexp*(1.0_dp-out%kappa))**2)*fac
            out%var_kappa0 = (term_b-wexp**2)*fac
        end if
        variance_tol=1.0e-12_dp/max(1.0_dp,nobs)
        if (out%var_kappa < -variance_tol .or. out%var_kappa0 < -variance_tol) then
            out%message = 'Negative sampling variance from degenerate or invalid weights'
            return
        end if
        out%var_kappa = max(0.0_dp,out%var_kappa)
        out%var_kappa0 = max(0.0_dp,out%var_kappa0)
        out%std_kappa = sqrt(out%var_kappa)
        out%std_kappa0 = sqrt(out%var_kappa0)
        if (out%std_kappa0 <= 0.0_dp) then
            out%message='Zero variance under null: test statistic undefined'
            return
        end if
        out%z_value=out%kappa/out%std_kappa0
        out%pvalue_one_sided=0.5_dp*erfc(out%z_value/sqrt_two)
        out%pvalue_two_sided=erfc(abs(out%z_value)/sqrt_two)
        out%kappa_low=out%kappa-z975*out%std_kappa
        out%kappa_upp=out%kappa+z975*out%std_kappa
        out%status=0
        out%message='OK'
    end function cohens_kappa_impl

end module statsmodels_inter_rater
