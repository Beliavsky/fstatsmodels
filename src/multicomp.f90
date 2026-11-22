! SPDX-License-Identifier: MIT
! Independent Fortran implementation of statsmodels.stats.multicomp Tukey HSD.
! The studentized-range distribution is evaluated by Gaussian quadrature
! over the normal sample range and chi-scaled residual standard deviation.
module statsmodels_multicomp
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: inv_sqrt_two = 0.707106781186547524400844362104849_dp
    real(dp), parameter :: inv_sqrt_two_pi = 0.398942280401432677939946059934382_dp

    public :: tukey_hsd_results, pairwise_tukeyhsd, tukeyhsd, games_howell
    public :: studentized_range_cdf, studentized_range_sf, studentized_range_ppf

    type :: tukey_hsd_results
        !! Group labels are sorted, pair indices are one-based, and difference is mean(j)-mean(i).
        integer :: status = 1                       !! 0 success; 1 invalid input; 2 degenerate within-group variance
        character(len=160) :: message = 'Not calculated'
        character(len=16) :: method = 'tukey'          !! tukey or games-howell
        integer :: nobs = 0                         !! total number of observations
        integer :: ngroups = 0                      !! number of unique groups
        real(dp) :: alpha = 0.05_dp                  !! simultaneous familywise error rate
        real(dp) :: mse = 0.0_dp                     !! pooled within-group variance
        real(dp) :: df_error = 0.0_dp                !! nobs-ngroups
        real(dp) :: q_crit = 0.0_dp                  !! studentized-range (1-alpha) quantile
        integer, allocatable :: group_labels(:)     !! labels for integer-group input
        character(len=:), allocatable :: group_names(:) !! labels for character-group input
        integer, allocatable :: group_counts(:)     !! observations per group
        real(dp), allocatable :: group_means(:)     !! observed means per group
        real(dp), allocatable :: group_variances(:) !! unbiased sample variances per group
        integer, allocatable :: group1(:), group2(:) !! group-index pairs, i < j
        real(dp), allocatable :: meandiffs(:)       !! group_means(j)-group_means(i)
        real(dp), allocatable :: std_pairs(:)       !! sqrt(MSE/2 * (1/ni + 1/nj))
        real(dp), allocatable :: q_statistics(:)    !! abs(diff)/std_pairs
        real(dp), allocatable :: df_pairs(:)         !! pairwise degrees of freedom (Welch for GH)
        real(dp), allocatable :: q_critical(:)       !! pair-specific range critical values
        real(dp), allocatable :: pvalues(:)         !! Tukey-adjusted p-values
        real(dp), allocatable :: conf_low(:), conf_high(:) !! simultaneous confidence bounds
        logical, allocatable :: reject(:)           !! simultaneous significance decisions
    end type tukey_hsd_results

    interface pairwise_tukeyhsd
        module procedure tukey_raw_integer
        module procedure tukey_raw_character
    end interface pairwise_tukeyhsd

    interface tukeyhsd
        module procedure tukey_from_summary
    end interface tukeyhsd

contains

    function tukey_raw_integer(y, groups, alpha, use_var) result(out)
        !! Tukey-Kramer comparisons for arbitrary integer group labels.
        real(dp), intent(in) :: y(:)           !! response observations, length n
        integer, intent(in) :: groups(:)       !! integer group labels, length n
        real(dp), intent(in), optional :: alpha !! familywise significance level, default 0.05
        character(len=*), intent(in), optional :: use_var !! 'equal' (Tukey) or 'unequal' (Games-Howell)
        type(tukey_hsd_results) :: out
        integer, allocatable :: labels(:), counts(:)
        real(dp), allocatable :: means(:), ss(:), variances(:)
        integer :: n, g, i, j, value, count, idx
        real(dp) :: mean_new, d, within, a

        n = size(y)
        a = 0.05_dp
        if (present(alpha)) a = alpha
        if (n < 3 .or. size(groups) /= n) then
            out%message = 'Responses and labels must have matching lengths, n >= 3'
            return
        end if
        if (.not. all(ieee_is_finite(y))) then
            out%message = 'Response contains a nonfinite value'
            return
        end if
        if (.not. valid_alpha(a)) then
            out%message = 'alpha must be finite and in (0,1)'
            return
        end if
        if (present(use_var)) then
            if (trim(use_var) /= 'equal' .and. trim(use_var) /= 'unequal') then
                out%message = "use_var must be 'equal' or 'unequal'"
                return
            end if
        end if
        allocate(labels(n),counts(n),means(n),ss(n))
        labels = 0
        counts = 0
        means = 0.0_dp
        ss = 0.0_dp
        g = 0
        do i = 1, n
            value = groups(i)
            idx = 1
            do while (idx <= g)
                if (labels(idx) >= value) exit
                idx = idx + 1
            end do
            if (idx > g) then
                g = g + 1
                labels(g) = value
                counts(g) = 0
                means(g) = 0.0_dp
                ss(g) = 0.0_dp
            else if (labels(idx) /= value) then
                do j = g, idx, -1
                    labels(j+1) = labels(j)
                    counts(j+1) = counts(j)
                    means(j+1) = means(j)
                    ss(j+1) = ss(j)
                end do
                g = g + 1
                labels(idx) = value
                counts(idx) = 0
                means(idx) = 0.0_dp
                ss(idx) = 0.0_dp
            end if
            count = counts(idx) + 1
            d = y(i) - means(idx)
            mean_new = means(idx) + d / real(count,dp)
            ss(idx) = ss(idx) + d*(y(i) - mean_new)
            means(idx) = mean_new
            counts(idx) = count
        end do
        if (g < 2) then
            out%message = 'At least two distinct groups are required'
            return
        end if
        allocate(variances(g))
        variances = 0.0_dp
        do j = 1, g
            if (counts(j) > 1) variances(j) = max(0.0_dp,ss(j)) / real(counts(j)-1,dp)
        end do
        within = sum(ss(1:g)) / real(n-g, dp)
        if (present(use_var)) then
            if (use_var == 'unequal') then
                out = games_howell(means(1:g),counts(1:g),variances,a)
            else
                out = tukey_from_summary(means(1:g),counts(1:g),within,a)
            end if
        else
            out = tukey_from_summary(means(1:g),counts(1:g),within,a)
        end if
        if (out%status /= 0) return
        out%group_labels = labels(1:g)
        out%group_variances = variances
    end function tukey_raw_integer

    function tukey_raw_character(y, groups, alpha, use_var) result(out)
        !! Same Tukey-Kramer method, with lexicographically sorted character labels.
        real(dp), intent(in) :: y(:)                   !! response observations, length n
        character(len=*), intent(in) :: groups(:)      !! character group labels
        real(dp), intent(in), optional :: alpha        !! familywise error rate
        character(len=*), intent(in), optional :: use_var !! 'equal' or 'unequal'
        type(tukey_hsd_results) :: out
        character(len=len(groups)), allocatable :: labels(:)
        integer, allocatable :: counts(:)
        real(dp), allocatable :: means(:), ss(:), variances(:)
        integer :: n, g, i, j, count, idx
        real(dp) :: d, new_mean, a, within

        n = size(y)
        a = 0.05_dp
        if (present(alpha)) a = alpha
        if (n < 3 .or. size(groups) /= n) then
            out%message = 'Responses and labels must have matching lengths, n >= 3'
            return
        end if
        if (.not. all(ieee_is_finite(y))) then
            out%message = 'Response contains a nonfinite value'
            return
        end if
        if (.not. valid_alpha(a)) then
            out%message = 'alpha must be finite and in (0,1)'
            return
        end if
        if (present(use_var)) then
            if (trim(use_var) /= 'equal' .and. trim(use_var) /= 'unequal') then
                out%message = "use_var must be 'equal' or 'unequal'"
                return
            end if
        end if
        allocate(labels(n),counts(n),means(n),ss(n))
        labels = ''
        counts = 0
        means = 0.0_dp
        ss = 0.0_dp
        g = 0
        do i = 1, n
            idx = 1
            do while (idx <= g)
                if (labels(idx) >= groups(i)) exit
                idx = idx + 1
            end do
            if (idx > g) then
                g = g + 1
                labels(g) = groups(i)
                counts(g) = 0
                means(g) = 0.0_dp
                ss(g) = 0.0_dp
            else if (labels(idx) /= groups(i)) then
                do j = g, idx, -1
                    labels(j+1) = labels(j)
                    counts(j+1) = counts(j)
                    means(j+1) = means(j)
                    ss(j+1) = ss(j)
                end do
                g = g + 1
                labels(idx) = groups(i)
                counts(idx) = 0
                means(idx) = 0.0_dp
                ss(idx) = 0.0_dp
            end if
            count = counts(idx) + 1
            d = y(i) - means(idx)
            new_mean = means(idx) + d / real(count,dp)
            ss(idx) = ss(idx) + d*(y(i) - new_mean)
            counts(idx) = count
            means(idx) = new_mean
        end do
        if (g < 2) then
            out%message = 'At least two distinct groups are required'
            return
        end if
        allocate(variances(g))
        variances = 0.0_dp
        do j = 1, g
            if (counts(j) > 1) variances(j) = max(0.0_dp,ss(j)) / real(counts(j)-1,dp)
        end do
        within = sum(ss(1:g)) / real(n-g,dp)
        out = tukey_from_summary(means(1:g), counts(1:g), within, a)
        if (out%status /= 0) return
        out%group_names = labels(1:g)
        out%group_variances = variances
    end function tukey_raw_character

    function tukey_from_summary(means,counts,mse,alpha) result(out)
        !! Tukey HSD from group sample means, sizes, and pooled within-group MSE.
        !! This provides Tukey-Kramer adjustment for unequal group sizes.
        real(dp), intent(in) :: means(:)         !! group means, preordered; g >= 2
        integer, intent(in) :: counts(:)         !! sample counts for each group, length g
        real(dp), intent(in) :: mse              !! within-group mean square, RSS/(N-g)
        real(dp), intent(in), optional :: alpha  !! familywise alpha, default 0.05
        type(tukey_hsd_results) :: out
        integer :: g, np, i, j, h, n
        real(dp) :: a, diff, width, q, p

        a = 0.05_dp
        if (present(alpha)) a = alpha
        g = size(means)
        if (g < 2 .or. size(counts) /= g) then
            out%message = 'Require at least two means with matching count array'
            return
        end if
        if (.not. all(ieee_is_finite(means)) .or. .not. ieee_is_finite(mse) .or. .not. valid_alpha(a)) then
            out%message = 'Means, variance, and alpha must be finite and valid'
            return
        end if
        if (any(counts < 1)) then
            out%message = 'Group counts must be positive'
            return
        end if
        n = sum(counts)
        if (n <= g) then
            out%message = 'Positive within-group residual degrees of freedom required'
            return
        end if
        if (mse <= 0.0_dp) then
            out%status = 2
            out%message = 'Within-group pooled variance must be positive'
            return
        end if
        out%nobs = n
        out%ngroups = g
        out%alpha = a
        out%method = 'tukey'
        out%mse = mse
        out%df_error = real(n-g,dp)
        out%q_crit = studentized_range_ppf(1.0_dp-a,g,out%df_error)
        if (.not. ieee_is_finite(out%q_crit)) then
            out%message = 'Unable to compute studentized-range critical value'
            return
        end if
        out%group_counts = counts
        out%group_means = means
        allocate(out%group_variances(g))
        out%group_variances = 0.0_dp
        np = g*(g-1)/2
        allocate(out%group1(np),out%group2(np),out%meandiffs(np),out%std_pairs(np), &
            out%q_statistics(np),out%pvalues(np),out%conf_low(np),out%conf_high(np), &
            out%df_pairs(np),out%q_critical(np),out%reject(np))
        h = 0
        do i=1,g-1
            do j=i+1,g
                h = h + 1
                out%group1(h) = i
                out%group2(h) = j
                diff = means(j) - means(i)
                out%meandiffs(h) = diff
                out%std_pairs(h) = sqrt(mse * 0.5_dp * (1.0_dp/real(counts(i),dp) + &
                    1.0_dp/real(counts(j),dp)))
                q = abs(diff)/out%std_pairs(h)
                out%q_statistics(h) = q
                out%df_pairs(h) = out%df_error
                out%q_critical(h) = out%q_crit
                p = studentized_range_sf(q,g,out%df_error)
                out%pvalues(h) = p
                width = out%q_crit * out%std_pairs(h)
                out%conf_low(h) = diff - width
                out%conf_high(h) = diff + width
                out%reject(h) = q > out%q_crit
            end do
        end do
        out%status = 0
        out%message = 'OK'
    end function tukey_from_summary

    function games_howell(means,counts,variances,alpha) result(out)
        !! Games-Howell simultaneous pairwise comparisons for heterogeneous variances.
        !! The Welch-Satterthwaite df is computed separately for every pair.
        real(dp), intent(in) :: means(:)          !! sample means by group
        integer, intent(in) :: counts(:)          !! observation counts, each >=2
        real(dp), intent(in) :: variances(:)      !! unbiased sample variance in each group
        real(dp), intent(in), optional :: alpha   !! familywise alpha, default 0.05
        type(tukey_hsd_results) :: out
        integer :: g, n, np, i, j, h
        real(dp) :: a, vi, vj, denom, diff, se, df, q, crit, width
        a=0.05_dp
        if (present(alpha)) a=alpha
        g=size(means)
        if (g < 2 .or. size(counts) /= g .or. size(variances) /= g) then
            out%message = 'Require at least two means, counts and variances of equal length'
            return
        end if
        if (.not. all(ieee_is_finite(means)) .or. .not. all(ieee_is_finite(variances)) .or. &
            .not. valid_alpha(a)) then
            out%message = 'Means, sample variances and alpha must be finite and valid'
            return
        end if
        if (any(counts < 2) .or. any(variances < 0.0_dp)) then
            out%message = 'Games-Howell requires n >= 2 and nonnegative sample variance per group'
            return
        end if
        n=sum(counts)
        out%nobs=n
        out%ngroups=g
        out%method='games-howell'
        out%alpha=a
        out%group_means=means
        out%group_counts=counts
        out%group_variances=variances
        np=g*(g-1)/2
        allocate(out%group1(np),out%group2(np),out%meandiffs(np),out%std_pairs(np), &
            out%q_statistics(np),out%pvalues(np),out%conf_low(np),out%conf_high(np), &
            out%df_pairs(np),out%q_critical(np),out%reject(np))
        h=0
        do i=1,g-1
            do j=i+1,g
                h=h+1
                out%group1(h)=i
                out%group2(h)=j
                vi=variances(i)/real(counts(i),dp)
                vj=variances(j)/real(counts(j),dp)
                if (vi+vj <= 0.0_dp) then
                    out%message = 'Both sample variances are zero for a comparison'
                    out%status = 2
                    return
                end if
                denom=vi*vi/real(counts(i)-1,dp)+vj*vj/real(counts(j)-1,dp)
                df=(vi+vj)**2/denom
                se=sqrt(0.5_dp*(vi+vj))
                diff=means(j)-means(i)
                q=abs(diff)/se
                crit=studentized_range_ppf(1.0_dp-a,g,df)
                if (crit <= 0.0_dp) then
                    out%message='Failed to compute Games-Howell critical value'
                    return
                end if
                width=crit*se
                out%df_pairs(h)=df
                out%q_critical(h)=crit
                out%meandiffs(h)=diff
                out%std_pairs(h)=se
                out%q_statistics(h)=q
                out%pvalues(h)=studentized_range_sf(q,g,df)
                out%conf_low(h)=diff-width
                out%conf_high(h)=diff+width
                out%reject(h)=q>crit
            end do
        end do
        out%status=0
        out%message='OK'
    end function games_howell

    function studentized_range_cdf(q,k,df) result(prob)
        !! P(max(Z_i)-min(Z_i) <= q*sqrt(U/df)); Z_i iid N(0,1), U ~ chi-squared(df).
        !! Normal range is integrated over the first observation, and then over chi scale.
        real(dp), intent(in) :: q                !! nonnegative studentized-range statistic
        integer, intent(in) :: k                 !! number of group means, k >= 2
        real(dp), intent(in) :: df               !! error degrees of freedom, strictly positive
        real(dp) :: prob
        integer, parameter :: max_outer = 96, ni = 96
        real(dp) :: x(max_outer), w(max_outer), z(ni), wz(ni)
        real(dp) :: f, s, t, l, u, half, middle, a, logdens, dens, inner, mass
        integer :: i, no

        prob = -1.0_dp
        if (.not. ieee_is_finite(q) .or. .not. ieee_is_finite(df)) return
        if (q < 0.0_dp .or. k < 2 .or. df <= 0.0_dp) return
        if (q == 0.0_dp) then
            prob = 0.0_dp
            return
        end if
        no = 96
        if (df <= 5.0_dp .and. k > 2) no = max_outer
        if (df >= 100000.0_dp) then
            if (k == 2) then
                prob = erf(0.5_dp*q)
            else
                call gauss_legendre(ni,z,wz)
                z = 10.0_dp*z
                wz = 10.0_dp*wz
                prob = normal_range_cdf(q,k,z,wz)
            end if
            prob = min(1.0_dp,max(0.0_dp,prob))
            return
        end if
        call gauss_legendre(no,x(1:no),w(1:no))
        ! Chi-scale width is approximately 1/sqrt(2*df); 13 widths capture the tails.
        l = max(0.0_dp,1.0_dp - 13.0_dp/sqrt(2.0_dp*df))
        u = 1.0_dp + 13.0_dp/sqrt(2.0_dp*df)
        half = 0.5_dp*(sqrt(u)-sqrt(l))
        middle = 0.5_dp*(sqrt(u)+sqrt(l))
        if (k > 2) then
            call gauss_legendre(ni,z,wz)
            z = 10.0_dp*z
            wz = 10.0_dp*wz
        end if
        prob = 0.0_dp
        mass = 0.0_dp
        a = df*0.5_dp
        f = log(2.0_dp) + a*log(a) - log_gamma(a)
        do i=1,no
            t = middle + half*x(i)
            s = t*t
            logdens = f + (2.0_dp*df-1.0_dp)*log(t) - a*s*s + log(2.0_dp)
            if (logdens < log(tiny(1.0_dp))) cycle
            dens = half*w(i)*exp(logdens)
            if (k == 2) then
                inner = erf(0.5_dp*q*s)
            else
                inner = normal_range_cdf(q*s,k,z,wz)
            end if
            prob = prob + dens*inner
            mass = mass + dens
        end do
        if (mass <= 0.0_dp) then
            prob = -1.0_dp
        else
            prob = min(1.0_dp,max(0.0_dp,prob / mass))
        end if
    end function studentized_range_cdf

    function studentized_range_sf(q,k,df) result(prob)
        !! Familywise adjusted survival probability for studentized-range statistic q.
        real(dp), intent(in) :: q             !! sample range divided by standard error
        integer, intent(in) :: k              !! number of groups
        real(dp), intent(in) :: df            !! residual degrees of freedom
        real(dp) :: prob, c
        c = studentized_range_cdf(q,k,df)
        prob = -1.0_dp
        if (c >= 0.0_dp) prob = max(0.0_dp,1.0_dp-c)
    end function studentized_range_sf

    function studentized_range_ppf(p,k,df) result(q)
        !! Studentized-range quantile, inverted using bracketed binary search.
        real(dp), intent(in) :: p             !! cumulative probability, 0 < p < 1
        integer, intent(in) :: k              !! group count >=2
        real(dp), intent(in) :: df            !! residual degrees of freedom >0
        real(dp) :: q, low, high, c
        integer :: it
        q = -1.0_dp
        if (.not. ieee_is_finite(p) .or. .not. ieee_is_finite(df)) return
        if (p <= 0.0_dp .or. p >= 1.0_dp .or. k < 2 .or. df <= 0.0_dp) return
        low = 0.0_dp
        high = 4.0_dp
        do it=1,40
            c = studentized_range_cdf(high,k,df)
            if (c >= p) exit
            high = 2.0_dp*high
        end do
        if (c < p) return
        do it=1,45
            q = 0.5_dp*(high+low)
            c = studentized_range_cdf(q,k,df)
            if (c < 0.0_dp) then
                q = -1.0_dp
                return
            else if (c < p) then
                low = q
            else
                high = q
            end if
            if (high-low <= 2.0e-11_dp*max(1.0_dp,q)) exit
        end do
        q = 0.5_dp*(low+high)
    end function studentized_range_ppf

    function normal_range_cdf(q,k,z,w) result(c)
        !! Range CDF for k iid standard normals, integrated over one observation.
        real(dp), intent(in) :: q                 !! unscaled normal sample range
        integer, intent(in) :: k                  !! k >= 3
        real(dp), intent(in) :: z(:), w(:)        !! Gauss nodes/weights on [-10,10]
        real(dp) :: c, a, delta
        integer :: i
        c = 0.0_dp
        do i=1,size(z)
            a = z(i)
            delta = 0.5_dp*erfc(-inv_sqrt_two*(a+q)) - 0.5_dp*erfc(-inv_sqrt_two*a)
            delta = min(1.0_dp,max(0.0_dp,delta))
            c = c + w(i)*exp(-0.5_dp*a*a)*delta**(k-1)
        end do
        c = real(k,dp)*inv_sqrt_two_pi*c
    end function normal_range_cdf

    subroutine gauss_legendre(n,x,w)
        !! Golub/Welsch-equivalent Newton solve for Gauss-Legendre nodes and weights.
        integer, intent(in) :: n         !! number of quadrature nodes
        real(dp), intent(out) :: x(n)   !! nodes in [-1,1]
        real(dp), intent(out) :: w(n)   !! positive quadrature weights
        real(dp) :: z, pn, pn1, pn2, pp, zold, weight
        integer :: i, j
        do i=1,(n+1)/2
            z = cos(pi*(real(i,dp)-0.25_dp)/(real(n,dp)+0.5_dp))
            do
                pn1=1.0_dp
                pn=0.0_dp
                do j=1,n
                    pn2=pn
                    pn=pn1
                    pn1=((2.0_dp*real(j,dp)-1.0_dp)*z*pn-real(j-1,dp)*pn2)/real(j,dp)
                end do
                pp=real(n,dp)*(z*pn1-pn)/(z*z-1.0_dp)
                zold=z
                z=z-pn1/pp
                if (abs(z-zold)<8.0_dp*epsilon(1.0_dp)) exit
            end do
            weight=2.0_dp/((1.0_dp-z*z)*pp*pp)
            x(i)=-z
            x(n+1-i)=z
            w(i)=weight
            w(n+1-i)=weight
        end do
    end subroutine gauss_legendre

    pure logical function valid_alpha(a)
        real(dp), intent(in) :: a     !! familywise significance threshold
        valid_alpha = ieee_is_finite(a) .and. a > 0.0_dp .and. a < 1.0_dp
    end function valid_alpha

end module statsmodels_multicomp
