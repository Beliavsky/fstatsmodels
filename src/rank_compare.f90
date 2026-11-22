! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.stats.nonparametric rank comparison.
! Brunner-Munzel / relative-effect inference for two independent samples.
! Ties receive half weight. Sample inputs are sorted in O(n log n) time.
module statsmodels_rank_compare
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_student_t, only : t_cdf, t_sf, t_ppf
    use scifort_normal, only : normal_cdf, normal_sf, normal_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: rank_compare_results, rank_prob_test_results, rank_tost_results
    public :: rank_compare_2indep, rank_compare_2ordinal, brunner_munzel
    public :: samplesize_rank_compare_onetail, power_rank_compare_onetail
    public :: rank_samplesize_results, rank_power_results

    type :: rank_prob_test_results
        real(dp) :: statistic = 0.0_dp  !! Test statistic for H0: P = null_value
        real(dp) :: pvalue = 1.0_dp    !! One- or two-sided tail probability
        real(dp) :: df = 0.0_dp        !! Welch-Satterthwaite df (0 for normal)
        integer :: status = 1         !! 0 = success
        character(len=12) :: distribution = 't' !! 't' or 'normal'
        character(len=160) :: message = 'Not evaluated' !! Explanation on failure
    end type rank_prob_test_results

    type :: rank_tost_results
        type(rank_prob_test_results) :: lower_test !! H1: P > low
        type(rank_prob_test_results) :: upper_test !! H1: P < upp
        real(dp) :: statistic = 0.0_dp              !! Statistic of the larger p-value
        real(dp) :: pvalue = 1.0_dp                 !! max(lower_pvalue, upper_pvalue)
        integer :: status = 1                      !! 0 if both tests valid
    end type rank_tost_results

    type :: rank_compare_results
        real(dp) :: prob1 = 0.0_dp            !! P(X1>X2) + 0.5 P(X1=X2)
        real(dp) :: prob2 = 0.0_dp            !! Complementary probability
        real(dp) :: somersd1 = 0.0_dp         !! 2*prob1 - 1
        real(dp) :: somersd2 = 0.0_dp         !! 2*prob2 - 1
        real(dp) :: var1 = 0.0_dp             !! Estimated variance of X1 placements
        real(dp) :: var2 = 0.0_dp             !! Estimated variance of X2 placements
        real(dp) :: var_prob = 0.0_dp         !! Variance of relative effect estimate
        real(dp) :: var = 0.0_dp              !! nobs*var_prob, statsmodels convention
        real(dp) :: df = 0.0_dp               !! Welch-Satterthwaite df
        real(dp) :: statistic = 0.0_dp        !! Brunner-Munzel statistic
        real(dp) :: pvalue = 1.0_dp           !! Two-sided p-value
        real(dp) :: s1 = 0.0_dp               !! Pooled-rank adjusted sample variance
        real(dp) :: s2 = 0.0_dp               !! Pooled-rank adjusted sample variance
        real(dp) :: mean1 = 0.0_dp            !! Mean pooled midrank in sample 1
        real(dp) :: mean2 = 0.0_dp            !! Mean pooled midrank in sample 2
        integer :: nobs1 = 0                  !! First sample size
        integer :: nobs2 = 0                  !! Second sample size
        integer :: nobs = 0                   !! Combined sample size
        logical :: use_t = .true.             !! Student t if true, normal if false
        integer :: status = 1                 !! 0=success, 1=invalid, 2=zero variance
        character(len=160) :: message = 'Not evaluated' !! Diagnostic text
    contains
        procedure :: test_prob_superior => rank_test_prob_superior
        procedure :: conf_int => rank_conf_int
        procedure :: tost_prob_superior => rank_tost_prob_superior
        procedure :: somersd_conf_int => rank_somersd_conf_int
    end type rank_compare_results

    ! Public counterparts to statsmodels' SamplesizeRankCompareResult and an
    ! additional inverse-power calculation. Fractional sizes are intentional:
    ! statsmodels returns unrounded expected sample sizes.
    type :: rank_samplesize_results
        real(dp) :: nobs_total = 0.0_dp       !! Required total observations, not rounded
        real(dp) :: nobs_treat = 0.0_dp       !! Treatment allocation, not rounded
        real(dp) :: nobs_ref = 0.0_dp         !! Reference allocation, not rounded
        real(dp) :: relative_effect = 0.0_dp  !! statsmodels' sample-size effect convention
        real(dp) :: power = 0.0_dp            !! Target power
        real(dp) :: alpha = 0.0_dp            !! Nominal type-I error probability
        integer :: status = 1                 !! 0=OK; 1=invalid; 2=no effect; 3=wrong direction
        character(len=160) :: message = 'Not evaluated'
    end type rank_samplesize_results

    type :: rank_power_results
        real(dp) :: power = 0.0_dp            !! Achievable asymptotic power
        real(dp) :: nobs_total = 0.0_dp       !! Proposed combined sample size
        real(dp) :: nobs_treat = 0.0_dp       !! Proposed treatment allocation
        real(dp) :: nobs_ref = 0.0_dp         !! Proposed reference allocation
        real(dp) :: relative_effect = 0.0_dp  !! statsmodels' sample-size effect convention
        real(dp) :: alpha = 0.0_dp            !! Nominal type-I error probability
        integer :: status = 1                 !! 0=OK; 1=invalid; 2=no effect; 3=wrong direction
        character(len=160) :: message = 'Not evaluated'
    end type rank_power_results

    type, private :: rank_size_components
        real(dp) :: relative_effect = 0.0_dp
        real(dp) :: sd_overall = 0.0_dp
        real(dp) :: var_treat = 0.0_dp
        real(dp) :: var_ref = 0.0_dp
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
    end type rank_size_components

contains

    function samplesize_rank_compare_onetail(synthetic_sample, reference_sample, &
            alpha, power, nobs_ratio, alternative) result(out)
        !! Happ-Bathke-Brunner (2019) sample size for the Mann-Whitney U test.
        !! Reproduces the statsmodels 0.15 source formula, including pooled
        !! midranks, tie correction and unrounded (real-valued) group sizes.
        real(dp), intent(in) :: synthetic_sample(:) !! Hypothetical treatment observations
        real(dp), intent(in) :: reference_sample(:) !! Reference/control observations
        real(dp), intent(in) :: alpha               !! Significance level, 0 < alpha < 1
        real(dp), intent(in) :: power               !! Desired power, 0 < power < 1
        real(dp), intent(in), optional :: nobs_ratio !! nref/ntreat, default 1
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        type(rank_samplesize_results) :: out
        type(rank_size_components) :: stats
        real(dp) :: ratio, p_ref, v, zcrit, zpower, delta, numerator

        out%alpha = alpha
        out%power = power
        out%message = 'alpha and power must be finite and strictly between 0 and 1'
        if (.not. ieee_is_finite(alpha) .or. .not. ieee_is_finite(power)) return
        if (alpha <= 0.0_dp .or. alpha >= 1.0_dp .or. power <= 0.0_dp .or. power >= 1.0_dp) return
        ratio = 1.0_dp
        if (present(nobs_ratio)) ratio = nobs_ratio
        out%message = 'nobs_ratio (reference/treatment) must be positive and finite'
        if (.not. ieee_is_finite(ratio)) return
        if (ratio <= 0.0_dp) return

        stats = compute_rank_size_components(synthetic_sample, reference_sample, alternative)
        out%relative_effect = stats%relative_effect
        out%status = stats%status
        out%message = stats%message
        if (stats%status /= 0) return

        p_ref = 1.0_dp-1.0_dp/(1.0_dp+ratio)
        out%message = 'nobs_ratio is outside the supported numerical range'
        out%status = 1
        if (p_ref <= 0.0_dp .or. p_ref >= 1.0_dp) return
        zcrit = normal_ppf(1.0_dp-alpha)
        if (.not. present(alternative)) then
            zcrit = normal_ppf(1.0_dp-alpha/2.0_dp)
        else if (trim(adjustl(alternative)) == 'two-sided') then
            zcrit = normal_ppf(1.0_dp-alpha/2.0_dp)
        end if
        zpower = normal_ppf(power)
        v = sqrt(p_ref*stats%var_treat + (1.0_dp-p_ref)*stats%var_ref)
        delta = stats%relative_effect - 0.5_dp + 1.0e-12_dp
        numerator = stats%sd_overall*zcrit + v*zpower
        out%nobs_total = numerator**2/(p_ref*(1.0_dp-p_ref)*delta**2)
        out%nobs_treat = out%nobs_total*(1.0_dp-p_ref)
        out%nobs_ref = out%nobs_total*p_ref
        out%message = 'Calculated sample size is not finite'
        if (.not. ieee_is_finite(out%nobs_total)) return
        out%status = 0
        out%message = 'OK'
    end function samplesize_rank_compare_onetail

    function power_rank_compare_onetail(synthetic_sample, reference_sample, &
            nobs_total, alpha, nobs_ratio, alternative) result(out)
        !! Invert the same one-tail normal approximation for target total size.
        !! This companion API extends statsmodels; it is NOT a Python API alias.
        real(dp), intent(in) :: synthetic_sample(:) !! Hypothetical treatment observations
        real(dp), intent(in) :: reference_sample(:) !! Reference/control observations
        real(dp), intent(in) :: nobs_total           !! Proposed total count (can be fractional)
        real(dp), intent(in) :: alpha                !! Significance level, 0 < alpha < 1
        real(dp), intent(in), optional :: nobs_ratio !! nref/ntreat, default 1
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        type(rank_power_results) :: out
        type(rank_size_components) :: stats
        real(dp) :: ratio, p_ref, v, zcrit, term, delta

        out%alpha = alpha
        out%nobs_total = nobs_total
        out%message = 'alpha must be in (0,1), total size positive, all finite'
        if (.not. ieee_is_finite(alpha) .or. .not. ieee_is_finite(nobs_total)) return
        if (alpha <= 0.0_dp .or. alpha >= 1.0_dp .or. nobs_total <= 0.0_dp) return
        ratio = 1.0_dp
        if (present(nobs_ratio)) ratio = nobs_ratio
        out%message = 'nobs_ratio (reference/treatment) must be positive and finite'
        if (.not. ieee_is_finite(ratio)) return
        if (ratio <= 0.0_dp) return

        stats = compute_rank_size_components(synthetic_sample, reference_sample, alternative)
        out%relative_effect = stats%relative_effect
        out%status = stats%status
        out%message = stats%message
        if (stats%status /= 0) return

        p_ref = 1.0_dp-1.0_dp/(1.0_dp+ratio)
        out%message = 'nobs_ratio is outside the supported numerical range'
        out%status = 1
        if (p_ref <= 0.0_dp .or. p_ref >= 1.0_dp) return
        out%nobs_treat = nobs_total*(1.0_dp-p_ref)
        out%nobs_ref = nobs_total*p_ref
        zcrit = normal_ppf(1.0_dp-alpha)
        if (.not. present(alternative)) then
            zcrit = normal_ppf(1.0_dp-alpha/2.0_dp)
        else if (trim(adjustl(alternative)) == 'two-sided') then
            zcrit = normal_ppf(1.0_dp-alpha/2.0_dp)
        end if
        v = sqrt(p_ref*stats%var_treat + (1.0_dp-p_ref)*stats%var_ref)
        delta = abs(stats%relative_effect-0.5_dp+1.0e-12_dp)
        term = sqrt(nobs_total*p_ref*(1.0_dp-p_ref))*delta - stats%sd_overall*zcrit
        if (v > 0.0_dp) then
            out%power = normal_cdf(term/v)
        else if (term > 0.0_dp) then
            out%power = 1.0_dp
        else if (term < 0.0_dp) then
            out%power = 0.0_dp
        else
            out%power = 0.5_dp
        end if
        out%status = 0
        out%message = 'OK'
    end function power_rank_compare_onetail

    function compute_rank_size_components(treatment, reference, alternative) result(out)
        !! Sample-size-specific placements and pooled midranks; O(N log N).
        !! Keep separate from rank_compare_2indep: that API requires n>=2 and
        !! nonzero Brunner-Munzel variance, which sample-size planning does not.
        real(dp), intent(in) :: treatment(:)       !! Treatment pilot data
        real(dp), intent(in) :: reference(:)       !! Reference pilot data
        character(len=*), intent(in), optional :: alternative !! Alternative hypothesis
        type(rank_size_components) :: out
        real(dp), allocatable :: xt(:), xr(:), pt(:), pr(:)
        real(dp) :: nt, nr, n, rank_mid, rank_center, ss, mean_t, mean_r
        integer :: i, l1, u1, l2, u2
        character(len=:), allocatable :: alt

        alt = 'two-sided'
        if (present(alternative)) alt = trim(adjustl(alternative))
        out%message = 'alternative must be two-sided, larger, or smaller'
        if (alt /= 'two-sided' .and. alt /= 'larger' .and. alt /= 'smaller') return
        out%message = 'Both samples must contain at least one observation'
        if (size(treatment) < 1 .or. size(reference) < 1) return
        out%message = 'Both samples must contain only finite observations'
        if (.not. all(ieee_is_finite(treatment))) return
        if (.not. all(ieee_is_finite(reference))) return

        nt = real(size(treatment),dp)
        nr = real(size(reference),dp)
        n = nt+nr
        xt = treatment
        xr = reference
        call sort_ascending(xt)
        call sort_ascending(xr)
        allocate(pt(size(treatment)), pr(size(reference)))
        ss = 0.0_dp
        rank_center = (n+1.0_dp)*0.5_dp
        do i=1,size(treatment)
            l1=lower_bound(xt,treatment(i))
            u1=upper_bound(xt,treatment(i))
            l2=lower_bound(xr,treatment(i))
            u2=upper_bound(xr,treatment(i))
            pt(i)=real(l2-1,dp) + 0.5_dp*real(u2-l2,dp)
            rank_mid=real(l1+l2-2,dp) + 0.5_dp*real(u1-l1+u2-l2+1,dp)
            ss=ss+(rank_mid-rank_center)**2
        end do
        do i=1,size(reference)
            l1=lower_bound(xt,reference(i))
            u1=upper_bound(xt,reference(i))
            l2=lower_bound(xr,reference(i))
            u2=upper_bound(xr,reference(i))
            pr(i)=real(l1-1,dp) + 0.5_dp*real(u1-l1,dp)
            rank_mid=real(l1+l2-2,dp) + 0.5_dp*real(u1-l1+u2-l2+1,dp)
            ss=ss+(rank_mid-rank_center)**2
        end do
        mean_t=sum(pt)/nt
        mean_r=sum(pr)/nr
        ! Match statsmodels' original formula. For unequal pilot sample sizes
        ! its estimated effect is not exactly P(treatment > reference)+0.5P(tie).
        out%relative_effect = (mean_t-mean_r)/n + 0.5_dp
        out%message = 'Relative effect is effectively 0.5; no sample size is identifiable'
        if (abs(out%relative_effect-0.5_dp) <= 1.005e-3_dp) then
            out%status = 2
            return
        end if
        out%message = 'The direction of the alternative contradicts the pilot relative effect'
        if (out%relative_effect < 0.5_dp .and. alt == 'larger') then
            out%status = 3
            return
        end if
        if (out%relative_effect > 0.5_dp .and. alt == 'smaller') then
            out%status = 3
            return
        end if
        out%sd_overall = sqrt(ss/(n**3))
        out%var_treat = sum((pt-mean_t)**2)/(nt*nr**2)
        out%var_ref = sum((pr-mean_r)**2)/(nr*nt**2)
        out%status=0
        out%message='OK'
    end function compute_rank_size_components

    function rank_compare_2indep(x1, x2, use_t) result(fit)
        !! Brunner-Munzel two-independent-sample comparison with midrank ties.
        real(dp), intent(in) :: x1(:)    !! First sample, finite, n1 >= 2
        real(dp), intent(in) :: x2(:)    !! Second sample, finite, n2 >= 2
        logical, intent(in), optional :: use_t !! Use t instead of normal (default true)
        type(rank_compare_results) :: fit
        real(dp), allocatable :: sorted1(:), sorted2(:), placements1(:), placements2(:)
        integer :: n1, n2, i, n_less, n_equal
        real(dp) :: a, b, n1r, n2r

        n1 = size(x1)
        n2 = size(x2)
        fit%nobs1 = n1
        fit%nobs2 = n2
        fit%nobs = n1 + n2
        if (present(use_t)) fit%use_t = use_t
        fit%message = 'Both samples must have at least two observations'
        if (n1 < 2 .or. n2 < 2) return
        fit%message = 'Samples must contain finite observations'
        if (.not. all(ieee_is_finite(x1)) .or. .not. all(ieee_is_finite(x2))) return

        sorted1 = x1
        sorted2 = x2
        call sort_ascending(sorted1)
        call sort_ascending(sorted2)
        allocate(placements1(n1), placements2(n2))
        n1r = real(n1,dp)
        n2r = real(n2,dp)
        do i = 1, n1
            n_less = lower_bound(sorted2, x1(i)) - 1
            n_equal = upper_bound(sorted2, x1(i)) - n_less - 1
            placements1(i) = (real(n_less,dp) + 0.5_dp*real(n_equal,dp))/n2r
        end do
        do i = 1, n2
            n_less = lower_bound(sorted1, x2(i)) - 1
            n_equal = upper_bound(sorted1, x2(i)) - n_less - 1
            placements2(i) = (real(n_less,dp) + 0.5_dp*real(n_equal,dp))/n1r
        end do
        fit%prob1 = sum(placements1)/n1r
        fit%prob2 = sum(placements2)/n2r
        ! Avoid subtracting two nearly equal second moments.
        a = sum((placements1-fit%prob1)**2)/real(n1-1,dp)
        b = sum((placements2-fit%prob2)**2)/real(n2-1,dp)
        fit%mean1 = 0.5_dp*(n1r+1.0_dp) + n2r*fit%prob1
        fit%mean2 = 0.5_dp*(n2r+1.0_dp) + n1r*fit%prob2
        fit%s1 = a*n2r*n2r
        fit%s2 = b*n1r*n1r
        call finish_rank(fit,a,b)
    end function rank_compare_2indep

    function brunner_munzel(x1, x2, use_t) result(fit)
        !! Alias returning the rank-comparison result and confidence-interval API.
        real(dp), intent(in) :: x1(:)    !! First sample
        real(dp), intent(in) :: x2(:)    !! Second sample
        logical, intent(in), optional :: use_t !! Student-t approximation by default
        type(rank_compare_results) :: fit
        fit = rank_compare_2indep(x1, x2, use_t)
    end function brunner_munzel

    function rank_compare_2ordinal(count1, count2, ddof, use_t) result(fit)
        !! Rank comparison from ordered category frequency counts.
        integer, intent(in) :: count1(:)   !! First sample counts, ascending categories
        integer, intent(in) :: count2(:)   !! Second sample counts, matching categories
        integer, intent(in), optional :: ddof !! Variance ddof, default 1
        logical, intent(in), optional :: use_t !! Use Student-t (default true)
        type(rank_compare_results) :: fit
        integer :: k, j, d
        real(dp) :: n1, n2, before1, before2, f1, f2, mid1, mid2
        real(dp) :: q11, q22, a, b

        k = size(count1)
        fit%message = 'Ordinal counts must have the same positive number of categories'
        if (k < 1 .or. size(count2) /= k) return
        fit%message = 'Ordinal counts must be nonnegative'
        if (any(count1 < 0) .or. any(count2 < 0)) return
        fit%nobs1 = sum(count1)
        fit%nobs2 = sum(count2)
        fit%nobs = fit%nobs1+fit%nobs2
        if (present(use_t)) fit%use_t = use_t
        d = 1
        if (present(ddof)) d = ddof
        fit%message = 'Each sample size must exceed max(ddof,1), and ddof >= 0'
        if (d < 0 .or. fit%nobs1 <= max(d,1) .or. fit%nobs2 <= max(d,1)) return
        n1 = real(fit%nobs1,dp)
        n2 = real(fit%nobs2,dp)
        before1 = 0.0_dp
        before2 = 0.0_dp
        fit%prob1 = 0.0_dp
        fit%prob2 = 0.0_dp
        q11 = 0.0_dp
        q22 = 0.0_dp
        do j = 1, k
            f1 = real(count1(j),dp)/n1
            f2 = real(count2(j),dp)/n2
            mid1 = before1 + 0.5_dp*f1
            mid2 = before2 + 0.5_dp*f2
            fit%prob1 = fit%prob1 + f1*mid2
            fit%prob2 = fit%prob2 + f2*mid1
            q11 = q11 + f1*mid2*mid2
            q22 = q22 + f2*mid1*mid1
            before1 = before1 + f1
            before2 = before2 + f2
        end do
        ! statsmodels computes the population placement variance and then
        ! applies 1/(n-ddof). Store unbiased placement variances for ddof=1.
        a = max(0.0_dp, q11-fit%prob1**2)*n1/(n1-real(d,dp))
        b = max(0.0_dp, q22-fit%prob2**2)*n2/(n2-real(d,dp))
        fit%mean1 = 0.5_dp*(n1+1.0_dp) + n2*fit%prob1
        fit%mean2 = 0.5_dp*(n2+1.0_dp) + n1*fit%prob2
        fit%s1 = a*n2*n2
        fit%s2 = b*n1*n1
        call finish_rank(fit,a,b)
        ! The ordinal statsmodels result stores population placement variances,
        ! whereas rank_compare_2indep stores ddof=1 placement variances.
        ! Its probability variance still uses the requested ddof correction.
        fit%var1 = max(0.0_dp, q11-fit%prob1**2)
        fit%var2 = max(0.0_dp, q22-fit%prob2**2)
    end function rank_compare_2ordinal

    subroutine finish_rank(fit, a, b)
        type(rank_compare_results), intent(inout) :: fit !! Result under construction
        real(dp), intent(in) :: a  !! Variance of placement scores for sample 1
        real(dp), intent(in) :: b  !! Variance of placement scores for sample 2
        real(dp) :: n1, n2, v1, v2, denom
        n1 = real(fit%nobs1,dp)
        n2 = real(fit%nobs2,dp)
        fit%var1 = a
        fit%var2 = b
        fit%somersd1 = 2.0_dp*fit%prob1-1.0_dp
        fit%somersd2 = 2.0_dp*fit%prob2-1.0_dp
        v1 = a/n1
        v2 = b/n2
        fit%var_prob = v1+v2
        fit%var = real(fit%nobs,dp)*fit%var_prob
        fit%message = 'Placement variances are zero; test is undefined'
        if (.not. ieee_is_finite(fit%var_prob) .or. fit%var_prob <= tiny(1.0_dp)) then
            fit%status = 2
            return
        end if
        denom = v1*v1/real(fit%nobs1-1,dp) + v2*v2/real(fit%nobs2-1,dp)
        if (denom <= tiny(1.0_dp)) then
            fit%status = 2
            return
        end if
        fit%df = fit%var_prob**2/denom
        fit%statistic = (fit%prob1-0.5_dp)/sqrt(fit%var_prob)
        if (fit%use_t) then
            fit%pvalue = min(1.0_dp,2.0_dp*t_sf(abs(fit%statistic),fit%df))
        else
            fit%pvalue = min(1.0_dp,2.0_dp*normal_sf(abs(fit%statistic)))
        end if
        fit%status = 0
        fit%message = 'OK'
    end subroutine finish_rank

    function rank_test_prob_superior(self, value, alternative) result(out)
        !! One- or two-sided test for P(X1>X2)+0.5P(tie) == value.
        class(rank_compare_results), intent(in) :: self !! Fitted rank comparison
        real(dp), intent(in), optional :: value !! Null probability (default 0.5)
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        type(rank_prob_test_results) :: out
        real(dp) :: p0
        character(len=:), allocatable :: alt
        out%message = 'Rank comparison has not succeeded'
        if (self%status /= 0) return
        p0 = 0.5_dp
        if (present(value)) p0 = value
        out%message = 'Null probability must lie in [0,1]'
        if (.not.ieee_is_finite(p0)) return
        if (p0<0.0_dp .or. p0>1.0_dp) return
        alt = 'two-sided'
        if (present(alternative)) alt = trim(adjustl(alternative))
        out%message = 'alternative must be two-sided, larger or smaller'
        if (alt /= 'two-sided' .and. alt /= 'larger' .and. alt /= 'smaller') return
        out%statistic = (self%prob1-p0)/sqrt(self%var_prob)
        out%df = self%df
        if (self%use_t) then
            out%distribution = 't'
            select case(alt)
            case('two-sided')
                out%pvalue = min(1.0_dp,2.0_dp*t_sf(abs(out%statistic),self%df))
            case('larger')
                out%pvalue = t_sf(out%statistic,self%df)
            case('smaller')
                out%pvalue = t_cdf(out%statistic,self%df)
            end select
        else
            out%distribution = 'normal'
            select case(alt)
            case('two-sided')
                out%pvalue = min(1.0_dp,2.0_dp*normal_sf(abs(out%statistic)))
            case('larger')
                out%pvalue = normal_sf(out%statistic)
            case('smaller')
                out%pvalue = normal_cdf(out%statistic)
            end select
        end if
        out%message = 'OK'
        out%status = 0
    end function rank_test_prob_superior

    function rank_conf_int(self, alpha, value, alternative) result(interval)
        !! Confidence limits for P - value (one-sided bounds are infinite).
        class(rank_compare_results), intent(in) :: self !! Fitted comparison
        real(dp), intent(in), optional :: alpha !! Test significance level (default 0.05)
        real(dp), intent(in), optional :: value !! Shift applied to P (default 0)
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        real(dp) :: interval(2) !! Lower and upper confidence limits
        real(dp) :: a, shift, crit, std, q
        character(len=:), allocatable :: alt
        interval = ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status /= 0) return
        a=0.05_dp
        shift=0.0_dp
        if (present(alpha)) a=alpha
        if (present(value)) shift=value
        if (.not.ieee_is_finite(a) .or. .not.ieee_is_finite(shift)) return
        if (a<=0.0_dp .or. a>=1.0_dp) return
        alt='two-sided'
        if (present(alternative)) alt=trim(adjustl(alternative))
        if (alt/='two-sided' .and. alt/='larger' .and. alt/='smaller') return
        q=1.0_dp-a
        if (alt=='two-sided') q=1.0_dp-0.5_dp*a
        if (self%use_t) then
            crit=t_ppf(q,self%df)
        else
            crit=normal_ppf(q)
        end if
        std=sqrt(self%var_prob)
        interval=[self%prob1-shift-crit*std, self%prob1-shift+crit*std]
        if (alt=='larger') interval(2)=ieee_value(0.0_dp,ieee_positive_inf)
        if (alt=='smaller') interval(1)=-ieee_value(0.0_dp,ieee_positive_inf)
    end function rank_conf_int

    function rank_somersd_conf_int(self, alpha) result(interval)
        !! Confidence interval for Somers' D = 2*P - 1.
        class(rank_compare_results), intent(in) :: self !! Fitted comparison
        real(dp), intent(in), optional :: alpha !! Significance level
        real(dp) :: interval(2) !! Lower and upper confidence bounds
        interval=2.0_dp*self%conf_int(alpha=alpha)-1.0_dp
    end function rank_somersd_conf_int

    function rank_tost_prob_superior(self, low, upp) result(out)
        !! Equivalence (TOST) test for the relative-effect probability.
        class(rank_compare_results), intent(in) :: self !! Fitted comparison
        real(dp), intent(in) :: low !! Lower equivalence margin
        real(dp), intent(in) :: upp !! Upper equivalence margin
        type(rank_tost_results) :: out
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp)) return
        if (low<0.0_dp .or. upp>1.0_dp .or. low>=upp) return
        out%lower_test = self%test_prob_superior(low,'larger')
        out%upper_test = self%test_prob_superior(upp,'smaller')
        if (out%lower_test%status/=0 .or. out%upper_test%status/=0) return
        if (out%lower_test%pvalue >= out%upper_test%pvalue) then
            out%pvalue=out%lower_test%pvalue
            out%statistic=out%lower_test%statistic
        else
            out%pvalue=out%upper_test%pvalue
            out%statistic=out%upper_test%statistic
        end if
        out%status=0
    end function rank_tost_prob_superior

    integer function lower_bound(x,value) result(k)
        !! First 1-based index with x(k)>=value; size+1 when absent.
        real(dp), intent(in) :: x(:)    !! Ascending sorted values
        real(dp), intent(in) :: value   !! Search value
        integer :: lo,hi,mid
        lo=1
        hi=size(x)+1
        do while(lo<hi)
            mid=lo+(hi-lo)/2
            if (x(mid)<value) then
                lo=mid+1
            else
                hi=mid
            end if
        end do
        k=lo
    end function lower_bound

    integer function upper_bound(x,value) result(k)
        !! First 1-based index with x(k)>value; size+1 when absent.
        real(dp), intent(in) :: x(:)    !! Ascending sorted values
        real(dp), intent(in) :: value   !! Search value
        integer :: lo,hi,mid
        lo=1
        hi=size(x)+1
        do while(lo<hi)
            mid=lo+(hi-lo)/2
            if (x(mid)<=value) then
                lo=mid+1
            else
                hi=mid
            end if
        end do
        k=lo
    end function upper_bound

    subroutine sort_ascending(x)
        !! Allocate one scratch array and use O(n log n) merge sort.
        real(dp), intent(inout) :: x(:) !! Array sorted in place
        real(dp), allocatable :: tmp(:)
        allocate(tmp(size(x)))
        call merge_sort(x,tmp,1,size(x))
    end subroutine sort_ascending

    recursive subroutine merge_sort(x,tmp,lo,hi)
        real(dp), intent(inout) :: x(:) !! Values to sort
        real(dp), intent(inout) :: tmp(:) !! Merge workspace
        integer, intent(in) :: lo !! First index
        integer, intent(in) :: hi !! Last index
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call merge_sort(x,tmp,lo,mid)
        call merge_sort(x,tmp,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                tmp(k)=x(j)
                j=j+1
            else if (j>hi) then
                tmp(k)=x(i)
                i=i+1
            else if (x(i)<=x(j)) then
                tmp(k)=x(i)
                i=i+1
            else
                tmp(k)=x(j)
                j=j+1
            end if
        end do
        x(lo:hi)=tmp(lo:hi)
    end subroutine merge_sort
end module statsmodels_rank_compare
