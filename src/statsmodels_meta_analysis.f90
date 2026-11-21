! SPDX-License-Identifier: MIT
! Meta-analysis pooling and effect sizes from statsmodels.stats.meta_analysis.
! Independent Fortran 2008 implementation, with no external dependencies.
module statsmodels_meta_analysis
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: tiny_sum = 1.0e-300_dp
    real(dp), parameter :: sqrt_two = 1.4142135623730950488_dp

    public :: meta_analysis_results, meta_effects, combine_effects, effectsize_smd, effectsize_2proportions

    type :: meta_effects
        !! Arrays of individual study effect sizes and within-study variances.
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp), allocatable :: effect(:)
        real(dp), allocatable :: variance(:)
    end type meta_effects

    type :: meta_analysis_results
        !! Statsmodels-style fixed/random-effects meta-analysis summary.
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
        character(len=12) :: method_re = ''
        integer :: k = 0
        integer :: df = 0
        integer :: tau_iterations = 0
        logical :: tau_converged = .false.
        logical :: use_t = .false.
        real(dp) :: alpha = 0.05_dp
        real(dp) :: tau2 = 0.0_dp
        real(dp) :: q = 0.0_dp
        real(dp) :: q_re = 0.0_dp
        real(dp) :: pvalue_q = 0.0_dp
        real(dp) :: i2 = 0.0_dp
        real(dp) :: h2 = 0.0_dp
        real(dp) :: mean_effect_fe = 0.0_dp
        real(dp) :: mean_effect_re = 0.0_dp
        real(dp) :: var_eff_w_fe = 0.0_dp
        real(dp) :: var_eff_w_re = 0.0_dp
        real(dp) :: sd_eff_w_fe = 0.0_dp
        real(dp) :: sd_eff_w_re = 0.0_dp
        real(dp) :: scale_hksj_fe = 0.0_dp
        real(dp) :: scale_hksj_re = 0.0_dp
        real(dp) :: var_hksj_fe = 0.0_dp
        real(dp) :: var_hksj_re = 0.0_dp
        real(dp) :: ci_fe(2) = 0.0_dp
        real(dp) :: ci_re(2) = 0.0_dp
        real(dp) :: ci_hksj_fe(2) = 0.0_dp
        real(dp) :: ci_hksj_re(2) = 0.0_dp
        real(dp), allocatable :: effect(:)
        real(dp), allocatable :: variance(:)
        real(dp), allocatable :: weights_fe(:)
        real(dp), allocatable :: weights_re(:)
        real(dp), allocatable :: weights_rel_fe(:)
        real(dp), allocatable :: weights_rel_re(:)
    end type meta_analysis_results

contains

    function combine_effects(effect, variance, method_re, alpha, use_t, atol, maxiter, truncate_dl) result(res)
        !! Compute fixed/random effects, Cochran's Q, HKSJ intervals, and study weights.
        !! DL defaults to raw statsmodels tau2 (possibly negative); truncate_dl opts into max(0,tau2).
        real(dp), intent(in) :: effect(:)                !! Study effects (k)
        real(dp), intent(in) :: variance(:)              !! Strictly positive within-study variances (k)
        character(len=*), intent(in), optional :: method_re  !! pm/iterated (default), or dl/chi2
        real(dp), intent(in), optional :: alpha          !! Tail probability (default 0.05)
        logical, intent(in), optional :: use_t           !! Student-t quantiles with k-1 df (default false)
        real(dp), intent(in), optional :: atol           !! PM absolute tolerance (default 1e-5)
        integer, intent(in), optional :: maxiter         !! PM maximum iterations (default 50)
        logical, intent(in), optional :: truncate_dl     !! Truncate DL tau2 at zero (default false)
        type(meta_analysis_results) :: res
        integer :: k, iter, niter
        real(dp) :: tol, sw, c, den, ee, delta, q_iter, mu_iter, crit
        real(dp) :: sw_re, scale, df_real
        real(dp), allocatable :: w(:), residual2(:)
        logical :: truncate
        character(len=:), allocatable :: meth

        k = size(effect)
        res%k = k
        res%df = k - 1
        res%alpha = 0.05_dp
        if (present(alpha)) res%alpha = alpha
        if (present(use_t)) res%use_t = use_t
        tol = 1.0e-5_dp
        if (present(atol)) tol = atol
        niter = 50
        if (present(maxiter)) niter = maxiter
        truncate = .false.
        if (present(truncate_dl)) truncate = truncate_dl
        meth = 'pm'
        if (present(method_re)) meth = lower_ascii(trim(adjustl(method_re)))
        if (meth == 'iterated') meth = 'pm'
        if (meth == 'chi2') meth = 'dl'
        res%method_re = meth
        if (meth /= 'pm' .and. meth /= 'dl') then
            res%message = 'method_re must be pm, iterated, dl or chi2'
            return
        end if
        if (k < 2 .or. size(variance) /= k) then
            res%message = 'At least two studies with matching effect/variance arrays required'
            return
        end if
        if (.not. all(ieee_is_finite(effect)) .or. .not. all(ieee_is_finite(variance))) then
            res%message = 'Effects and variances must all be finite'
            return
        end if
        if (any(variance <= 0.0_dp) .or. .not. ieee_is_finite(res%alpha)) then
            res%message = 'Variances must be positive, alpha finite'
            return
        end if
        if (res%alpha <= 0.0_dp .or. res%alpha >= 1.0_dp .or. .not. ieee_is_finite(tol)) then
            res%message = 'alpha must be in (0,1), tolerance finite'
            return
        end if
        if (tol <= 0.0_dp .or. niter < 1) then
            res%message = 'atol and maxiter must be positive'
            return
        end if
        allocate(res%effect(k),res%variance(k),res%weights_fe(k),res%weights_re(k), &
            res%weights_rel_fe(k),res%weights_rel_re(k),w(k),residual2(k))
        res%effect = effect
        res%variance = variance
        res%weights_fe = 1.0_dp / variance
        sw = sum(res%weights_fe)
        if (.not. ieee_is_finite(sw) .or. sw <= 0.0_dp) then
            res%message = 'Non-finite total inverse-variance weight'
            return
        end if
        res%weights_rel_fe = res%weights_fe / sw
        res%mean_effect_fe = dot_product(res%weights_rel_fe,effect)
        residual2 = (effect - res%mean_effect_fe)**2
        res%q = dot_product(res%weights_fe,residual2)
        df_real = real(res%df, dp)
        res%h2 = res%q / df_real
        if (res%q > 0.0_dp) res%i2 = max(0.0_dp,(res%q-df_real)/res%q)
        res%pvalue_q = regularized_gamma_q(0.5_dp*df_real,0.5_dp*res%q)
        res%var_eff_w_fe = 1.0_dp / sw
        res%sd_eff_w_fe = sqrt(res%var_eff_w_fe)
        res%scale_hksj_fe = res%q / df_real
        res%var_hksj_fe = res%scale_hksj_fe * res%var_eff_w_fe

        if (meth == 'dl') then
            c = sw - dot_product(res%weights_fe,res%weights_fe)/sw
            if (c <= tiny_sum .or. .not. ieee_is_finite(c)) then
                res%message = 'Insufficient independent inverse-variance weights'
                return
            end if
            res%tau2 = (res%q-df_real)/c
            if (truncate) res%tau2 = max(0.0_dp,res%tau2)
            res%tau_converged = .true.
        else
            res%tau2 = 0.0_dp
            res%tau_converged = .false.
            do iter=1,niter
                res%tau_iterations = iter
                w = 1.0_dp/(variance + res%tau2)
                mu_iter = dot_product(w,effect)/sum(w)
                residual2 = (effect-mu_iter)**2
                q_iter = dot_product(w,residual2)
                ee = q_iter - df_real
                if (ee < 0.0_dp) then
                    ! Paule-Mandel boundary root: no positive heterogeneity variance.
                    res%tau2 = 0.0_dp
                    res%tau_converged = .true.
                    exit
                end if
                if (abs(ee) <= tol) then
                    res%tau_converged = .true.
                    exit
                end if
                den = dot_product(w*w,residual2)
                if (den <= tiny_sum .or. .not. ieee_is_finite(den)) exit
                delta = ee / den
                if (.not. ieee_is_finite(delta)) exit
                res%tau2 = res%tau2 + delta
                if (.not. ieee_is_finite(res%tau2)) exit
            end do
            if (.not. res%tau_converged) then
                res%status = 2
                res%message = 'Paule-Mandel solver did not converge; results contain its last iterate'
            end if
        end if
        if (.not. ieee_is_finite(res%tau2) .or. any(variance + res%tau2 <= 0.0_dp)) then
            res%status = 3
            res%message = 'DL tau2 makes some random-effects variances nonpositive; use truncate_dl'
            return
        end if
        res%weights_re = 1.0_dp / (variance + res%tau2)
        sw_re = sum(res%weights_re)
        if (.not. ieee_is_finite(sw_re) .or. sw_re <= 0.0_dp) then
            res%status = 3
            res%message = 'Invalid random-effects weights'
            return
        end if
        res%weights_rel_re = res%weights_re / sw_re
        res%mean_effect_re = dot_product(res%weights_rel_re,effect)
        res%var_eff_w_re = 1.0_dp / sw_re
        res%sd_eff_w_re = sqrt(res%var_eff_w_re)
        res%q_re = dot_product(res%weights_re,(effect-res%mean_effect_re)**2)
        scale = res%q_re/df_real
        res%scale_hksj_re = scale
        res%var_hksj_re = scale*res%var_eff_w_re

        if (res%use_t) then
            crit = student_t_isf(0.5_dp*res%alpha,df_real)
        else
            crit = normal_isf(0.5_dp*res%alpha)
        end if
        if (.not. ieee_is_finite(crit)) then
            res%status = 3
            res%message = 'Unable to calculate confidence interval quantile'
            return
        end if
        res%ci_fe = [res%mean_effect_fe-crit*res%sd_eff_w_fe, res%mean_effect_fe+crit*res%sd_eff_w_fe]
        res%ci_re = [res%mean_effect_re-crit*res%sd_eff_w_re, res%mean_effect_re+crit*res%sd_eff_w_re]
        res%ci_hksj_fe = [res%mean_effect_fe-crit*sqrt(res%var_hksj_fe), &
                          res%mean_effect_fe+crit*sqrt(res%var_hksj_fe)]
        res%ci_hksj_re = [res%mean_effect_re-crit*sqrt(res%var_hksj_re), &
                          res%mean_effect_re+crit*sqrt(res%var_hksj_re)]
        if (res%status == 1) then
            res%status = 0
            res%message = 'OK'
        end if
    end function combine_effects

    function effectsize_smd(mean1, sd1, nobs1, mean2, sd2, nobs2) result(res)
        !! Bias-corrected standardized mean difference (Hedges-style g).
        !! Variance intentionally follows statsmodels 0.14.6's nobs-3.94 formula.
        real(dp), intent(in) :: mean1(:)          !! Treatment means (k)
        real(dp), intent(in) :: sd1(:)            !! Treatment sample standard deviations (k)
        real(dp), intent(in) :: nobs1(:)          !! Treatment group sizes (k)
        real(dp), intent(in) :: mean2(:)          !! Control means (k)
        real(dp), intent(in) :: sd2(:)            !! Control sample standard deviations (k)
        real(dp), intent(in) :: nobs2(:)          !! Control group sizes (k)
        type(meta_effects) :: res
        integer :: k
        real(dp), allocatable :: pooled(:), n(:)
        k = size(mean1)
        if (k < 1 .or. size(sd1) /= k .or. size(nobs1) /= k .or. &
            size(mean2) /= k .or. size(sd2) /= k .or. size(nobs2) /= k) then
            res%message = 'All study arrays must have equal positive length'
            return
        end if
        if (.not. all(ieee_is_finite(mean1)) .or. .not. all(ieee_is_finite(mean2)) .or. &
            .not. all(ieee_is_finite(sd1)) .or. .not. all(ieee_is_finite(sd2)) .or. &
            .not. all(ieee_is_finite(nobs1)) .or. .not. all(ieee_is_finite(nobs2))) then
            res%message = 'Study summaries must be finite'
            return
        end if
        if (any(nobs1 <= 1.0_dp) .or. any(nobs2 <= 1.0_dp) .or. any(sd1 < 0.0_dp) .or. any(sd2 < 0.0_dp)) then
            res%message = 'Group sizes must exceed one and standard deviations be nonnegative'
            return
        end if
        n = nobs1+nobs2
        pooled = ((nobs1-1.0_dp)*sd1**2+(nobs2-1.0_dp)*sd2**2)/(n-2.0_dp)
        if (any(pooled <= 0.0_dp)) then
            res%message = 'Pooled standard deviations must be positive'
            return
        end if
        allocate(res%effect(k),res%variance(k))
        res%effect = (1.0_dp-3.0_dp/(4.0_dp*n-9.0_dp))*(mean1-mean2)/sqrt(pooled)
        res%variance = n/nobs1/nobs2+res%effect**2/(2.0_dp*(n-3.94_dp))
        res%status = 0
        res%message = 'OK'
    end function effectsize_smd

    function effectsize_2proportions(count1, nobs1, count2, nobs2, statistic, &
                                     zero_method, zero_correction, clip_bounds) result(res)
        !! Two-arm risk differences, log-risk ratios, log-odds ratios, arcsine differences.
        real(dp), intent(in) :: count1(:)             !! Arm 1 event counts (k)
        real(dp), intent(in) :: nobs1(:)              !! Arm 1 sizes (k)
        real(dp), intent(in) :: count2(:)             !! Arm 2 event counts (k)
        real(dp), intent(in) :: nobs2(:)              !! Arm 2 sizes (k)
        character(len=*), intent(in), optional :: statistic       !! diff/rd, rr, or, arcsine/as
        character(len=*), intent(in), optional :: zero_method     !! none (default), tac, clip
        real(dp), intent(in), optional :: zero_correction        !! Positive continuity correction for both arms
        real(dp), intent(in), optional :: clip_bounds(2)         !! Proportion clipping limits (default 1e-6,1-1e-6)
        type(meta_effects) :: res
        integer :: k, i
        real(dp) :: n1, n2, p1, p2, cc1, cc2, correction
        real(dp) :: bounds(2)
        logical :: needs_cc
        character(len=:), allocatable :: stat, method
        k = size(count1)
        if (k < 1 .or. size(count2) /= k .or. size(nobs1) /= k .or. size(nobs2) /= k) then
            res%message = 'All study arrays must have equal positive length'
            return
        end if
        if (.not. all(ieee_is_finite(count1)) .or. .not. all(ieee_is_finite(count2)) .or. &
            .not. all(ieee_is_finite(nobs1)) .or. .not. all(ieee_is_finite(nobs2))) then
            res%message = 'Study binomial counts must be finite'
            return
        end if
        if (any(nobs1 <= 0.0_dp) .or. any(nobs2 <= 0.0_dp) .or. &
            any(count1 < 0.0_dp) .or. any(count2 < 0.0_dp) .or. &
            any(count1 > nobs1) .or. any(count2 > nobs2)) then
            res%message = 'Event counts must lie between zero and positive group sizes'
            return
        end if
        stat = 'diff'
        if (present(statistic)) stat = lower_ascii(trim(adjustl(statistic)))
        method = 'none'
        if (present(zero_method)) method = lower_ascii(trim(adjustl(zero_method)))
        if (stat /= 'diff' .and. stat /= 'rd' .and. stat /= 'risk-ratio' .and. &
            stat /= 'rr' .and. stat /= 'odds-ratio' .and. stat /= 'or' .and. &
            stat /= 'arcsine' .and. stat /= 'arcsin' .and. stat /= 'as') then
            res%message = 'statistic must be diff, rr, or or arcsine (or alias)'
            return
        end if
        if (method /= 'none' .and. method /= 'tac' .and. method /= 'clip') then
            res%message = 'zero_method must be none, tac, or clip'
            return
        end if
        correction = 0.0_dp
        if (present(zero_correction)) correction = zero_correction
        if (.not. ieee_is_finite(correction) .or. correction < 0.0_dp) then
            res%message = 'Continuity correction must be finite and nonnegative'
            return
        end if
        if (correction > 0.0_dp .and. method /= 'none') then
            res%message = 'Use either numeric zero_correction or zero_method, not both'
            return
        end if
        bounds = [1.0e-6_dp,1.0_dp-1.0e-6_dp]
        if (present(clip_bounds)) bounds = clip_bounds
        if (.not. all(ieee_is_finite(bounds)) .or. bounds(1) <= 0.0_dp .or. &
            bounds(2) >= 1.0_dp .or. bounds(1) >= bounds(2)) then
            res%message = 'clip_bounds must lie strictly inside (0,1), low < high'
            return
        end if
        allocate(res%effect(k),res%variance(k))
        do i=1,k
            needs_cc = count1(i) <= 0.0_dp .or. count1(i) >= nobs1(i) .or. &
                       count2(i) <= 0.0_dp .or. count2(i) >= nobs2(i)
            cc1 = 0.0_dp
            cc2 = 0.0_dp
            if (method == 'tac') then
                cc1 = nobs2(i)/(nobs1(i)+nobs2(i))
                cc2 = nobs1(i)/(nobs1(i)+nobs2(i))
            else if (correction > 0.0_dp) then
                cc1 = correction
                cc2 = correction
            end if
            ! Match statsmodels 0.14.6: add cc to numerator for every study,
            ! but to denominator only if either arm has a boundary count.
            n1 = nobs1(i)
            n2 = nobs2(i)
            if (needs_cc) then
                n1 = n1+cc1+cc2
                n2 = n2+cc1+cc2
            end if
            p1 = (count1(i)+cc1)/n1
            p2 = (count2(i)+cc2)/n2
            if (method == 'clip') then
                p1 = max(bounds(1),min(bounds(2),p1))
                p2 = max(bounds(1),min(bounds(2),p2))
            end if
            select case (stat)
            case ('diff','rd')
                res%effect(i) = p1-p2
                res%variance(i) = p1*(1.0_dp-p1)/n1+p2*(1.0_dp-p2)/n2
            case ('risk-ratio','rr')
                if (p1 <= 0.0_dp .or. p2 <= 0.0_dp) then
                    res%message = 'Log risk ratio undefined at zero counts; add continuity correction'
                    return
                end if
                res%effect(i) = log(p1)-log(p2)
                res%variance(i) = (1.0_dp-p1)/(p1*n1)+(1.0_dp-p2)/(p2*n2)
            case ('odds-ratio','or')
                if (p1 <= 0.0_dp .or. p1 >= 1.0_dp .or. p2 <= 0.0_dp .or. p2 >= 1.0_dp) then
                    res%message = 'Log odds ratio undefined at boundary counts; add continuity correction'
                    return
                end if
                res%effect(i) = log(p1)-log(1.0_dp-p1)-log(p2)+log(1.0_dp-p2)
                res%variance(i) = 1.0_dp/(p1*(1.0_dp-p1)*n1)+1.0_dp/(p2*(1.0_dp-p2)*n2)
            case ('arcsine','arcsin','as')
                res%effect(i) = asin(sqrt(p1))-asin(sqrt(p2))
                res%variance(i) = 0.25_dp*(1.0_dp/n1+1.0_dp/n2)
            end select
        end do
        res%status = 0
        res%message = 'OK'
    end function effectsize_2proportions

    pure function lower_ascii(s) result(out)
        character(len=*), intent(in) :: s             !! Case-insensitive option string
        character(len=len(s)) :: out
        integer :: i, c
        out = s
        do i=1,len(s)
            c=iachar(s(i:i))
            if (c>=iachar('A') .and. c<=iachar('Z')) out(i:i)=achar(c+32)
        end do
    end function lower_ascii

    pure function normal_isf(tail_probability) result(x)
        !! Inverse normal survival, Acklam rational approximation + erfc refinement.
        real(dp), intent(in) :: tail_probability        !! Upper-tail probability in (0,1)
        real(dp) :: x, p, q, r, err
        real(dp), parameter :: a(6) = [ &
            -3.969683028665376e1_dp, 2.209460984245205e2_dp, -2.759285104469687e2_dp, &
             1.383577518672690e2_dp,-3.066479806614716e1_dp, 2.506628277459239e0_dp]
        real(dp), parameter :: b(5) = [ &
            -5.447609879822406e1_dp, 1.615858368580409e2_dp, -1.556989798598866e2_dp, &
             6.680131188771972e1_dp,-1.328068155288572e1_dp]
        real(dp), parameter :: c(6) = [ &
            -7.784894002430293e-3_dp,-3.223964580411365e-1_dp,-2.400758277161838e0_dp, &
            -2.549732539343734e0_dp, 4.374664141464968e0_dp, 2.938163982698783e0_dp]
        real(dp), parameter :: d(4) = [ &
             7.784695709041462e-3_dp, 3.224671290700398e-1_dp, &
             2.445134137142996e0_dp, 3.754408661907416e0_dp]
        p=tail_probability
        if (p<=0.0_dp .or. p>=1.0_dp) then
            x=0.0_dp
            return
        end if
        if (p < 0.02425_dp) then
            q = sqrt(-2.0_dp*log(p))
            x = -(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6)) / &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else if (p > 0.97575_dp) then
            q = sqrt(-2.0_dp*log(1.0_dp-p))
            x = (((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6)) / &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else
            q = 0.5_dp-p
            r = q*q
            x = (((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q / &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
        end if
        ! The approximation is to the ISF, so refine the survival probability.
        err = 0.5_dp*erfc(x/sqrt_two)-p
        if (abs(x)<36.0_dp) x=x+err*sqrt(2.0_dp*acos(-1.0_dp))*exp(x*x/2.0_dp)
    end function normal_isf

    pure function student_t_isf(tail_probability,df) result(x)
        !! Student-t upper quantile from regularized incomplete beta, bisection.
        real(dp), intent(in) :: tail_probability       !! Upper-tail probability in (0,0.5]
        real(dp), intent(in) :: df                     !! Positive degrees of freedom
        real(dp) :: x, lo, hi, target, mid
        integer :: i
        if (df<=0.0_dp .or. tail_probability<=0.0_dp .or. tail_probability>=0.5_dp) then
            x=0.0_dp
            return
        end if
        target=tail_probability
        lo=0.0_dp
        hi=max(1.0_dp,normal_isf(target))
        do i=1,200
            if (0.5_dp*regularized_beta(0.5_dp*df,0.5_dp,df/(df+hi*hi))<=target) exit
            hi=2.0_dp*hi
        end do
        do i=1,95
            mid=0.5_dp*(lo+hi)
            if (0.5_dp*regularized_beta(0.5_dp*df,0.5_dp,df/(df+mid*mid))>target) then
                lo=mid
            else
                hi=mid
            end if
        end do
        x=0.5_dp*(lo+hi)
    end function student_t_isf

    pure function beta_fraction(a,b,x) result(h)
        !! Continued fraction for regularized incomplete beta (Lentz method).
        real(dp), intent(in) :: a, b, x
        real(dp) :: h, c, d, aa, delta, qab, qam, qap
        integer :: m, m2
        qab=a+b
        qap=a+1.0_dp
        qam=a-1.0_dp
        c=1.0_dp
        d=1.0_dp-qab*x/qap
        if (abs(d)<tiny_sum) d=tiny_sum
        d=1.0_dp/d
        h=d
        do m=1,500
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny_sum) d=tiny_sum
            c=1.0_dp+aa/c
            if (abs(c)<tiny_sum) c=tiny_sum
            d=1.0_dp/d
            h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/ &
               ((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny_sum) d=tiny_sum
            c=1.0_dp+aa/c
            if (abs(c)<tiny_sum) c=tiny_sum
            d=1.0_dp/d
            delta=d*c
            h=h*delta
            if (abs(delta-1.0_dp)<5.0e-15_dp) exit
        end do
    end function beta_fraction

    pure function regularized_beta(a,b,x) result(v)
        !! Regularized incomplete beta I_x(a,b), a,b>0, x in [0,1].
        real(dp), intent(in) :: a, b, x
        real(dp) :: v, t
        if (x<=0.0_dp) then
            v=0.0_dp
        else if (x>=1.0_dp) then
            v=1.0_dp
        else
            t=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                v=t*beta_fraction(a,b,x)/a
            else
                v=1.0_dp-t*beta_fraction(b,a,1.0_dp-x)/b
            end if
            v=max(0.0_dp,min(1.0_dp,v))
        end if
    end function regularized_beta

    pure function regularized_gamma_q(a,x) result(q)
        !! Chi-squared upper-tail helper: regularized upper incomplete gamma Q(a,x).
        real(dp), intent(in) :: a, x
        real(dp) :: q, term, summ, b, c, d, h, an, delta, logfac
        integer :: j
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        logfac=a*log(x)-x-log_gamma(a)
        if (x<a+1.0_dp) then
            term=1.0_dp/a
            summ=term
            do j=1,2000
                term=term*x/(a+real(j,dp))
                summ=summ+term
                if (abs(term)<abs(summ)*1.0e-15_dp) exit
            end do
            q=1.0_dp-summ*exp(logfac)
        else
            b=x+1.0_dp-a
            c=1.0_dp/tiny_sum
            d=1.0_dp/max(b,tiny_sum)
            h=d
            do j=1,2000
                an=-real(j,dp)*(real(j,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<tiny_sum) d=tiny_sum
                c=b+an/c
                if (abs(c)<tiny_sum) c=tiny_sum
                d=1.0_dp/d
                delta=d*c
                h=h*delta
                if (abs(delta-1.0_dp)<1.0e-15_dp) exit
            end do
            q=exp(logfac)*h
        end if
        q=max(0.0_dp,min(1.0_dp,q))
    end function regularized_gamma_q

end module statsmodels_meta_analysis
