! SPDX-License-Identifier: MIT
! Marginal survival under covariate-dependent right censoring.
! Algorithm: Zeng (2004); statsmodels.duration.survfunc.SurvfuncRight(exog=...).
module statsmodels_kernel_survival
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_duration, only : phreg_fit, phreg_results
    implicit none
    private
    public :: kernel_survfunc_right, kernel_survival_from_scores, kernel_survival_results

    public :: kernel_cumincidence_right, kernel_cumincidence_from_scores, kernel_cumincidence_results

    type :: kernel_cumincidence_results
        real(dp), allocatable :: times(:), cinc(:,:), survival(:)
        real(dp), allocatable :: event_params(:), censor_params(:), scores(:,:)
        real(dp) :: bandwidth = 0.0_dp, min_risk = 1.0_dp
        integer :: nobs = 0, n_causes = 0, status = 1
        logical :: dimension_reduced = .false., first_cause_scores = .false.
        character(len=200) :: message = "Not estimated"
    contains
        procedure :: predict => kernel_cif_predict
        procedure :: predict_survival => kernel_cif_predict_survival
    end type kernel_cumincidence_results

    type :: kernel_survival_results
        real(dp), allocatable :: surv_times(:), surv_prob(:)
        real(dp), allocatable :: event_params(:), censor_params(:), scores(:,:)
        real(dp) :: bandwidth = 0.0_dp
        integer :: nobs = 0
        integer :: status = 1
        character(len=200) :: message = 'Not estimated'
    contains
        procedure :: predict => kernel_survival_predict
    end type kernel_survival_results
contains
    function kernel_survfunc_right(time, event, exog, bw_factor, freq_weights, max_iter, tol) result(res)
        !! Fit two Cox models, then average local kernel-weighted survival curves.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(kernel_survival_results) :: res
        type(phreg_results) :: event_fit, censor_fit
        real(dp), allocatable :: scores(:,:), weights(:)
        real(dp) :: bw
        integer :: n

        n = size(time)
        res%nobs = n
        if (.not. validate_inputs(time, event, bw_factor, freq_weights, bw, weights)) then
            res%message = 'Invalid times, events, bandwidth or frequency weights'
            return
        end if
        if (size(exog,1) /= n .or. size(exog,2) < 1) then
            res%message = 'Invalid covariate matrix shape'
            return
        end if
        if (.not. all(ieee_is_finite(exog))) then
            res%message = 'Nonfinite covariates'
            return
        end if
        event_fit = phreg_fit(time, event, exog, max_iter=max_iter, tol=tol)
        if (event_fit%status /= 0) then
            res%status = 2
            res%message = 'Event Cox regression: '//trim(event_fit%message)
            return
        end if
        censor_fit = phreg_fit(time, 1-event, exog, max_iter=max_iter, tol=tol)
        if (censor_fit%status /= 0) then
            res%status = 3
            res%message = 'Censoring Cox regression: '//trim(censor_fit%message)
            return
        end if
        allocate(scores(n,2))
        scores(:,1) = matmul(exog, event_fit%params)
        scores(:,2) = matmul(exog, censor_fit%params)
        res = kernel_survival_from_scores(time, event, scores, bw_factor, freq_weights)
        if (res%status /= 0) return
        res%event_params = event_fit%params
        res%censor_params = censor_fit%params
    end function kernel_survfunc_right

    function kernel_survival_from_scores(time, event, scores, bw_factor, freq_weights) result(res)
        !! Kernel stage alone, with supplied linear risk scores (rows are observations).
        !! Tied events use the full risk set just before the common time.
        !! Frequency weights average subject-specific curves, not the local risk sets.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        real(dp), intent(in) :: scores(:,:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        type(kernel_survival_results) :: res
        real(dp), allocatable :: weights(:), local(:), risk(:), deaths(:), times(:), probs(:)
        integer, allocatable :: order(:), sorted_event(:), first(:), last(:), event_group(:)
        real(dp), allocatable :: sorted_time(:), sorted_scores(:,:)
        real(dp) :: bw, s, d, z, delta, hazard
        integer :: n, p, i, j, k, g, ng, m

        n = size(time)
        p = size(scores,2)
        res%nobs = n
        if (.not. validate_inputs(time, event, bw_factor, freq_weights, bw, weights)) then
            res%message = 'Invalid times, events, bandwidth or frequency weights'
            return
        end if
        if (size(scores,1) /= n .or. p < 1) then
            res%message = 'Invalid score matrix shape'
            return
        end if
        if (.not. all(ieee_is_finite(scores))) then
            res%message = 'Nonfinite risk scores'
            return
        end if
        call sort_indices(time, order)
        sorted_time = time(order)
        sorted_event = event(order)
        sorted_scores = scores(order,:)
        allocate(first(n), last(n), event_group(n), times(n), probs(n), local(n), risk(n), deaths(n))
        ng = 0
        m = 0
        j = 1
        do while (j <= n)
            ng = ng+1
            first(ng) = j
            k = j
            do while (k < n)
                if (sorted_time(k+1) > sorted_time(j)) exit
                k = k+1
            end do
            last(ng) = k
            if (any(sorted_event(j:k) == 1)) then
                m = m+1
                event_group(m) = ng
                times(m) = sorted_time(j)
            end if
            j = k+1
        end do
        probs = 0.0_dp
        do i = 1, n
            if (weights(i) <= 0.0_dp) cycle
            ! The public Python API uses a SUM, not product, of Gaussian kernels.
            local = 0.0_dp
            do k = 1, p
                do j = 1, n
                    delta = sorted_scores(j,k)-scores(i,k)
                    if (.not. ieee_is_finite(delta)) cycle
                    ! A contribution beyond 40 bandwidths rounds to zero in real64.
                    if (abs(delta)/40.0_dp > bw) cycle
                    z = delta/bw
                    local(j) = local(j)+exp(-z*z)
                end do
            end do
            d = 0.0_dp
            do g = ng, 1, -1
                d = d+sum(local(first(g):last(g)))
                risk(g) = d
                deaths(g) = sum(local(first(g):last(g)), mask=sorted_event(first(g):last(g)) == 1)
            end do
            s = 1.0_dp
            do j = 1, m
                g = event_group(j)
                hazard = 0.0_dp
                if (risk(g) >= 1.0e-15_dp) hazard = min(1.0_dp, deaths(g)/risk(g))
                ! Match the statsmodels survival-factor clipping convention.
                s = s*max(1.0e-12_dp, 1.0_dp-hazard)
                probs(j) = probs(j)+weights(i)*s
            end do
        end do
        res%surv_times = times(:m)
        res%surv_prob = min(1.0_dp, max(0.0_dp, probs(:m)))
        res%scores = scores
        res%bandwidth = bw
        res%status = 0
        res%message = 'Converged'
    end function kernel_survival_from_scores

    logical function validate_inputs(time, event, bw_factor, freq_weights, bw, weights, allow_no_events) result(ok)
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        real(dp), intent(out) :: bw
        real(dp), allocatable, intent(out) :: weights(:)
        logical, intent(in), optional :: allow_no_events
        real(dp) :: factor, wmax
        integer :: n
        logical :: allow_empty

        ok = .false.
        bw = 0.0_dp
        n = size(time)
        if (n < 1 .or. size(event) /= n) return
        if (.not. all(ieee_is_finite(time))) return
        if (any(time < 0.0_dp) .or. any(event < 0) .or. any(event > 1)) return
        allow_empty = .false.
        if (present(allow_no_events)) allow_empty = allow_no_events
        if (count(event == 1) == 0 .and. .not. allow_empty) return
        factor = 1.0_dp
        if (present(bw_factor)) factor = bw_factor
        if (.not. ieee_is_finite(factor)) return
        if (factor <= 0.0_dp) return
        bw = real(n,dp)**(-1.0_dp/3.0_dp)*factor
        if (.not. ieee_is_finite(bw)) return
        if (bw <= 0.0_dp) return
        allocate(weights(n))
        if (present(freq_weights)) then
            if (size(freq_weights) /= n) return
            if (.not. all(ieee_is_finite(freq_weights))) return
            if (any(freq_weights < 0.0_dp)) return
            wmax = maxval(freq_weights)
            if (wmax <= 0.0_dp) return
            weights = freq_weights/wmax
            weights = weights/sum(weights)
        else
            weights = 1.0_dp/real(n,dp)
        end if
        ok = .true.
    end function validate_inputs

    subroutine sort_indices(x, order)
        !! Stable bottom-up merge sort. Input order is retained within tied times.
        real(dp), intent(in) :: x(:)
        integer, allocatable, intent(out) :: order(:)
        integer, allocatable :: buffer(:)
        integer :: n, width, lo, mid, hi, i, j, k
        n = size(x)
        allocate(order(n), buffer(n))
        order = [(i, i=1,n)]
        width = 1
        do while (width < n)
            lo = 1
            do while (lo <= n)
                mid = min(lo+width-1,n)
                hi = min(mid+width,n)
                i = lo
                j = mid+1
                do k = lo, hi
                    if (i > mid) then
                        buffer(k) = order(j)
                        j = j+1
                    else if (j > hi) then
                        buffer(k) = order(i)
                        i = i+1
                    else if (x(order(i)) <= x(order(j))) then
                        buffer(k) = order(i)
                        i = i+1
                    else
                        buffer(k) = order(j)
                        j = j+1
                    end if
                end do
                lo = hi+1
            end do
            order = buffer
            if (width > n/2) exit
            width = 2*width
        end do
    end subroutine sort_indices

    function kernel_survival_predict(self, query_times) result(prob)
        !! Right-continuous step interpolation; one before the first event.
        class(kernel_survival_results), intent(in) :: self
        real(dp), intent(in) :: query_times(:)
        real(dp) :: prob(size(query_times))
        integer :: i, lo, hi, mid, m
        prob = ieee_value(0.0_dp, ieee_quiet_nan)
        if (self%status /= 0) return
        m = size(self%surv_times)
        do i = 1, size(query_times)
            if (.not. ieee_is_finite(query_times(i))) cycle
            lo = 0
            hi = m+1
            do while (hi-lo > 1)
                mid = lo+(hi-lo)/2
                if (self%surv_times(mid) <= query_times(i)) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            prob(i) = 1.0_dp
            if (lo > 0) prob(i) = self%surv_prob(lo)
        end do
    end function kernel_survival_predict
    function kernel_cumincidence_right(time, status, exog, bw_factor, freq_weights, dimred, &
                                      first_cause_scores, min_risk, max_iter, tol) result(res)
        !! Marginal cumulative incidence with covariate-dependent right censoring.
        !! Default reduction follows the documented all-event/censoring Cox models.
        !! first_cause_scores reproduces the score choice in statsmodels 0.14.6.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: status(:)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        logical, intent(in), optional :: dimred
        logical, intent(in), optional :: first_cause_scores
        real(dp), intent(in), optional :: min_risk
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(kernel_cumincidence_results) :: res
        type(phreg_results) :: event_fit, censor_fit
        integer, allocatable :: event(:)
        real(dp), allocatable :: weights(:), scores(:,:)
        real(dp) :: bw, cutoff
        logical :: reduce, first_cause
        integer :: n, k

        n = size(time)
        res%nobs = n
        if (.not. validate_cif(time,status,bw_factor,freq_weights,min_risk,bw,weights,cutoff)) then
            res%message = 'Invalid times, cause codes, bandwidth, frequency weights or risk cutoff'
            return
        end if
        if (size(exog,1) /= n .or. size(exog,2) < 1) then
            res%message = 'Invalid covariate matrix shape'
            return
        end if
        if (.not. all(ieee_is_finite(exog))) then
            res%message = 'Nonfinite covariates'
            return
        end if
        reduce = .true.
        if (present(dimred)) reduce = dimred
        first_cause = .false.
        if (present(first_cause_scores)) first_cause = first_cause_scores
        if (.not. reduce .or. all(status == 0)) then
            res = kernel_cumincidence_from_scores(time,status,exog,bw_factor,freq_weights,min_risk)
            return
        end if
        event = merge(1,0,status > 0)
        if (first_cause) event = merge(1,0,status == 1)
        event_fit = phreg_fit(time,event,exog,max_iter=max_iter,tol=tol)
        if (event_fit%status /= 0) then
            res%status = 2
            res%message = 'Event Cox regression: '//trim(event_fit%message)
            return
        end if
        censor_fit = phreg_fit(time,1-event,exog,max_iter=max_iter,tol=tol)
        if (censor_fit%status /= 0) then
            res%status = 3
            res%message = 'Complement Cox regression: '//trim(censor_fit%message)
            return
        end if
        allocate(scores(n,2))
        scores(:,1) = matmul(exog,event_fit%params)
        scores(:,2) = matmul(exog,censor_fit%params)
        if (.not. all(ieee_is_finite(scores))) then
            res%message = 'Nonfinite fitted scores'
            return
        end if
        do k = 1, 2
            call standardize_score(scores(:,k))
        end do
        res = kernel_cumincidence_from_scores(time,status,scores,bw_factor,freq_weights,min_risk)
        if (res%status /= 0) return
        res%event_params = event_fit%params
        res%censor_params = censor_fit%params
        res%dimension_reduced = .true.
        res%first_cause_scores = first_cause
    end function kernel_cumincidence_right

    function kernel_cumincidence_from_scores(time, status, scores, bw_factor, freq_weights, min_risk) result(res)
        !! Local grouped Aalen-Johansen curves, averaged over subjects.
        !! Columns of cinc correspond to cause codes 1,2,...,maxval(status).
        !! Freeze both incidence and survival when the local risk falls below min_risk.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: status(:)
        real(dp), intent(in) :: scores(:,:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        real(dp), intent(in), optional :: min_risk
        type(kernel_cumincidence_results) :: res
        real(dp), allocatable :: weights(:), local(:), risk(:), deaths(:), inc(:), times(:)
        real(dp), allocatable :: sorted_time(:), sorted_scores(:,:)
        integer, allocatable :: order(:), sorted_status(:), first(:), last(:)
        real(dp) :: bw, cutoff, r, s, hazard, delta, z
        integer :: n, p, nc, ng, i, j, k, g

        n = size(time)
        p = size(scores,2)
        res%nobs = n
        if (.not. validate_cif(time,status,bw_factor,freq_weights,min_risk,bw,weights,cutoff)) then
            res%message = 'Invalid times, cause codes, bandwidth, frequency weights or risk cutoff'
            return
        end if
        if (size(scores,1) /= n .or. p < 1) then
            res%message = 'Invalid score matrix shape'
            return
        end if
        if (.not. all(ieee_is_finite(scores))) then
            res%message = 'Nonfinite risk scores'
            return
        end if
        nc = maxval(status)
        call sort_indices(time,order)
        sorted_time = time(order)
        sorted_status = status(order)
        sorted_scores = scores(order,:)
        allocate(first(n),last(n),times(n),local(n),risk(n),deaths(nc),inc(nc))
        ng = 0
        j = 1
        do while (j <= n)
            ng = ng+1
            first(ng) = j
            k = j
            do while (k < n)
                if (sorted_time(k+1) > sorted_time(j)) exit
                k = k+1
            end do
            last(ng) = k
            times(ng) = sorted_time(j)
            j = k+1
        end do
        res%times = times(:ng)
        allocate(res%cinc(ng,nc),res%survival(ng))
        res%cinc = 0.0_dp
        res%survival = 0.0_dp
        if (nc == 0) then
            res%survival = 1.0_dp
        else
            do i = 1, n
                if (weights(i) <= 0.0_dp) cycle
                local = 0.0_dp
                do k = 1, p
                    do j = 1, n
                        delta = sorted_scores(j,k)-scores(i,k)
                        if (.not. ieee_is_finite(delta)) cycle
                        if (abs(delta)/40.0_dp > bw) cycle
                        z = delta/bw
                        local(j) = local(j)+exp(-z*z)
                    end do
                end do
                r = 0.0_dp
                do g = ng, 1, -1
                    r = r+sum(local(first(g):last(g)))
                    risk(g) = r
                end do
                s = 1.0_dp
                inc = 0.0_dp
                do g = 1, ng
                    r = risk(g)
                    if (r > 0.0_dp .and. r >= cutoff) then
                        deaths = 0.0_dp
                        do j = first(g), last(g)
                            k = sorted_status(j)
                            if (k > 0) deaths(k) = deaths(k)+local(j)
                        end do
                        ! The common denominator is the pre-time risk set.
                        ! Correct a possible roundoff excess over the risk weight.
                        deaths = deaths/max(r,sum(deaths))
                        hazard = min(1.0_dp,sum(deaths))
                        inc = inc+s*deaths
                        s = s*(1.0_dp-hazard)
                    end if
                    res%cinc(g,:) = res%cinc(g,:)+weights(i)*inc
                    res%survival(g) = res%survival(g)+weights(i)*s
                end do
            end do
        end if
        res%cinc = min(1.0_dp,max(0.0_dp,res%cinc))
        res%survival = min(1.0_dp,max(0.0_dp,res%survival))
        res%scores = scores
        res%bandwidth = bw
        res%min_risk = cutoff
        res%n_causes = nc
        res%status = 0
        res%message = 'Converged'
    end function kernel_cumincidence_from_scores

    logical function validate_cif(time,status,bw_factor,freq_weights,min_risk,bw,weights,cutoff) result(ok)
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: status(:)
        real(dp), intent(in), optional :: bw_factor
        real(dp), intent(in), optional :: freq_weights(:)
        real(dp), intent(in), optional :: min_risk
        real(dp), intent(out) :: bw
        real(dp), allocatable, intent(out) :: weights(:)
        real(dp), intent(out) :: cutoff
        integer :: n
        ok = .false.
        n = size(time)
        if (n < 1 .or. size(status) /= n) return
        if (any(status < 0) .or. any(status > n)) return
        cutoff = 1.0_dp
        if (present(min_risk)) cutoff = min_risk
        if (.not. ieee_is_finite(cutoff)) return
        if (cutoff < 0.0_dp) return
        ok = validate_inputs(time,merge(1,0,status > 0),bw_factor,freq_weights,bw,weights,allow_no_events=.true.)
    end function validate_cif

    subroutine standardize_score(score)
        real(dp), intent(inout) :: score(:)
        real(dp) :: scale, sd
        scale = maxval(abs(score))
        if (scale > 0.0_dp) score = score/scale
        score = score-sum(score)/real(size(score),dp)
        sd = sqrt(sum(score**2)/real(size(score),dp))
        if (sd > 0.0_dp) then
            score = score/sd
        else
            score = 0.0_dp
        end if
    end subroutine standardize_score

    function kernel_cif_predict(self, query_times) result(incidence)
        class(kernel_cumincidence_results), intent(in) :: self
        real(dp), intent(in) :: query_times(:)
        real(dp), allocatable :: incidence(:,:)
        integer :: i, j
        allocate(incidence(size(query_times),self%n_causes))
        incidence = ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status /= 0) return
        do i = 1, size(query_times)
            if (.not. ieee_is_finite(query_times(i))) cycle
            j = step_index(self%times,query_times(i))
            incidence(i,:) = 0.0_dp
            if (j > 0) incidence(i,:) = self%cinc(j,:)
        end do
    end function kernel_cif_predict

    function kernel_cif_predict_survival(self, query_times) result(prob)
        class(kernel_cumincidence_results), intent(in) :: self
        real(dp), intent(in) :: query_times(:)
        real(dp) :: prob(size(query_times))
        integer :: i, j
        prob = ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status /= 0) return
        do i = 1, size(query_times)
            if (.not. ieee_is_finite(query_times(i))) cycle
            j = step_index(self%times,query_times(i))
            prob(i) = 1.0_dp
            if (j > 0) prob(i) = self%survival(j)
        end do
    end function kernel_cif_predict_survival

    integer function step_index(times,query) result(lo)
        real(dp), intent(in) :: times(:)
        real(dp), intent(in) :: query
        integer :: hi, mid
        lo = 0
        hi = size(times)+1
        do while (hi-lo > 1)
            mid = lo+(hi-lo)/2
            if (times(mid) <= query) then
                lo = mid
            else
                hi = mid
            end if
        end do
    end function step_index

end module statsmodels_kernel_survival
