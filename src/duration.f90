! SPDX-License-Identifier: MIT
! Selected statsmodels.duration algorithms:
! - SurvfuncRight: Kaplan-Meier product-limit estimate, Greenwood SE, quantiles and confidence bands
! - survdiff: weighted and stratified k-sample survival tests
! - CumIncidenceRight: Aalen-Johansen competing-risks incidence
! - PHReg: Cox proportional hazards via analytic Newton partial likelihood,
!   Breslow/Efron ties, optional delayed entry, strata, and log-hazard offsets.
module statsmodels_duration
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_normal, only : normal_isf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: survfunc_right, survfunc_results, survdiff, survdiff_results
    public :: surv_quantile_ci_results, surv_band_results
    public :: cumincidence_right, cumincidence_results
    public :: phreg_fit, phreg_results
    public :: phreg_fit_regularized, phreg_regularized_results
    public :: phreg_diagnostics, phreg_diagnostic_results

    type :: survfunc_results
        real(dp), allocatable :: surv_times(:)   !! observed event times in increasing order
        real(dp), allocatable :: surv_prob(:)    !! Kaplan-Meier survival probabilities
        real(dp), allocatable :: surv_prob_se(:) !! Greenwood standard errors
        integer, allocatable :: n_risk(:)        !! number at risk just before each event
        integer, allocatable :: n_events(:)      !! number of events at each event time
        integer :: nobs = 0                     !! input observations
        integer :: status = 1                   !! 0 success, nonzero input error
        character(len=160) :: message = 'Not estimated'
    contains
        procedure :: predict => km_predict
        procedure :: quantile => km_quantile
        procedure :: quantile_ci => km_quantile_ci
        procedure :: simultaneous_cb => km_simultaneous_cb
    end type survfunc_results

    type :: surv_quantile_ci_results
        real(dp) :: estimate = 0.0_dp  !! point quantile, NaN if not reached
        real(dp) :: lower = 0.0_dp     !! first accepted event time, NaN if none
        real(dp) :: upper = 0.0_dp     !! next event after last accepted time, or +Inf
        real(dp) :: p = 0.5_dp
        real(dp) :: alpha = 0.05_dp
        integer :: n_accepted = 0
        logical :: estimable = .false. !! at least one event time accepted
        integer :: status = 1         !! 0 valid computation; check estimable separately
        character(len=8) :: method = 'cloglog'
        character(len=160) :: message = 'Not computed'
    end type surv_quantile_ci_results

    type :: surv_band_results
        real(dp), allocatable :: lower(:)  !! aligned with surv_times
        real(dp), allocatable :: upper(:)
        logical, allocatable :: defined(:) !! false where the band is undefined
        real(dp) :: alpha = 0.05_dp
        character(len=6) :: transform = 'log'
        integer :: status = 1              !! 0 valid computation
        character(len=160) :: message = 'Not computed'
    end type surv_band_results

    type :: survdiff_results
        real(dp) :: chisq = 0.0_dp              !! survival-test chi-square
        real(dp) :: pvalue = 1.0_dp             !! right-tail probability
        real(dp) :: observed_minus_expected = 0.0_dp !! smallest group label, weighted O-E
        real(dp) :: variance = 0.0_dp           !! null variance of first score component
        integer :: status = 1                   !! 0 success
        character(len=160) :: message = 'Not estimated'
        integer :: df = 0
        integer :: nobs = 0
        integer :: nstrata = 0
        integer, allocatable :: group_labels(:)  !! sorted labels; last is reference
        real(dp), allocatable :: score(:)        !! weighted O-E, first df groups
        real(dp), allocatable :: covariance(:,:) !! null covariance of score
        character(len=8) :: weight_type = 'logrank'
        real(dp) :: fh_p = 0.0_dp
        real(dp) :: fh_q = 0.0_dp
    end type survdiff_results

    type :: cumincidence_results
        !! Aalen-Johansen competing-risks cumulative incidence.
        real(dp), allocatable :: times(:)           !! all observed event/censor times, increasing (m)
        real(dp), allocatable :: cinc(:,:)          !! cumulative incidence (m, n_causes)
        real(dp), allocatable :: cinc_se(:,:)       !! statsmodels/Dinse-Larson SE, absent if weighted
        real(dp), allocatable :: survival(:)        !! overall event-free survival at times, (m)
        real(dp), allocatable :: n_risk(:)          !! weighted risk sets (m)
        real(dp), allocatable :: n_events(:,:)      !! cause-specific weighted events (m, n_causes)
        integer :: nobs = 0                        !! observations
        integer :: n_causes = 0                    !! maximum positive event code
        integer :: status = 1                      !! 0 success, nonzero input error
        character(len=160) :: message = 'Not estimated'
    contains
        procedure :: predict => cif_predict
    end type cumincidence_results

    type :: phreg_results
        real(dp), allocatable :: params(:)      !! Cox log hazard ratios, k
        real(dp), allocatable :: bse(:)         !! model-based or cluster-robust standard errors, k
        real(dp), allocatable :: cov_params(:,:) !! selected covariance estimate, k x k
        real(dp), allocatable :: naive_cov_params(:,:) !! original information covariance, if clustered
        character(len=12) :: cov_type = 'nonrobust'
        integer :: n_clusters = 0
        real(dp), allocatable :: hazard_ratios(:) !! exp(params), k
        real(dp), allocatable :: zvalues(:)     !! parameter z scores
        real(dp), allocatable :: pvalues(:)     !! two-sided asymptotic p-values
        real(dp), allocatable :: baseline_times(:) !! distinct event times, by stratum
        real(dp), allocatable :: baseline_cumulative_hazard(:) !! Breslow cumulative baseline hazard
        real(dp), allocatable :: baseline_survival(:) !! exp(-baseline cumulative hazard)
        integer, allocatable :: baseline_strata(:) !! stratum label corresponding to each baseline time
        real(dp) :: llf = 0.0_dp                 !! Cox log partial likelihood
        real(dp) :: gradient_inf_norm = 0.0_dp  !! maximum absolute score component
        integer :: nobs = 0                     !! observations
        integer :: n_events = 0                 !! uncensored events
        integer :: iterations = 0               !! accepted Newton updates
        integer :: status = 1                   !! 0 success, nonzero error or nonconvergence
        logical :: converged = .false.          !! true on Newton convergence
        character(len=8) :: ties = 'breslow'    !! tie handling: breslow or efron
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: predict_hr => ph_predict_hr
        procedure :: predict_survival => ph_predict_survival
    end type phreg_results

    type :: phreg_diagnostic_results
        real(dp), allocatable :: martingale_residuals(:)  !! event minus expected Breslow events
        real(dp), allocatable :: schoenfeld_residuals(:,:) !! event-only, NaN for censored
        real(dp), allocatable :: score_residuals(:,:)     !! observation-level score contributions
        logical, allocatable :: informative(:)          !! at risk at one or more failures
        real(dp), allocatable :: event_times(:)           !! distinct failure times by stratum
        integer, allocatable :: event_strata(:)
        real(dp), allocatable :: weighted_covariate_averages(:,:) !! risk-set mean at each failure
        real(dp), allocatable :: model_score(:)           !! exact partial likelihood gradient
        real(dp), allocatable :: information(:,:)         !! negative partial likelihood Hessian
        integer, allocatable :: cluster_labels(:)         !! sorted informative cluster labels
        real(dp), allocatable :: cluster_scores(:,:)      !! one row per informative cluster
        real(dp), allocatable :: naive_covariance(:,:)    !! inverse information (if groups supplied)
        real(dp), allocatable :: robust_covariance(:,:)   !! CR0 sandwich (if groups supplied)
        integer :: nobs = 0
        integer :: n_clusters = 0
        integer :: status = 1                            !! 0 success, 1 invalid data, 2 covariance failure
        logical :: statsmodels_compat = .false.
        character(len=8) :: ties = 'breslow'
        character(len=160) :: message = 'Not computed'
    end type phreg_diagnostic_results

    type, extends(phreg_results) :: phreg_regularized_results
        real(dp), allocatable :: penalized_params(:) !! coefficients before optional unpenalized refit
        real(dp), allocatable :: alpha(:)            !! coefficient-specific penalty weights
        integer, allocatable :: selected(:)          !! one-based indices selected by penalized fit
        real(dp) :: l1_wt = 1.0_dp
        real(dp) :: penalized_llf = -huge(1.0_dp)
        real(dp) :: penalty = 0.0_dp
        real(dp) :: objective = huge(1.0_dp)         !! penalized objective at penalized_params
        real(dp) :: kkt_inf_norm = huge(1.0_dp)      !! stationarity residual at penalized_params
        integer :: inner_sweeps = 0
        logical :: refitted = .false.
    end type phreg_regularized_results

contains

    function survfunc_right(time, event, entry) result(res)
        !! Kaplan-Meier with optional left truncation: entry < time at risk.
        real(dp), intent(in) :: time(:)             !! event/censor times, size n
        integer, intent(in) :: event(:)            !! 1 event, 0 right censored, size n
        real(dp), intent(in), optional :: entry(:) !! risk entry times, size n; default no truncation
        type(survfunc_results) :: res
        real(dp), allocatable :: entry0(:), times(:), survival(:), se(:)
        integer, allocatable :: nr(:), de(:)
        integer :: n, m, j, d, risk
        real(dp) :: s, green, t
        n=size(time)
        res%nobs=n
        if (.not. valid_observations(time,event,entry)) then
            res%message='Invalid time, censoring indicator, or entry time'
            return
        end if
        allocate(entry0(n))
        entry0=-huge(1.0_dp)
        if (present(entry)) entry0=entry
        call event_grid(time,event,times)
        m=size(times)
        allocate(survival(m),se(m),nr(m),de(m))
        s=1.0_dp
        green=0.0_dp
        do j=1,m
            t=times(j)
            risk=count(entry0<t .and. time>=t)
            d=count(event==1 .and. time==t)
            if (risk<d .or. risk==0) then
                res%message='Event occurs outside a valid risk set'
                return
            end if
            s=s*(1.0_dp-real(d,dp)/real(risk,dp))
            if (risk>d) green=green+real(d,dp)/(real(risk,dp)*real(risk-d,dp))
            survival(j)=s
            se(j)=s*sqrt(green)
            nr(j)=risk
            de(j)=d
        end do
        res%surv_times=times
        res%surv_prob=survival
        res%surv_prob_se=se
        res%n_risk=nr
        res%n_events=de
        res%status=0
        res%message='Converged'
    end function survfunc_right

    function km_predict(self, query_times) result(survival)
        !! Right-continuous Kaplan-Meier step function, S(t)=1 before first event.
        class(survfunc_results), intent(in) :: self !! fitted survival estimate
        real(dp), intent(in) :: query_times(:)       !! requested times, length m
        real(dp) :: survival(size(query_times))     !! estimated S at requested times
        integer :: i, j
        survival=1.0_dp
        if (.not. allocated(self%surv_times)) return
        do i=1,size(query_times)
            do j=1,size(self%surv_times)
                if (self%surv_times(j)>query_times(i)) exit
                survival(i)=self%surv_prob(j)
            end do
        end do
    end function km_predict

    function km_quantile(self, p) result(value)
        !! First event time at which S(t) < 1-p (strict SAS/statsmodels convention).
        class(survfunc_results), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp) :: value
        integer :: j
        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. km_curve_ready(self)) return
        if (.not. ieee_is_finite(p)) return
        if (p<0.0_dp .or. p>1.0_dp) return
        do j=1,size(self%surv_times)
            if (self%surv_prob(j)<1.0_dp-p) then
                value=self%surv_times(j)
                return
            end if
        end do
    end function km_quantile

    function km_quantile_ci(self, p, alpha, method) result(res)
        !! Invert transformed pointwise normal tests at observed event times.
        class(survfunc_results), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: method
        type(surv_quantile_ci_results) :: res
        real(dp) :: a, q, critical, target, s, se, diff, invderiv
        integer :: j, first, last, m
        character(len=:), allocatable :: meth
        res%lower=ieee_value(0.0_dp,ieee_quiet_nan)
        res%upper=res%lower
        res%estimate=res%lower
        if (.not. km_inference_ready(self)) then
            res%message='Invalid or unfitted Kaplan-Meier estimate'
            return
        end if
        if (.not. ieee_is_finite(p)) then
            res%message='Invalid quantile probability'
            return
        end if
        q=1.0_dp-p
        if (p<=0.0_dp .or. p>=1.0_dp .or. q<=0.0_dp .or. q>=1.0_dp) then
            res%message='Quantile CI requires a representable interior probability'
            return
        end if
        res%estimate=self%quantile(p)
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not. ieee_is_finite(a)) then
            res%message='Invalid alpha'
            return
        end if
        if (a<=0.0_dp .or. a>=1.0_dp .or. 0.5_dp*a<=0.0_dp) then
            res%message='Alpha must be between zero and one'
            return
        end if
        res%alpha=a
        res%p=p
        meth='cloglog'
        if (present(method)) meth=km_lowercase(method)
        select case(meth)
        case('cloglog','linear','log','logit','asinsqrt')
            res%method=meth
        case default
            res%message='Unknown quantile confidence interval transformation'
            return
        end select
        ! Inverse survival avoids rounding 1-alpha/2 to one for very small alpha.
        critical=normal_isf(0.5_dp*a)
        target=km_transform(q,meth)
        first=0
        last=0
        m=size(self%surv_times)
        do j=1,m
            s=self%surv_prob(j)
            se=self%surv_prob_se(j)
            if (s<=0.0_dp .or. s>=1.0_dp) cycle
            if (.not. ieee_is_finite(se)) cycle
            if (se<=0.0_dp) cycle
            diff=abs(km_transform(s,meth)-target)
            select case(meth)
            case('cloglog')
                invderiv=-s*log(s)
            case('linear')
                invderiv=1.0_dp
            case('log')
                invderiv=s
            case('logit')
                invderiv=s*(1.0_dp-s)
            case('asinsqrt')
                invderiv=2.0_dp*sqrt(s)*sqrt(1.0_dp-s)
            case default
                invderiv=0.0_dp
            end select
            ! Equivalent to abs(Z)<=critical without division by a tiny SE.
            if (diff*invderiv<=critical*se) then
                if (first==0) first=j
                last=j
                res%n_accepted=res%n_accepted+1
            end if
        end do
        res%status=0
        if (first==0) then
            res%message='No event time accepted by quantile test inversion'
            return
        end if
        res%lower=self%surv_times(first)
        if (last==m) then
            res%upper=ieee_value(0.0_dp,ieee_positive_inf)
        else
            res%upper=self%surv_times(last+1)
        end if
        res%estimable=.true.
        res%message='Computed'
    end function km_quantile_ci

    function km_simultaneous_cb(self, alpha, method, transform) result(res)
        !! 95% Hall-Wellner bands, on the survival probability scale.
        class(survfunc_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: transform
        type(surv_band_results) :: res
        real(dp), parameter :: critical=1.3581_dp, half_pi=0.5_dp*acos(-1.0_dp)
        real(dp) :: a, s, se, nr, green, scale, h, theta, f, k, nan
        integer :: j, m
        character(len=:), allocatable :: meth, trans
        if (.not. km_inference_ready(self)) then
            res%message='Invalid or unfitted Kaplan-Meier estimate'
            return
        end if
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not. ieee_is_finite(a)) then
            res%message='Invalid alpha'
            return
        end if
        if (a/=0.05_dp) then
            res%message='Hall-Wellner bands currently require alpha=0.05'
            return
        end if
        meth='hw'
        if (present(method)) meth=km_lowercase(method)
        if (meth/='hw') then
            res%message='Only the Hall-Wellner (hw) method is supported'
            return
        end if
        trans='log'
        if (present(transform)) trans=km_lowercase(transform)
        if (trans/='log' .and. trans/='arcsin') then
            res%message='Unknown Hall-Wellner transformation'
            return
        end if
        if (.not. allocated(self%n_risk)) then
            res%message='Missing risk-set counts'
            return
        end if
        m=size(self%surv_times)
        if (size(self%n_risk)/=m) then
            res%message='Invalid risk-set counts'
            return
        end if
        if (any(self%n_risk<=0)) then
            res%message='Invalid risk-set counts'
            return
        end if
        res%transform=trans
        allocate(res%lower(m),res%upper(m),res%defined(m))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%lower=nan
        res%upper=nan
        res%defined=.false.
        do j=1,m
            s=self%surv_prob(j)
            se=self%surv_prob_se(j)
            if (s<=0.0_dp .or. s>=1.0_dp) cycle
            if (.not. ieee_is_finite(se)) cycle
            if (se<=0.0_dp) cycle
            nr=real(self%n_risk(j),dp)
            green=(se/s)**2
            scale=critical*(1.0_dp+nr*green)/sqrt(nr)
            if (trans=='log') then
                h=-log(s)
                theta=scale/h
                ! S**exp(+/-theta), without overflowing the intermediate exp.
                res%lower(j)=km_exp_neg_exp(log(h)+theta)
                res%upper(j)=km_exp_neg_exp(log(h)-theta)
            else
                k=0.5_dp*scale*sqrt(s)/sqrt(1.0_dp-s)
                f=asin(sqrt(s))
                res%lower(j)=sin(max(0.0_dp,f-k))**2
                res%upper(j)=sin(min(half_pi,f+k))**2
            end if
            res%defined(j)=.true.
        end do
        res%status=0
        res%message='Computed; undefined endpoints have NaN limits'
    end function km_simultaneous_cb

    logical function km_curve_ready(self) result(ok)
        class(survfunc_results), intent(in) :: self
        ok=.false.
        if (self%status/=0) return
        if (.not. allocated(self%surv_times) .or. .not. allocated(self%surv_prob)) return
        if (size(self%surv_times)/=size(self%surv_prob)) return
        if (.not. all(ieee_is_finite(self%surv_times))) return
        if (.not. all(ieee_is_finite(self%surv_prob))) return
        if (any(self%surv_prob<0.0_dp) .or. any(self%surv_prob>1.0_dp)) return
        ok=.true.
    end function km_curve_ready

    logical function km_inference_ready(self) result(ok)
        class(survfunc_results), intent(in) :: self
        ok=.false.
        if (.not. km_curve_ready(self)) return
        if (.not. allocated(self%surv_prob_se)) return
        if (size(self%surv_prob_se)/=size(self%surv_times)) return
        ok=.true.
    end function km_inference_ready

    pure function km_lowercase(value) result(lower)
        character(len=*), intent(in) :: value
        character(len=:), allocatable :: lower
        integer :: i, ch
        lower=trim(adjustl(value))
        do i=1,len(lower)
            ch=iachar(lower(i:i))
            if (ch>=iachar('A') .and. ch<=iachar('Z')) lower(i:i)=achar(ch+32)
        end do
    end function km_lowercase

    pure real(dp) function km_transform(s, method) result(value)
        real(dp), intent(in) :: s
        character(len=*), intent(in) :: method
        select case(method)
        case('cloglog')
            value=log(-log(s))
        case('linear')
            value=s
        case('log')
            value=log(s)
        case('logit')
            value=log(s)-log(1.0_dp-s)
        case('asinsqrt')
            value=asin(sqrt(s))
        case default
            value=0.0_dp
        end select
    end function km_transform

    pure real(dp) function km_exp_neg_exp(x) result(value)
        real(dp), intent(in) :: x
        ! Far enough into the tail that exp(-exp(x)) rounds to zero,
        ! including subnormals; avoid an overflowing inner exp.
        if (x>log(-log(tiny(1.0_dp)))+1.0_dp) then
            value=0.0_dp
        else
            value=exp(-exp(x))
        end if
    end function km_exp_neg_exp


    function cumincidence_right(time, status, freq_weights) result(res)
        !! Aalen-Johansen cumulative incidence for independent right censoring.
        !! Event codes 1,2,... are competing causes; code 0 denotes censoring.
        !! As in statsmodels, the time grid includes censor-only times.
        real(dp), intent(in) :: time(:)                  !! observed event/censor time (n)
        integer, intent(in) :: status(:)                 !! 0 censored, j>=1 is event cause (n)
        real(dp), intent(in), optional :: freq_weights(:) !! positive observation weights (n)
        type(cumincidence_results) :: res
        real(dp), allocatable :: scratch(:), weights(:), n(:), d(:,:), cum(:,:), s_all(:)
        real(dp) :: key, da, s0, a, ak, prev_s
        real(dp) :: aa, fa, ffa, bb, fb, extra, variance, fj
        integer :: nobs, m, nc, i, j, k, q
        logical :: has_weights, singular_greenwood
        nobs=size(time)
        res%nobs=nobs
        if (nobs==0 .or. size(status)/=nobs) then
            res%message='time and status must be nonempty and have equal lengths'
            return
        end if
        if (.not. all(ieee_is_finite(time)) .or. any(time<0.0_dp) .or. any(status<0)) then
            res%message='Invalid times or event causes'
            return
        end if
        has_weights=present(freq_weights)
        allocate(weights(nobs),scratch(nobs))
        weights=1.0_dp
        if (has_weights) then
            if (size(freq_weights)/=nobs) then
                res%message='Frequency weight length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(freq_weights))) then
                res%message='Nonfinite frequency weights'
                return
            end if
            if (any(freq_weights<=0.0_dp)) then
                res%message='Frequency weights must be positive'
                return
            end if
            weights=freq_weights
        end if
        ! Sorted unique *observed* times, matching CumIncidenceRight.
        scratch=time
        do i=2,nobs
            key=scratch(i)
            j=i-1
            do while(j>=1)
                if (scratch(j)<=key) exit
                scratch(j+1)=scratch(j)
                j=j-1
            end do
            scratch(j+1)=key
        end do
        m=1
        do i=2,nobs
            if (scratch(i)/=scratch(i-1)) m=m+1
        end do
        allocate(res%times(m))
        q=1
        res%times(q)=scratch(1)
        do i=2,nobs
            if (scratch(i)==scratch(i-1)) cycle
            q=q+1
            res%times(q)=scratch(i)
        end do
        nc=maxval(status)
        res%n_causes=nc
        allocate(n(m),d(m,nc),cum(m,nc),s_all(m))
        n=0.0_dp
        d=0.0_dp
        cum=0.0_dp
        s_all=1.0_dp
        prev_s=1.0_dp
        do i=1,m
            n(i)=sum(weights,mask=time>=res%times(i))
            if (n(i)<=0.0_dp) then
                res%message='Empty risk set'
                return
            end if
            do k=1,nc
                d(i,k)=sum(weights,mask=(time==res%times(i) .and. status==k))
            end do
            da=sum(d(i,:))
            if (da>n(i)*(1.0_dp+1.0e-12_dp)) then
                res%message='More events than at risk'
                return
            end if
            if (i>1) cum(i,:)=cum(i-1,:)
            do k=1,nc
                cum(i,k)=cum(i,k)+prev_s*d(i,k)/n(i)
            end do
            prev_s=prev_s*max(0.0_dp,1.0_dp-da/n(i))
            s_all(i)=prev_s
        end do
        res%cinc=cum
        res%survival=s_all
        res%n_risk=n
        res%n_events=d
        if (.not. has_weights) then
            allocate(res%cinc_se(m,nc))
            res%cinc_se=0.0_dp
            do k=1,nc
                aa=0.0_dp
                fa=0.0_dp
                ffa=0.0_dp
                bb=0.0_dp
                fb=0.0_dp
                extra=0.0_dp
                singular_greenwood=.false.
                do i=1,m
                    da=sum(d(i,:))
                    s0=1.0_dp
                    if (i>1) s0=s_all(i-1)
                    if (da>0.0_dp .and. n(i)<=da) singular_greenwood=.true.
                    a=0.0_dp
                    if (.not. singular_greenwood .and. da>0.0_dp) &
                        a=da/(n(i)*(n(i)-da))
                    fj=cum(i,k)
                    aa=aa+a
                    fa=fa+fj*a
                    ffa=ffa+fj*fj*a
                    ak=s0*d(i,k)/(n(i)*n(i))
                    bb=bb+ak
                    fb=fb+fj*ak
                    extra=extra+s0*s0*(n(i)-d(i,k))*d(i,k)/(n(i)*n(i)*n(i))
                    variance=fj*fj*aa-2.0_dp*fj*fa+ffa+extra-2.0_dp*fj*bb+2.0_dp*fb
                    if (singular_greenwood) then
                        res%cinc_se(i,k)=ieee_value(1.0_dp,ieee_quiet_nan)
                    else
                        res%cinc_se(i,k)=sqrt(max(0.0_dp,variance))
                    end if
                end do
            end do
        end if
        res%status=0
        res%message='Converged'
    end function cumincidence_right

    function cif_predict(self, query_times) result(incidence)
        !! Right-continuous cumulative-incidence step functions.
        class(cumincidence_results), intent(in) :: self !! fitted competing-risks model
        real(dp), intent(in) :: query_times(:)           !! requested times (q)
        real(dp), allocatable :: incidence(:,:)         !! cause incidence (q, n_causes)
        integer :: i, j
        allocate(incidence(size(query_times),self%n_causes))
        incidence=0.0_dp
        if (.not. allocated(self%times)) return
        do i=1,size(query_times)
            do j=1,size(self%times)
                if (self%times(j)>query_times(i)) exit
                incidence(i,:)=self%cinc(j,:)
            end do
        end do
    end function cif_predict

    function survdiff(time, event, group, entry, weight_type, strata, fh_p, fh_q) result(res)
        !! Weighted k-sample survival tests, with independent stratum risk sets.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        integer, intent(in) :: group(:)
        real(dp), intent(in), optional :: entry(:)
        character(len=*), intent(in), optional :: weight_type
        integer, intent(in), optional :: strata(:)
        real(dp), intent(in), optional :: fh_p
        real(dp), intent(in), optional :: fh_q
        type(survdiff_results) :: res
        integer, allocatable :: str(:), ord(:), ex(:), en(:), labels(:), gid(:), risk(:), deaths(:)
        real(dp), allocatable :: fraction(:), score(:), cov(:,:), solution(:)
        integer :: n, ng, df, i, j, h, lo, hi, first, last, ie, ix, nr, d, ch
        real(dp) :: p, q, w, s, t, mult, scale
        logical :: ok
        character(len=:), allocatable :: method

        n=size(time)
        res%nobs=n
        if (.not. valid_observations(time,event,entry) .or. size(group)/=n) then
            res%message='Invalid duration, group, or entry data'
            return
        end if
        allocate(str(n),labels(n),gid(n))
        str=0
        if (present(strata)) then
            if (size(strata)/=n) then
                res%message='Invalid strata length'
                return
            end if
            str=strata
        end if
        method='logrank'
        if (present(weight_type)) method=trim(adjustl(weight_type))
        do i=1,len(method)
            ch=iachar(method(i:i))
            if (ch>=iachar('A') .and. ch<=iachar('Z')) method(i:i)=achar(ch+32)
        end do
        select case(method)
        case('logrank','gb','tw','fh')
            res%weight_type=method
        case default
            res%message='Unknown survival-test weight type'
            return
        end select
        p=0.0_dp
        q=0.0_dp
        if (method=='fh') then
            if (.not. present(fh_p)) then
                res%message='Fleming-Harrington requires fh_p'
                return
            end if
            p=fh_p
            if (present(fh_q)) q=fh_q
            if (.not. ieee_is_finite(p) .or. .not. ieee_is_finite(q)) then
                res%message='Nonfinite Fleming-Harrington exponent'
                return
            end if
            if (p<0.0_dp .or. q<0.0_dp) then
                res%message='Fleming-Harrington exponents must be nonnegative'
                return
            end if
        else if (present(fh_p) .or. present(fh_q)) then
            res%message='Fleming-Harrington exponents require weight_type=fh'
            return
        end if
        res%fh_p=p
        res%fh_q=q

        ! Assign consecutive group indices in increasing label order.
        call duration_argsort(group,time,ord)
        ng=1
        labels(ng)=group(ord(1))
        gid(ord(1))=ng
        do i=2,n
            ix=ord(i)
            if (group(ix)/=labels(ng)) then
                ng=ng+1
                labels(ng)=group(ix)
            end if
            gid(ix)=ng
        end do
        res%group_labels=labels(:ng)
        if (ng<2) then
            res%message='Survival comparison requires at least two groups'
            return
        end if
        df=ng-1
        res%df=df
        allocate(risk(ng),deaths(ng),fraction(df),score(df),cov(df,df),solution(df))
        score=0.0_dp
        cov=0.0_dp
        call duration_argsort(str,time,ex)
        if (present(entry)) call duration_argsort(str,entry,en)
        ! At each stratum, sweep exits in tied-time batches. Entries strictly
        ! before a batch join its risk set; all exits at the batch leave after it.
        lo=1
        do while (lo<=n)
            hi=lo
            do while (hi<n)
                if (str(ex(hi+1))/=str(ex(lo))) exit
                hi=hi+1
            end do
            res%nstrata=res%nstrata+1
            risk=0
            if (.not. present(entry)) then
                do i=lo,hi
                    h=gid(ex(i))
                    risk(h)=risk(h)+1
                end do
            end if
            ie=lo
            s=1.0_dp
            first=lo
            do while (first<=hi)
                t=time(ex(first))
                last=first
                do while (last<hi)
                    if (time(ex(last+1))/=t) exit
                    last=last+1
                end do
                if (present(entry)) then
                    do while (ie<=hi)
                        ix=en(ie)
                        if (entry(ix)>=t) exit
                        h=gid(ix)
                        risk(h)=risk(h)+1
                        ie=ie+1
                    end do
                end if
                deaths=0
                do i=first,last
                    ix=ex(i)
                    h=gid(ix)
                    deaths(h)=deaths(h)+event(ix)
                end do
                d=sum(deaths)
                nr=sum(risk)
                if (nr<=0 .or. any(deaths>risk)) then
                    res%message='Invalid risk set in survival test'
                    return
                end if
                if (d>0) then
                    w=1.0_dp
                    select case(method)
                    case('gb')
                        w=real(nr,dp)
                    case('tw')
                        w=sqrt(real(nr,dp))
                    case('fh')
                        if (p>0.0_dp) w=s**p
                        if (q>0.0_dp) w=w*(1.0_dp-s)**q
                    end select
                    if (nr>1 .and. d<nr) then
                        fraction=real(risk(:df),dp)/real(nr,dp)
                        score=score+w*(real(deaths(:df),dp)-real(d,dp)*fraction)
                        mult=w*w*real(d,dp)*real(nr-d,dp)/real(nr-1,dp)
                        do j=1,df
                            cov(j,j)=cov(j,j)+mult*fraction(j)*real(nr-risk(j),dp)/real(nr,dp)
                            do i=1,j-1
                                cov(i,j)=cov(i,j)-mult*fraction(i)*fraction(j)
                            end do
                        end do
                    end if
                    ! Pooled within-stratum Kaplan-Meier, updated AFTER weighting.
                    s=s*real(nr-d,dp)/real(nr,dp)
                end if
                do i=first,last
                    h=gid(ex(i))
                    risk(h)=risk(h)-1
                end do
                first=last+1
            end do
            lo=hi+1
        end do
        do j=1,df
            do i=1,j-1
                cov(j,i)=cov(i,j)
            end do
        end do
        res%score=score
        res%covariance=cov
        res%observed_minus_expected=score(1)
        res%variance=cov(1,1)
        res%status=2
        res%message='Survival-test covariance is zero or singular'
        scale=maxval(abs(cov))
        if (scale<=0.0_dp .or. .not. ieee_is_finite(scale)) return
        if (df==1) then
            res%chisq=(score(1)/sqrt(scale))**2
        else
            ! Scale out the overall covariance magnitude, including small FH weights.
            call spd_solve(cov/scale,score/sqrt(scale),solution,ok)
            if (.not. ok) return
            res%chisq=max(0.0_dp,dot_product(score/sqrt(scale),solution))
        end if
        if (.not. ieee_is_finite(res%chisq)) return
        if (df==1) then
            res%pvalue=erfc(sqrt(res%chisq/2.0_dp))
        else
            res%pvalue=gammaincc(0.5_dp*real(df,dp),0.5_dp*res%chisq)
        end if
        if (.not. ieee_is_finite(res%pvalue)) return
        res%status=0
        res%message='Converged'
    end function survdiff

    subroutine duration_argsort(key, time, order)
        !! Stable merge sort of indices by integer key, then real time.
        integer, intent(in) :: key(:)
        real(dp), intent(in) :: time(:)
        integer, allocatable, intent(out) :: order(:)
        integer, allocatable :: work(:)
        integer :: n, width, lo, mid, hi, i, j, k, a, b
        logical :: take_left
        n=size(key)
        allocate(order(n),work(n))
        order=[(i,i=1,n)]
        width=1
        do while (width<n)
            lo=1
            do while (lo<=n)
                mid=min(lo+width-1,n)
                hi=min(mid+width,n)
                i=lo
                j=mid+1
                do k=lo,hi
                    if (i>mid) then
                        take_left=.false.
                    else if (j>hi) then
                        take_left=.true.
                    else
                        a=order(i)
                        b=order(j)
                        take_left=key(a)<key(b) .or. (key(a)==key(b) .and. time(a)<=time(b))
                    end if
                    if (take_left) then
                        work(k)=order(i)
                        i=i+1
                    else
                        work(k)=order(j)
                        j=j+1
                    end if
                end do
                lo=hi+1
            end do
            order=work
            if (width>n/2) exit
            width=2*width
        end do
    end subroutine duration_argsort

    function phreg_fit(time, event, exog, ties, entry, strata, offset, max_iter, tol, groups) result(res)
        !! Cox PH MLE with Breslow/Efron ties and delayed entry / strata / offsets.
        !! No intercept: a constant exog column makes the information singular.
        real(dp), intent(in) :: time(:)              !! event/censor times, length n
        integer, intent(in) :: event(:)             !! 1 event, 0 censored, length n
        real(dp), intent(in) :: exog(:,:)           !! regression predictors, shape (n,k)
        character(len=*), intent(in), optional :: ties !! breslow (default) or efron
        real(dp), intent(in), optional :: entry(:)  !! left-truncation times, length n
        integer, intent(in), optional :: strata(:)  !! strata labels, length n
        real(dp), intent(in), optional :: offset(:) !! fixed log-hazard offsets, length n
        integer, intent(in), optional :: max_iter   !! Newton iteration limit; default 100
        real(dp), intent(in), optional :: tol       !! score/step tolerance, default 1e-9
        integer, intent(in), optional :: groups(:) !! cluster labels for CR0 inference
        type(phreg_results) :: res
        type(phreg_diagnostic_results) :: diag
        real(dp), allocatable :: left(:), off(:), beta(:), grad(:), info(:,:), delta(:), trial(:)
        real(dp), allocatable :: inverse(:,:), trial_grad(:), trial_info(:,:)
        real(dp), allocatable :: event_times(:)
        integer, allocatable :: str(:), event_strata(:)
        integer :: n, k, it, maxit, trial_it, m, j, bstatus
        real(dp) :: ll, trial_ll, alpha, tolerance, gnorm, stepnorm
        logical :: ok, accepted
        n=size(time)
        k=size(exog,2)
        res%nobs=n
        res%n_events=count(event==1)
        if (present(ties)) res%ties=ties
        if (res%ties/='breslow' .and. res%ties/='efron') then
            res%message='ties must be breslow or efron'
            return
        end if
        if (.not. valid_observations(time,event,entry) .or. size(exog,1)/=n .or. k<1 .or. &
            n<=k .or. count(event==1)<=k) then
            res%message='Invalid Cox data, number of events, or predictor dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(exog))) then
            res%message='Nonfinite Cox covariates'
            return
        end if
        if (present(strata)) then
            if (size(strata)/=n) then
                res%message='Invalid strata length'
                return
            end if
        end if
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Invalid offset length'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite Cox offset'
                return
            end if
        end if
        if (present(groups)) then
            if (size(groups)/=n) then
                res%message='Invalid Cox cluster length'
                return
            end if
        end if
        if (maxval(maxval(exog,dim=1)-minval(exog,dim=1))<tiny(1.0_dp)) then
            res%message='Constant predictor not identifiable in Cox regression'
            return
        end if
        do j=1,k
            if (maxval(exog(:,j))-minval(exog(:,j))<=1.0e-12_dp) then
                res%message='Constant predictor not identifiable in Cox regression'
                return
            end if
        end do
        allocate(left(n),off(n),str(n),beta(k),grad(k),info(k,k),delta(k),trial(k), &
            trial_grad(k),trial_info(k,k))
        left=-huge(1.0_dp)
        if (present(entry)) left=entry
        off=0.0_dp
        if (present(offset)) off=offset
        str=1
        if (present(strata)) str=strata
        call stratified_event_grid(time,event,str,event_times,event_strata)
        m=size(event_times)
        if (m==0) then
            res%message='No observed failure times'
            return
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<=0 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid iteration controls'
            return
        end if
        beta=0.0_dp
        call cox_evaluate(time,event,exog,left,str,off,event_times,event_strata, &
            res%ties,beta,ll,grad,info,bstatus)
        if (bstatus/=0) then
            res%message='Invalid Cox risk set at initial parameters'
            return
        end if
        do it=1,maxit
            gnorm=maxval(abs(grad))
            if (gnorm<=tolerance) then
                res%converged=.true.
                exit
            end if
            call spd_solve(info,grad,delta,ok)
            if (.not. ok) then
                res%message='Singular or nonpositive Cox information matrix'
                exit
            end if
            accepted=.false.
            alpha=1.0_dp
            do trial_it=1,40
                trial=beta+alpha*delta
                call cox_evaluate(time,event,exog,left,str,off,event_times,event_strata, &
                    res%ties,trial,trial_ll,trial_grad,trial_info,bstatus)
                if (bstatus==0) then
                    if (trial_ll>=ll-1.0e-12_dp .and. ieee_is_finite(trial_ll)) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=alpha/2.0_dp
            end do
            if (.not. accepted) then
                res%message='Cox Newton line search failed'
                exit
            end if
            stepnorm=maxval(abs(alpha*delta))
            beta=trial
            ll=trial_ll
            grad=trial_grad
            info=trial_info
            res%iterations=it
            if (maxval(abs(grad))<=max(1.0e-8_dp,10.0_dp*tolerance) .or. &
                stepnorm<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                res%converged=.true.
                exit
            end if
        end do
        res%gradient_inf_norm=maxval(abs(grad))
        res%params=beta
        res%llf=ll
        if (.not. res%converged) then
            if (res%message=='Not fitted') res%message='Cox Newton iteration limit reached'
            return
        end if
        call spd_inverse(info,inverse,ok)
        if (.not. ok) then
            res%message='Cox information covariance is singular'
            res%converged=.false.
            return
        end if
        res%cov_params=inverse
        res%bse=sqrt(max(0.0_dp,[(inverse(j,j),j=1,k)]))
        if (any(res%bse<=0.0_dp)) then
            res%message='Nonpositive estimated Cox standard error'
            res%converged=.false.
            return
        end if
        if (present(groups)) then
            diag=phreg_diagnostics(time,event,exog,beta,ties=res%ties,entry=entry, &
                strata=strata,offset=offset,groups=groups)
            if (diag%status/=0) then
                res%message=diag%message
                return
            end if
            if (any([(diag%robust_covariance(j,j)<=0.0_dp,j=1,k)])) then
                res%message='Nonpositive cluster-robust Cox standard error'
                return
            end if
            res%naive_cov_params=res%cov_params
            res%cov_params=diag%robust_covariance
            res%bse=sqrt([(res%cov_params(j,j),j=1,k)])
            res%cov_type='cluster'
            res%n_clusters=diag%n_clusters
        end if
        res%hazard_ratios=exp(beta)
        res%zvalues=beta/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        call compute_cox_baseline(time,event,exog,left,str,off,event_times,event_strata,beta,res)
        res%status=0
        res%message='Converged'
    end function phreg_fit

    function phreg_diagnostics(time,event,exog,params,ties,entry,strata,offset,groups,statsmodels_compat) result(res)
        !! Residuals at supplied coefficients, optionally with cluster-robust covariance.
        !! Default risk sets and score decomposition agree with the fitted partial likelihood.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in) :: params(:)
        character(len=*), intent(in), optional :: ties
        real(dp), intent(in), optional :: entry(:)
        integer, intent(in), optional :: strata(:)
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: statsmodels_compat
        type(phreg_diagnostic_results) :: res
        real(dp), allocatable :: left(:), off(:), eta(:), risk_weight(:), s1(:), e1(:), mu(:), mean_sum(:)
        real(dp), allocatable :: b(:), be(:), meat(:,:)
        integer, allocatable :: str(:), order(:), labels(:)
        logical, allocatable :: risk(:), failure(:), legacy_keep(:)
        real(dp) :: t, maxeta, s0, e0, denom, frac, a, ae, nan, ll, w
        integer :: n,k,m,j,i,d,step,nsteps,ng,g,istat,ix
        logical :: ok, compat
        n=size(time)
        k=size(params)
        res%nobs=n
        if (present(ties)) then
            if (ties/='breslow' .and. ties/='efron') then
                res%message='ties must be breslow or efron'
                return
            end if
            res%ties=ties
        end if
        if (present(statsmodels_compat)) res%statsmodels_compat=statsmodels_compat
        compat=res%statsmodels_compat
        if (.not. valid_observations(time,event,entry) .or. size(exog,1)/=n .or. size(exog,2)/=k .or. k<1) then
            res%message='Invalid Cox diagnostic data or dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(exog)) .or. .not. all(ieee_is_finite(params))) then
            res%message='Nonfinite Cox covariates or coefficients'
            return
        end if
        if (count(event==1)==0) then
            res%message='No observed failure times'
            return
        end if
        if (present(strata)) then
            if (size(strata)/=n) then
                res%message='Invalid Cox strata length'
                return
            end if
        end if
        if (present(groups)) then
            if (size(groups)/=n) then
                res%message='Invalid Cox cluster length'
                return
            end if
        end if
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Invalid Cox offset length'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite Cox offset'
                return
            end if
        end if
        allocate(left(n),off(n),str(n),eta(n),risk_weight(n),risk(n),failure(n),legacy_keep(n))
        left=-huge(1.0_dp)
        if (present(entry)) left=entry
        off=0.0_dp
        if (present(offset)) off=offset
        str=1
        if (present(strata)) str=strata
        eta=matmul(exog,params)+off
        if (.not. all(ieee_is_finite(eta))) then
            res%message='Nonfinite Cox linear predictors'
            return
        end if
        call stratified_event_grid(time,event,str,res%event_times,res%event_strata)
        m=size(res%event_times)
        allocate(res%martingale_residuals(n),res%schoenfeld_residuals(n,k),res%score_residuals(n,k), &
            res%informative(n),res%weighted_covariate_averages(m,k),res%model_score(k),res%information(k,k))
        allocate(s1(k),e1(k),mu(k),mean_sum(k),b(k),be(k))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%martingale_residuals=real(event,dp)
        res%schoenfeld_residuals=nan
        res%score_residuals=0.0_dp
        res%informative=.false.
        legacy_keep=.false.
        if (compat) then
            do i=1,n
                legacy_keep(i)=any(res%event_strata==str(i) .and. res%event_times<=time(i)) .and. &
                    any(res%event_strata==str(i) .and. res%event_times>=left(i))
            end do
        end if
        do j=1,m
            t=res%event_times(j)
            g=res%event_strata(j)
            risk=str==g .and. left<t .and. time>=t
            failure=str==g .and. event==1 .and. time==t
            d=count(failure)
            res%informative=res%informative .or. risk
            maxeta=maxval(eta,mask=risk)
            risk_weight=0.0_dp
            s1=0.0_dp
            e1=0.0_dp
            do i=1,n
                if (.not. risk(i)) cycle
                w=exp(eta(i)-maxeta)
                risk_weight(i)=w
                s1=s1+w*exog(i,:)
                if (failure(i)) e1=e1+w*exog(i,:)
            end do
            s0=sum(risk_weight)
            e0=sum(risk_weight,mask=failure)
            if (s0<=0.0_dp .or. d==0) then
                res%message='Invalid Cox diagnostic risk set'
                return
            end if
            res%weighted_covariate_averages(j,:)=s1/s0
            ! Aggregate Efron substep contributions before scanning the subjects.
            ! Breslow uses a single substep multiplied by d.
            nsteps=1
            if (res%ties=='efron' .and. .not. compat) nsteps=d
            a=0.0_dp
            ae=0.0_dp
            b=0.0_dp
            be=0.0_dp
            mean_sum=0.0_dp
            do step=0,nsteps-1
                frac=real(step,dp)/real(d,dp)
                denom=s0-frac*e0
                if (denom<=tiny(1.0_dp)) then
                    res%message='Invalid Cox diagnostic tie denominator'
                    return
                end if
                mu=(s1-frac*e1)/denom
                w=real(d,dp)/real(nsteps,dp)
                a=a+w/denom
                ae=ae+w*(1.0_dp-frac)/denom
                b=b+w*mu/denom
                be=be+w*(1.0_dp-frac)*mu/denom
                mean_sum=mean_sum+mu/real(nsteps,dp)
            end do
            do i=1,n
                if (.not. risk(i)) cycle
                w=risk_weight(i)
                if (failure(i)) then
                    res%schoenfeld_residuals(i,:)=exog(i,:)-mean_sum
                    res%score_residuals(i,:)=res%score_residuals(i,:)+ &
                        res%schoenfeld_residuals(i,:)-w*(ae*exog(i,:)-be)
                else
                    res%score_residuals(i,:)=res%score_residuals(i,:)-w*(a*exog(i,:)-b)
                end if
                if (.not. compat) res%martingale_residuals(i)=res%martingale_residuals(i)-real(d,dp)*w/s0
            end do
            if (compat) then
                ! Its baseline function uses the cumulative hazard immediately BEFORE
                ! the most recent failure time, even for later censored subjects.
                if (j<m) then
                    if (res%event_strata(j+1)==g) then
                        do i=1,n
                            if (.not. legacy_keep(i) .or. str(i)/=g .or. time(i)<res%event_times(j+1)) cycle
                            ! Use a log-domain ratio because the row may not be at risk here.
                            w=exp(eta(i)-maxeta+log(real(d,dp)/s0))
                            res%martingale_residuals(i)=res%martingale_residuals(i)-w
                        end do
                    end if
                end if
            end if
        end do
        if (.not. all(ieee_is_finite(res%martingale_residuals)) .or. &
            .not. all(ieee_is_finite(res%score_residuals)) .or. &
            .not. all(ieee_is_finite(res%weighted_covariate_averages))) then
            res%message='Nonfinite Cox diagnostic residuals'
            return
        end if
        call cox_evaluate(time,event,exog,left,str,off,res%event_times,res%event_strata,res%ties, &
            params,ll,res%model_score,res%information,istat)
        if (istat/=0 .or. .not. all(ieee_is_finite(res%model_score))) then
            res%message='Invalid Cox information or score'
            return
        end if
        if (compat) then
            where (.not. legacy_keep) res%martingale_residuals=nan
            do i=1,n
                if (.not. res%informative(i)) res%score_residuals(i,:)=nan
            end do
        end if
        if (present(groups)) then
            res%status=2
            ! Aggregate only informative subjects. Zero-information rows cannot
            ! create new clusters or contaminate the meat with undefined scores.
            call duration_argsort(groups,[(0.0_dp,i=1,n)],order)
            allocate(labels(n))
            ng=0
            do ix=1,n
                i=order(ix)
                if (.not. res%informative(i)) cycle
                if (ng==0) then
                    ng=1
                    labels(ng)=groups(i)
                else if (groups(i)/=labels(ng)) then
                    ng=ng+1
                    labels(ng)=groups(i)
                end if
            end do
            res%n_clusters=ng
            res%cluster_labels=labels(:ng)
            allocate(res%cluster_scores(ng,k))
            res%cluster_scores=0.0_dp
            j=1
            do ix=1,n
                i=order(ix)
                if (.not. res%informative(i)) cycle
                if (groups(i)/=labels(j)) j=j+1
                res%cluster_scores(j,:)=res%cluster_scores(j,:)+res%score_residuals(i,:)
            end do
            if (ng<2) then
                res%message='Cluster covariance requires at least two informative clusters'
                return
            end if
            call spd_inverse(res%information,res%naive_covariance,ok)
            if (.not. ok) then
                res%message='Cox information covariance is singular'
                return
            end if
            meat=matmul(res%cluster_scores,res%naive_covariance)
            res%robust_covariance=matmul(transpose(meat),meat)
            if (.not. all(ieee_is_finite(res%robust_covariance))) then
                res%message='Nonfinite Cox cluster covariance'
                return
            end if
        end if
        res%status=0
        res%message='Computed'
    end function phreg_diagnostics

    function phreg_fit_regularized(time, event, exog, alpha, l1_wt, alpha_vector, ties, entry, strata, &
                                  offset, start_params, refit, max_iter, max_cd_iter, tol, zero_tol) result(res)
        !! Minimize -Cox partial log likelihood/n + sum(alpha_j*(L1*abs(b_j)+(1-L1)*b_j**2/2)).
        !! Proximal Newton with coordinate minimization of the quadratic subproblem and KKT checks.
        real(dp), intent(in) :: time(:)
        integer, intent(in) :: event(:)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in), optional :: alpha             !! scalar penalty, default zero
        real(dp), intent(in), optional :: l1_wt             !! L1 fraction, default one
        real(dp), intent(in), optional :: alpha_vector(:)   !! per-coordinate penalties instead of alpha
        character(len=*), intent(in), optional :: ties
        real(dp), intent(in), optional :: entry(:)
        integer, intent(in), optional :: strata(:)
        real(dp), intent(in), optional :: offset(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter           !! outer Newton limit, default 100
        integer, intent(in), optional :: max_cd_iter        !! inner sweeps limit, default 3000
        real(dp), intent(in), optional :: tol               !! absolute KKT tolerance, default 1e-9
        real(dp), intent(in), optional :: zero_tol          !! post-fit zero threshold, default 1e-10
        type(phreg_regularized_results) :: res
        type(phreg_results) :: reduced
        real(dp), allocatable :: left(:), off(:), b(:), score(:), info(:,:), g(:), h(:,:), a(:), l1(:), l2(:)
        real(dp), allocatable :: z(:), qg(:), direction(:), trial(:), trial_score(:), trial_info(:,:), times(:)
        integer, allocatable :: str(:), groups(:), selected(:)
        real(dp) :: rho, tolerance, ztol, ll, trial_ll, obj, trial_obj, f, change, delta, denom, tau, damp
        real(dp) :: slope, old_l1, new_l1, dn, inner_tol, err, scale, nan
        integer :: n, k, j, it, cd, ls, maxit, maxcd, istat, m, i
        logical :: do_refit, accepted

        n=size(time)
        k=size(exog,2)
        res%nobs=n
        res%n_events=count(event==1)
        if (.not. valid_observations(time,event,entry) .or. size(exog,1)/=n .or. k<1 .or. &
            res%n_events==0 .or. n<2) then
            res%message='Invalid Cox data, dimensions, or no events'
            return
        end if
        if (any(time<0.0_dp) .or. .not. all(ieee_is_finite(exog))) then
            res%message='Negative time or nonfinite Cox covariates'
            return
        end if
        if (present(ties)) then
            if (ties/='breslow' .and. ties/='efron') then
                res%message='ties must be breslow or efron'
                return
            end if
            res%ties=ties
        end if
        if (present(alpha) .and. present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            return
        end if
        allocate(a(k),l1(k),l2(k),b(k),left(n),off(n),str(n),score(k),info(k,k),g(k),h(k,k), &
            z(k),qg(k),direction(k),trial(k),trial_score(k),trial_info(k,k))
        a=0.0_dp
        if (present(alpha)) a=alpha
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=k) then
                res%message='alpha_vector length mismatch'
                return
            end if
            a=alpha_vector
        end if
        rho=1.0_dp
        if (present(l1_wt)) rho=l1_wt
        if (.not. all(ieee_is_finite(a)) .or. any(a<0.0_dp) .or. .not. ieee_is_finite(rho) .or. &
            rho<0.0_dp .or. rho>1.0_dp) then
            res%message='Invalid elastic-net penalty'
            return
        end if
        l1=a*rho
        l2=a*(1.0_dp-rho)
        res%alpha=a
        res%l1_wt=rho
        left=-huge(1.0_dp)
        if (present(entry)) left=entry
        str=1
        if (present(strata)) then
            if (size(strata)/=n) then
                res%message='Invalid strata length'
                return
            end if
            str=strata
        end if
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n .or. .not. all(ieee_is_finite(offset))) then
                res%message='Invalid Cox offset'
                return
            end if
            off=offset
        end if
        b=0.0_dp
        if (present(start_params)) then
            if (size(start_params)/=k .or. .not. all(ieee_is_finite(start_params))) then
                res%message='Invalid starting coefficients'
                return
            end if
            b=start_params
        end if
        maxit=100
        maxcd=3000
        tolerance=1.0e-9_dp
        ztol=1.0e-10_dp
        do_refit=.false.
        if (present(max_iter)) maxit=max_iter
        if (present(max_cd_iter)) maxcd=max_cd_iter
        if (present(tol)) tolerance=tol
        if (present(zero_tol)) ztol=zero_tol
        if (present(refit)) do_refit=refit
        if (maxit<1 .or. maxcd<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. &
            .not. ieee_is_finite(ztol) .or. ztol<0.0_dp) then
            res%message='Invalid regularized Cox iteration controls'
            return
        end if
        call stratified_event_grid(time,event,str,times,groups)
        dn=real(n,dp)
        call cox_evaluate(time,event,exog,left,str,off,times,groups,res%ties,b,ll,score,info,istat)
        if (istat/=0 .or. .not. all(ieee_is_finite(score))) then
            res%status=3
            res%message='Invalid Cox likelihood at initial parameters'
            return
        end if
        obj=cox_enet_objective(ll,dn,b,l1,l2)
        if (.not. ieee_is_finite(obj)) then
            res%status=3
            res%message='Nonfinite penalized objective'
            return
        end if
        res%status=2
        res%message='Regularized Cox iteration limit reached'
        do it=1,maxit
            g=-score/dn+l2*b
            err=cox_enet_kkt(b,g,l1)
            if (err<=tolerance) exit
            h=info/dn
            ! A tiny diagonal stabilization of the local quadratic, not of the target.
            scale=max(1.0_dp,maxval(abs(h)),maxval(l2))
            damp=1.0e-12_dp*scale
            do j=1,k
                h(j,j)=max(0.0_dp,h(j,j))+l2(j)+damp
            end do
            z=b
            qg=g
            inner_tol=max(0.1_dp*tolerance,min(0.01_dp*err,1.0e-5_dp))
            do cd=1,maxcd
                do j=1,k
                    denom=h(j,j)
                    f=z(j)-qg(j)/denom
                    change=sign(max(abs(f)-l1(j)/denom,0.0_dp),f)-z(j)
                    if (abs(change)>0.0_dp) then
                        z(j)=z(j)+change
                        qg=qg+change*h(:,j)
                    end if
                    ! Set exact zero when soft thresholding, avoiding cancellation residue.
                    if (abs(f)<=l1(j)/denom) z(j)=0.0_dp
                end do
                res%inner_sweeps=res%inner_sweeps+1
                if (cox_enet_kkt(z,qg,l1)<=inner_tol) exit
            end do
            direction=z-b
            old_l1=sum(l1*abs(b))
            new_l1=sum(l1*abs(z))
            slope=dot_product(g,direction)+new_l1-old_l1
            if (.not. all(ieee_is_finite(direction)) .or. .not. ieee_is_finite(slope)) then
                res%status=3
                res%message='Nonfinite proximal Newton direction'
                exit
            end if
            if (slope>=0.0_dp) then
                ! In case of a poorly solved quadratic, take a diagonally scaled proximal gradient step.
                denom=max(scale,maxval(sum(abs(h),dim=1)))
                z=b-g/denom
                z=sign(max(abs(z)-l1/denom,0.0_dp),z)
                direction=z-b
                slope=dot_product(g,direction)+sum(l1*abs(z))-old_l1
            end if
            tau=1.0_dp
            accepted=.false.
            do ls=1,50
                if (ls==1) then
                    trial=z
                else
                    trial=b+tau*direction
                end if
                call cox_evaluate(time,event,exog,left,str,off,times,groups,res%ties,trial, &
                    trial_ll,trial_score,trial_info,istat)
                if (istat==0 .and. all(ieee_is_finite(trial_score))) then
                    trial_obj=cox_enet_objective(trial_ll,dn,trial,l1,l2)
                    delta=32.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj))
                    if (ieee_is_finite(trial_obj) .and. trial_obj<=obj+1.0e-4_dp*tau*min(slope,0.0_dp)+delta) then
                        accepted=.true.
                        exit
                    end if
                end if
                tau=0.5_dp*tau
            end do
            if (.not. accepted) then
                res%status=3
                res%message='Regularized Cox line search failed'
                exit
            end if
            b=trial
            ll=trial_ll
            score=trial_score
            info=trial_info
            obj=trial_obj
            res%iterations=it
        end do
        ! Do not lock zero coordinates during iteration. Recheck stationarity after final thresholding.
        where (abs(b)<ztol) b=0.0_dp
        call cox_evaluate(time,event,exog,left,str,off,times,groups,res%ties,b,ll,score,info,istat)
        if (istat/=0 .or. .not. all(ieee_is_finite(score))) then
            res%status=3
            res%message='Invalid final penalized likelihood'
            return
        end if
        res%penalized_params=b
        res%params=b
        res%penalized_llf=ll
        res%llf=ll
        res%penalty=sum(l1*abs(b)+0.5_dp*l2*b*b)
        res%objective=cox_enet_objective(ll,dn,b,l1,l2)
        res%gradient_inf_norm=maxval(abs(score))
        res%kkt_inf_norm=cox_enet_kkt(b,-score/dn+l2*b,l1)
        selected=pack([(j,j=1,k)],abs(b)>0.0_dp)
        res%selected=selected
        res%converged=res%kkt_inf_norm<=tolerance .and. ieee_is_finite(res%objective)
        if (.not. res%converged) return
        res%status=0
        res%message='Converged'
        if (do_refit) then
            m=size(selected)
            if (m>0) then
                reduced=phreg_fit(time,event,exog(:,selected),ties=res%ties,entry=entry,strata=strata, &
                    offset=offset,max_iter=maxit,tol=tolerance)
                if (reduced%status/=0) then
                    res%status=4
                    res%message='Unpenalized selected-model refit failed: '//trim(reduced%message)
                    return
                end if
                b=0.0_dp
                b(selected)=reduced%params
            end if
            allocate(res%cov_params(k,k),res%bse(k),res%zvalues(k),res%pvalues(k))
            res%cov_params=0.0_dp
            res%bse=0.0_dp
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            res%zvalues=nan
            res%pvalues=nan
            if (m>0) then
                do j=1,m
                    do i=1,m
                        res%cov_params(selected(i),selected(j))=reduced%cov_params(i,j)
                    end do
                end do
                res%bse(selected)=reduced%bse
                res%zvalues(selected)=reduced%zvalues
                res%pvalues(selected)=reduced%pvalues
            end if
            call cox_evaluate(time,event,exog,left,str,off,times,groups,res%ties,b,ll,score,info,istat)
            if (istat/=0 .or. .not. all(ieee_is_finite(score))) then
                res%status=4
                res%message='Invalid refitted likelihood'
                return
            end if
            res%params=b
            res%llf=ll
            res%gradient_inf_norm=maxval(abs(score))
            res%refitted=.true.
        end if
        res%hazard_ratios=exp(b)
        call compute_cox_baseline(time,event,exog,left,str,off,times,groups,b,res)
    end function phreg_fit_regularized

    pure real(dp) function cox_enet_objective(ll,n,b,l1,l2) result(obj)
        real(dp), intent(in) :: ll
        real(dp), intent(in) :: n
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: l1(:)
        real(dp), intent(in) :: l2(:)
        obj=-ll/n+sum(l1*abs(b)+0.5_dp*l2*b*b)
    end function cox_enet_objective

    pure real(dp) function cox_enet_kkt(b,g,l1) result(err)
        !! Maximum absolute violation of the subgradient optimality conditions.
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: g(:)
        real(dp), intent(in) :: l1(:)
        integer :: j
        err=0.0_dp
        do j=1,size(b)
            if (b(j)>0.0_dp) then
                err=max(err,abs(g(j)+l1(j)))
            else if (b(j)<0.0_dp) then
                err=max(err,abs(g(j)-l1(j)))
            else
                err=max(err,max(0.0_dp,abs(g(j))-l1(j)))
            end if
        end do
    end function cox_enet_kkt

    function ph_predict_hr(self, exog, offset) result(hr)
        !! Relative hazards at supplied covariates, centered on zero design/offset.
        class(phreg_results), intent(in) :: self  !! fitted Cox model
        real(dp), intent(in) :: exog(:,:)           !! new predictors (n_new,k)
        real(dp), intent(in), optional :: offset(:) !! new offsets, n_new
        real(dp), allocatable :: hr(:)              !! exp(X beta + offset), n_new
        integer :: n
        n=size(exog,1)
        allocate(hr(n))
        hr=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%params)) return
        if (size(exog,2)/=size(self%params)) return
        if (present(offset)) then
            if (size(offset)/=n) return
            hr=exp(matmul(exog,self%params)+offset)
        else
            hr=exp(matmul(exog,self%params))
        end if
    end function ph_predict_hr

    function ph_predict_survival(self, exog, query_times, strata, offset) result(survival)
        !! exp(-H0(t,stratum) * exp(X beta + offset)), shape (n_new,n_times).
        class(phreg_results), intent(in) :: self   !! fitted Cox model
        real(dp), intent(in) :: exog(:,:)            !! new covariates (n_new,k)
        real(dp), intent(in) :: query_times(:)       !! event times at which to predict
        integer, intent(in), optional :: strata(:)  !! requested stratum per new observation
        real(dp), intent(in), optional :: offset(:) !! offset per new observation
        real(dp), allocatable :: survival(:,:)       !! conditional survival (n_new,n_times)
        real(dp), allocatable :: hr(:)
        integer :: n, i, j, z, group
        real(dp) :: h
        n=size(exog,1)
        allocate(survival(n,size(query_times)))
        survival=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%baseline_times)) return
        if (present(strata)) then
            if (size(strata)/=n) return
        end if
        hr=self%predict_hr(exog,offset)
        if (any(.not. ieee_is_finite(hr))) return
        do i=1,n
            group=self%baseline_strata(1)
            if (present(strata)) group=strata(i)
            if (.not. any(self%baseline_strata==group)) cycle
            do j=1,size(query_times)
                h=0.0_dp
                do z=1,size(self%baseline_times)
                    if (self%baseline_strata(z)/=group) cycle
                    if (self%baseline_times(z)>query_times(j)) exit
                    h=self%baseline_cumulative_hazard(z)
                end do
                survival(i,j)=exp(-h*hr(i))
            end do
        end do
    end function ph_predict_survival

    subroutine compute_cox_baseline(time,event,exog,entry,str,offset,event_times,event_strata,beta,res)
        real(dp), intent(in) :: time(:)          !! observation times, n
        integer, intent(in) :: event(:)         !! event indicators, n
        real(dp), intent(in) :: exog(:,:)       !! design (n,k)
        real(dp), intent(in) :: entry(:)        !! entry times, n
        integer, intent(in) :: str(:)          !! strata, n
        real(dp), intent(in) :: offset(:)       !! offset, n
        real(dp), intent(in) :: event_times(:)  !! sorted distinct times by stratum
        integer, intent(in) :: event_strata(:)  !! stratum per event time
        real(dp), intent(in) :: beta(:)         !! log hazard ratios
        class(phreg_results), intent(inout) :: res !! fit to receive baseline arrays
        real(dp), allocatable :: eta(:)
        integer :: j, i, d, group, oldgroup
        real(dp) :: t, den, max_eta, h
        eta=matmul(exog,beta)+offset
        allocate(res%baseline_times(size(event_times)), &
            res%baseline_cumulative_hazard(size(event_times)), &
            res%baseline_survival(size(event_times)),res%baseline_strata(size(event_times)))
        res%baseline_times=event_times
        res%baseline_strata=event_strata
        oldgroup=event_strata(1)
        h=0.0_dp
        do j=1,size(event_times)
            group=event_strata(j)
            t=event_times(j)
            if (group/=oldgroup) h=0.0_dp
            oldgroup=group
            max_eta=-huge(1.0_dp)
            do i=1,size(time)
                if (str(i)==group .and. entry(i)<t .and. time(i)>=t) max_eta=max(max_eta,eta(i))
            end do
            den=0.0_dp
            do i=1,size(time)
                if (str(i)==group .and. entry(i)<t .and. time(i)>=t) den=den+exp(eta(i)-max_eta)
            end do
            d=count(event==1 .and. str==group .and. time==t)
            h=h+real(d,dp)*exp(-max_eta)/den
            res%baseline_cumulative_hazard(j)=h
            res%baseline_survival(j)=exp(-h)
        end do
    end subroutine compute_cox_baseline

    subroutine cox_evaluate(time,event,exog,entry,str,offset,event_times,event_strata,ties,beta,ll,grad,info,status)
        !! Log partial likelihood, score, observed information = - Hessian.
        real(dp), intent(in) :: time(:)              !! failure/censor times, length n
        integer, intent(in) :: event(:)             !! event indicators, length n
        real(dp), intent(in) :: exog(:,:)           !! covariates, shape (n,k)
        real(dp), intent(in) :: entry(:)            !! left entry times, n
        integer, intent(in) :: str(:)               !! strata, n
        real(dp), intent(in) :: offset(:)           !! offsets, n
        real(dp), intent(in) :: event_times(:)       !! distinct sorted event times
        integer, intent(in) :: event_strata(:)      !! corresponding stratum labels
        character(len=*), intent(in) :: ties        !! Breslow or Efron
        real(dp), intent(in) :: beta(:)             !! coefficient vector, k
        real(dp), intent(out) :: ll                 !! log partial likelihood
        real(dp), intent(out) :: grad(:)            !! score, k
        real(dp), intent(out) :: info(:,:)          !! positive observed information, k*k
        integer, intent(out) :: status              !! 0 success
        real(dp), allocatable :: eta(:), s1(:), e1(:), m1(:), s2(:,:), e2(:,:), m2(:,:)
        real(dp) :: t, maxeta, s0, e0, denom, frac, weight
        integer :: k, n, j, i, p, q, d, step, ns
        logical :: at_risk, failure
        n=size(time)
        k=size(beta)
        allocate(eta(n),s1(k),e1(k),m1(k),s2(k,k),e2(k,k),m2(k,k))
        eta=matmul(exog,beta)+offset
        ll=0.0_dp
        grad=0.0_dp
        info=0.0_dp
        status=0
        if (.not. all(ieee_is_finite(eta))) then
            status=1
            return
        end if
        do j=1,size(event_times)
            t=event_times(j)
            d=count(time==t .and. event==1 .and. str==event_strata(j))
            if (d<=0) cycle
            s0=0.0_dp
            e0=0.0_dp
            s1=0.0_dp
            e1=0.0_dp
            s2=0.0_dp
            e2=0.0_dp
            maxeta=-huge(1.0_dp)
            ns=0
            do i=1,n
                if (str(i)/=event_strata(j)) cycle
                at_risk=(entry(i)<t .and. time(i)>=t)
                if (.not. at_risk) cycle
                ns=ns+1
                maxeta=max(maxeta,eta(i))
            end do
            if (ns<d) then
                status=1
                return
            end if
            do i=1,n
                if (str(i)/=event_strata(j)) cycle
                at_risk=(entry(i)<t .and. time(i)>=t)
                if (.not. at_risk) cycle
                failure=(event(i)==1 .and. time(i)==t)
                weight=exp(eta(i)-maxeta)
                s0=s0+weight
                s1=s1+weight*exog(i,:)
                do q=1,k
                    do p=1,k
                        s2(p,q)=s2(p,q)+weight*exog(i,p)*exog(i,q)
                    end do
                end do
                if (.not. failure) cycle
                ll=ll+eta(i)
                grad=grad+exog(i,:)
                e0=e0+weight
                e1=e1+weight*exog(i,:)
                do q=1,k
                    do p=1,k
                        e2(p,q)=e2(p,q)+weight*exog(i,p)*exog(i,q)
                    end do
                end do
            end do
            do step=0,d-1
                frac=0.0_dp
                if (ties=='efron') frac=real(step,dp)/real(d,dp)
                denom=s0-frac*e0
                if (denom<=tiny(1.0_dp)) then
                    status=1
                    return
                end if
                ll=ll-maxeta-log(denom)
                m1=(s1-frac*e1)/denom
                m2=(s2-frac*e2)/denom
                grad=grad-m1
                do q=1,k
                    do p=1,k
                        info(p,q)=info(p,q)+m2(p,q)-m1(p)*m1(q)
                    end do
                end do
            end do
        end do
        if (.not. ieee_is_finite(ll) .or. .not. all(ieee_is_finite(info))) status=1
    end subroutine cox_evaluate

    subroutine spd_solve(a,b,x,ok)
        !! Cholesky solve for small observed-information matrices.
        real(dp), intent(in) :: a(:,:)             !! symmetric positive definite matrix (k,k)
        real(dp), intent(in) :: b(:)               !! right-hand side (k)
        real(dp), intent(out) :: x(:)              !! solution, k
        logical, intent(out) :: ok                 !! true if decomposition succeeds
        real(dp) :: l(size(b),size(b)), y(size(b)), ss, threshold
        integer :: i,j,k,n
        n=size(b)
        ok=.false.
        l=0.0_dp
        x=0.0_dp
        threshold=1.0e-13_dp*max(1.0_dp,maxval(abs(a)))
        do i=1,n
            do j=1,i
                ss=a(i,j)
                do k=1,j-1
                    ss=ss-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (ss<=threshold .or. .not. ieee_is_finite(ss)) return
                    l(i,j)=sqrt(ss)
                else
                    l(i,j)=ss/l(j,j)
                end if
            end do
        end do
        do i=1,n
            ss=b(i)
            do j=1,i-1
                ss=ss-l(i,j)*y(j)
            end do
            y(i)=ss/l(i,i)
        end do
        do i=n,1,-1
            ss=y(i)
            do j=i+1,n
                ss=ss-l(j,i)*x(j)
            end do
            x(i)=ss/l(i,i)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine spd_solve

    subroutine spd_inverse(a,inverse,ok)
        real(dp), intent(in) :: a(:,:)              !! information (k,k)
        real(dp), allocatable, intent(out) :: inverse(:,:) !! covariance inverse (k,k)
        logical, intent(out) :: ok                  !! positive definite
        real(dp) :: b(size(a,1)), x(size(a,1))
        integer :: k,j
        k=size(a,1)
        allocate(inverse(k,k))
        inverse=0.0_dp
        do j=1,k
            b=0.0_dp
            b(j)=1.0_dp
            call spd_solve(a,b,x,ok)
            if (.not. ok) return
            inverse(:,j)=x
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
        ok=.true.
    end subroutine spd_inverse

    logical function valid_observations(time,event,entry) result(ok)
        real(dp), intent(in) :: time(:)             !! observed times
        integer, intent(in) :: event(:)            !! 0/1 event status
        real(dp), intent(in), optional :: entry(:) !! optional delayed entries
        integer :: n
        n=size(time)
        ok=.false.
        if (n==0 .or. size(event)/=n) return
        if (.not. all(ieee_is_finite(time))) return
        if (any(event/=0 .and. event/=1)) return
        if (present(entry)) then
            if (size(entry)/=n) return
            if (.not. all(ieee_is_finite(entry))) return
            if (any(entry>=time)) return
        end if
        ok=.true.
    end function valid_observations

    subroutine event_grid(time,event,times)
        !! Gather sorted distinct event times.
        real(dp), intent(in) :: time(:)             !! observed times
        integer, intent(in) :: event(:)            !! 0/1 status
        real(dp), allocatable, intent(out) :: times(:) !! event-time grid
        real(dp), allocatable :: scratch(:)
        real(dp) :: key
        integer :: m, i, j, nd
        m=count(event==1)
        allocate(scratch(m))
        scratch=pack(time,event==1)
        do i=2,m
            key=scratch(i)
            j=i-1
            do while(j>=1)
                if (scratch(j)<=key) exit
                scratch(j+1)=scratch(j)
                j=j-1
            end do
            scratch(j+1)=key
        end do
        nd=0
        do i=1,m
            if (i>1) then
                if (scratch(i)==scratch(i-1)) cycle
            end if
            nd=nd+1
        end do
        allocate(times(nd))
        j=0
        do i=1,m
            if (i>1) then
                if (scratch(i)==scratch(i-1)) cycle
            end if
            j=j+1
            times(j)=scratch(i)
        end do
    end subroutine event_grid

    subroutine stratified_event_grid(time,event,str,times,groups)
        !! Distinct events sorted by stratum and event time.
        real(dp), intent(in) :: time(:)             !! observation times
        integer, intent(in) :: event(:)            !! status
        integer, intent(in) :: str(:)              !! integer stratum label
        real(dp), allocatable, intent(out) :: times(:) !! sorted unique event times
        integer, allocatable, intent(out) :: groups(:) !! corresponding stratum
        real(dp), allocatable :: tmp_time(:)
        integer, allocatable :: tmp_group(:)
        integer :: m, i,j,nd,gkey
        real(dp) :: tkey
        m=count(event==1)
        allocate(tmp_time(m),tmp_group(m))
        tmp_time=pack(time,event==1)
        tmp_group=pack(str,event==1)
        do i=2,m
            tkey=tmp_time(i)
            gkey=tmp_group(i)
            j=i-1
            do while(j>=1)
                if (tmp_group(j)<gkey) exit
                if (tmp_group(j)==gkey .and. tmp_time(j)<=tkey) exit
                tmp_time(j+1)=tmp_time(j)
                tmp_group(j+1)=tmp_group(j)
                j=j-1
            end do
            tmp_time(j+1)=tkey
            tmp_group(j+1)=gkey
        end do
        nd=0
        do i=1,m
            if (i>1) then
                if (tmp_time(i)==tmp_time(i-1) .and. tmp_group(i)==tmp_group(i-1)) cycle
            end if
            nd=nd+1
        end do
        allocate(times(nd),groups(nd))
        j=0
        do i=1,m
            if (i>1) then
                if (tmp_time(i)==tmp_time(i-1) .and. tmp_group(i)==tmp_group(i-1)) cycle
            end if
            j=j+1
            times(j)=tmp_time(i)
            groups(j)=tmp_group(i)
        end do
    end subroutine stratified_event_grid
end module statsmodels_duration
