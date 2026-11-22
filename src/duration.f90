! SPDX-License-Identifier: MIT
! Selected statsmodels.duration algorithms:
! - SurvfuncRight: Kaplan-Meier product-limit estimate and Greenwood SE
! - survdiff: two-sample Mantel-Haenszel log-rank test
! - CumIncidenceRight: Aalen-Johansen competing-risks incidence
! - PHReg: Cox proportional hazards via analytic Newton partial likelihood,
!   Breslow/Efron ties, optional delayed entry, strata, and log-hazard offsets.
module statsmodels_duration
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: survfunc_right, survfunc_results, survdiff, survdiff_results
    public :: cumincidence_right, cumincidence_results
    public :: phreg_fit, phreg_results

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
    end type survfunc_results

    type :: survdiff_results
        real(dp) :: chisq = 0.0_dp              !! one-degree-of-freedom log-rank chi-square
        real(dp) :: pvalue = 1.0_dp             !! right-tail probability
        real(dp) :: observed_minus_expected = 0.0_dp !! group-1 observed minus expected
        real(dp) :: variance = 0.0_dp           !! null variance of observed minus expected
        integer :: status = 1                   !! 0 success
        character(len=160) :: message = 'Not estimated'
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
        real(dp), allocatable :: bse(:)         !! information-based standard errors, k
        real(dp), allocatable :: cov_params(:,:) !! inverse observed information, k x k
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

    function survdiff(time, event, group, entry) result(res)
        !! Two-sample unweighted log-rank (Mantel-Haenszel) test.
        real(dp), intent(in) :: time(:)             !! observed follow-up times, length n
        integer, intent(in) :: event(:)            !! event indicator (0/1), length n
        integer, intent(in) :: group(:)            !! two arbitrary group labels, length n
        real(dp), intent(in), optional :: entry(:) !! optional left entry times, length n
        type(survdiff_results) :: res
        real(dp), allocatable :: times(:), entry0(:)
        integer :: n, g1, j, nr, nr1, d, d1
        real(dp) :: t, e, v, om
        n=size(time)
        if (.not. valid_observations(time,event,entry) .or. size(group)/=n) then
            res%message='Invalid duration, group, or entry data'
            return
        end if
        if (n==0) return
        g1=minval(group)
        if (count(group/=g1)==0) then
            res%message='Log-rank test requires two groups'
            return
        end if
        if (any(group/=g1 .and. group/=minval(group,mask=group/=g1))) then
            res%message='Only two-group log-rank test supported'
            return
        end if
        allocate(entry0(n))
        entry0=-huge(1.0_dp)
        if (present(entry)) entry0=entry
        call event_grid(time,event,times)
        om=0.0_dp
        v=0.0_dp
        do j=1,size(times)
            t=times(j)
            nr=count(entry0<t .and. time>=t)
            nr1=count(entry0<t .and. time>=t .and. group==g1)
            d=count(time==t .and. event==1)
            d1=count(time==t .and. event==1 .and. group==g1)
            if (nr<d .or. nr==0) then
                res%message='Invalid risk set in log-rank test'
                return
            end if
            e=real(nr1,dp)*real(d,dp)/real(nr,dp)
            om=om+real(d1,dp)-e
            if (nr>1) v=v+real(d,dp)*real(nr-d,dp)*real(nr1,dp)*real(nr-nr1,dp) &
                / (real(nr,dp)**2*real(nr-1,dp))
        end do
        if (v<=0.0_dp) then
            res%message='Log-rank variance is zero'
            return
        end if
        res%observed_minus_expected=om
        res%variance=v
        res%chisq=om*om/v
        res%pvalue=erfc(sqrt(res%chisq/2.0_dp))
        res%status=0
        res%message='Converged'
    end function survdiff

    function phreg_fit(time, event, exog, ties, entry, strata, offset, max_iter, tol) result(res)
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
        type(phreg_results) :: res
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
        res%hazard_ratios=exp(beta)
        res%zvalues=beta/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        call compute_cox_baseline(time,event,exog,left,str,off,event_times,event_strata,beta,res)
        res%status=0
        res%message='Converged'
    end function phreg_fit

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
        type(phreg_results), intent(inout) :: res !! fit to receive baseline arrays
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
