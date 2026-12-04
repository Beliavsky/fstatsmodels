! SPDX-License-Identifier: MIT
! Treatment effects under conditional independence, independent Fortran formulas.
! References: statsmodels.treatment.treatment_effects (BSD-3-Clause),
! Rosenbaum & Rubin (1983), Robins, Rotnitzky & Zhao (1994).
! No Python source has been copied.
!
! Point estimation and HC0 joint estimating-equation (GMM) inference.
! The block-triangular Jacobian is solved analytically, without a GMM optimizer.
module statsmodels_treatment_effects
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_empirical_histogram, only : quantiles
    use statsmodels_regression, only : ols, wls, regression_results
    use statsmodels_glm, only : glm_binomial, glm_results
    use statsmodels_discrete, only : probit_fit, discrete_results, probit_loglike_score_info
    use statsmodels_binary_margins, only : link_derivatives
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : svd
    use scifort_normal, only : normal_sf, normal_isf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: teffects_fit, treatment_effects_fit, treatment_effects_results

    public :: overlap_summary, balance_table, te_overlap_results, te_balance_results

    type :: te_overlap_results
        integer :: status=1, nobs(2)=0, n_below(2)=0, n_above(2)=0
        real(dp) :: ps_bounds(2)=[0.001_dp,0.999_dp]
        real(dp) :: minimum(2)=0.0_dp, q25(2)=0.0_dp, median(2)=0.0_dp
        real(dp) :: q75(2)=0.0_dp, maximum(2)=0.0_dp
        character(len=160) :: message='Not computed'
    end type te_overlap_results

    type :: te_balance_results
        integer :: status=1, nobs(2)=0, effect_group=-1
        real(dp) :: ps_bounds(2)=[0.001_dp,0.999_dp]
        real(dp), allocatable :: mean_control(:), mean_treated(:)
        real(dp), allocatable :: mean_control_weighted(:), mean_treated_weighted(:)
        real(dp), allocatable :: smd(:), smd_weighted(:)
        character(len=160) :: message='Not computed'
    end type te_balance_results

    type :: treatment_effects_results
        real(dp) :: ate=0.0_dp                 !! POM1 - POM0 for requested target group
        real(dp) :: pom0=0.0_dp                !! Mean potential outcome without treatment
        real(dp) :: pom1=0.0_dp                !! Mean potential outcome under treatment
        real(dp), allocatable :: propensity(:)  !! Estimated or supplied Pr(T=1|Z), (n)
        real(dp), allocatable :: propensity_raw(:) !! Probabilities before optional clipping
        real(dp) :: ps_bounds(2)=[0.0_dp,1.0_dp] !! (0,1) denotes clipping disabled
        integer :: n_clipped_lower=0, n_clipped_upper=0
        real(dp), allocatable :: propensity_params(:) !! Selection coefficients, if fitted
        real(dp), allocatable :: params0(:)     !! Control-group outcome-model coefficients
        real(dp), allocatable :: params1(:)     !! Treated-group outcome-model coefficients
        real(dp), allocatable :: predicted0(:)  !! Fitted outcome E[Y(0)|X], (n)
        real(dp), allocatable :: predicted1(:)  !! Fitted outcome E[Y(1)|X], (n)
        integer :: nobs=0                      !! Number of records
        integer :: n0=0                        !! Number of untreated records
        integer :: n1=0                        !! Number of treated records
        integer :: effect_group=-1             !! -1 population, 0 controls, 1 treated
        integer :: status=1                    !! 0 successful point estimation
        logical :: fitted_propensity=.false.  !! True if selection was estimated
        character(len=16) :: selection_model='' !! logit, probit, supplied, or empty for RA
        character(len=16) :: method=''         !! ipw, ra, aipw, aipw_wls, ipw_ra
        character(len=160) :: message='Not fitted' !! Error details or OK
        ! Effect order agrees with Python TreatmentEffectResults: ATE, POM0, POM1.
        real(dp), allocatable :: cov_params(:,:), bse(:), zvalues(:), pvalues(:)
        logical :: inference_valid=.false.
        character(len=160) :: inference_message='Inference not computed'
        integer, allocatable :: treatment(:) !! Original treatment ordering for diagnostics
        real(dp), allocatable :: selection_exog(:,:) !! Fitted selection-model design
    contains
        procedure :: overlap_summary => te_overlap_summary
        procedure :: balance_table => te_balance_table
        procedure :: conf_int => te_conf_int
    end type treatment_effects_results

    interface treatment_effects_fit
        module procedure teffects_fit
    end interface
contains
    function teffects_fit(y,x,treatment,method,propensity,propensity_exog,effect_group,inference,ps_bounds, &
        selection_model) result(out)
        !! Fit binary-treatment potential-outcome means; conditional ignorability
        !! and positivity are identification assumptions, not established by fit.
        real(dp), intent(in) :: y(:)                        !! Response observations (n)
        real(dp), intent(in) :: x(:,:)                      !! Outcome regressors including any intercept (n,k)
        integer, intent(in) :: treatment(:)                !! Zero/one treatment indicator (n)
        character(len=*), intent(in) :: method            !! ipw, ra, aipw, aipw_wls, ipw_ra
        real(dp), intent(in), optional :: propensity(:)    !! Pr(T=1|Z), length n; not needed for ra
        real(dp), intent(in), optional :: propensity_exog(:,:) !! Selection design (n,q), includes intercept
        integer, intent(in), optional :: effect_group     !! -1 all (default), 0 untreated, 1 treated
        logical, intent(in), optional :: inference         !! Default true; false requests point estimates only
        real(dp), intent(in), optional :: ps_bounds(:)    !! Optional strict interior clipping bounds (2)
        character(len=*), intent(in), optional :: selection_model !! logit (default) or probit
        type(treatment_effects_results) :: out            !! Point estimates and diagnostics
        type(regression_results) :: ols0,ols1
        type(glm_results) :: logistic
        type(discrete_results) :: probit
        real(dp), allocatable :: zscaled(:,:), zscale(:), beta(:), score(:), candidate(:), newscore(:)
        real(dp) :: ll, trial_ll
        integer :: it
        logical :: valid, trial_valid
        character(len=:), allocatable :: link
        real(dp), allocatable :: prob(:), w0(:), w1(:), pred0(:), pred1(:), target(:)
        integer, allocatable :: i0(:),i1(:)
        integer :: n,k,j,group
        character(len=:), allocatable :: choice
        logical :: need_prob,need_models,do_inference

        n=size(y)
        k=size(x,2)
        out%nobs=n
        out%method=trim(lower(adjustl(method)))
        choice=trim(out%method)
        out%message='Require y(n), X(n,k), binary treatment(n), n>k and k>=1'
        if (n<4 .or. k<1 .or. k>=n .or. size(x,1)/=n .or. size(treatment)/=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            out%message='Response and outcome design must be finite'
            return
        end if
        if (any(treatment/=0 .and. treatment/=1)) then
            out%message='Treatment indicator must be 0 or 1'
            return
        end if
        out%n1=count(treatment==1)
        out%n0=n-out%n1
        group=-1
        if (present(effect_group)) group=effect_group
        out%message='effect_group must be -1, 0, or 1'
        if (group < -1 .or. group > 1) return
        out%effect_group=group
        out%message='Available methods: ipw, ra, aipw, aipw_wls, ipw_ra'
        select case (choice)
        case ('ipw','ra','aipw','aipw_wls','ipw_ra')
        case default
            return
        end select
        if (present(ps_bounds)) then
            out%message='ps_bounds must satisfy 0 < lower < upper < 1'
            if (size(ps_bounds)/=2) return
            if (.not.all(ieee_is_finite(ps_bounds))) return
            if (.not.(ps_bounds(1)>0.0_dp .and. ps_bounds(2)<1.0_dp .and. ps_bounds(1)<ps_bounds(2))) return
            out%ps_bounds=ps_bounds
        end if
        out%message='At least one observation in each treatment group is required'
        if (out%n0==0 .or. out%n1==0) return
        link='logit'
        if (present(selection_model)) link=trim(lower(adjustl(selection_model)))
        out%message='selection_model must be logit or probit'
        if (link/='logit'.and.link/='probit') return
        need_prob=choice/='ra'
        need_models=choice/='ipw'
        if (need_models) then
            out%message='Each group needs more observations than outcome regressors'
            if (min(out%n0,out%n1)<=k) return
        end if
        allocate(i0(out%n0),i1(out%n1),prob(n),target(n))
        i0=pack([(j,j=1,n)],treatment==0)
        i1=pack([(j,j=1,n)],treatment==1)
        prob=0.5_dp
        if (need_prob) then
            if (present(propensity)) then
                out%message='Propensity array must have length n'
                if (size(propensity)/=n) return
                prob=propensity
                out%selection_model='supplied'
            else if (present(propensity_exog)) then
                out%message='Propensity design must have n rows and at least one column'
                if (size(propensity_exog,1)/=n .or. size(propensity_exog,2)<1) return
                if (.not.all(ieee_is_finite(propensity_exog))) then
                    out%message='Propensity design must be finite'
                    return
                end if
                select case(link)
                case('logit')
                    logistic=glm_binomial(real(treatment,dp),propensity_exog)
                    out%message='Logistic propensity regression did not converge'
                    if (logistic%status/=0) return
                    prob=logistic%fittedvalues
                    out%propensity_params=logistic%params
                case('probit')
                    ! Scale columns for fitting, then restore original coefficient units.
                    zscale=maxval(abs(propensity_exog),dim=1)
                    out%message='Probit selection design must have nonzero columns'
                    if (any(zscale==0.0_dp)) return
                    zscaled=propensity_exog/spread(zscale,1,n)
                    probit=probit_fit(real(treatment,dp),zscaled)
                    out%message='Probit propensity regression did not converge'
                    if (probit%status/=0) return
                    ! BFGS can stop at a small but non-negligible score. Polish
                    ! with the observed inverse information at that solution;
                    ! accept only finite steps that reduce the score norm.
                    beta=probit%params
                    allocate(score(size(beta)),newscore(size(beta)))
                    call probit_loglike_score_info(real(treatment,dp),zscaled,beta,ll,score,valid=valid)
                    if (.not.valid) return
                    do it=1,5
                        candidate=beta+matmul(probit%cov_params,score)
                        call probit_loglike_score_info(real(treatment,dp),zscaled,candidate,trial_ll,newscore,valid=trial_valid)
                        if (.not.trial_valid) exit
                        if (maxval(abs(newscore))>=maxval(abs(score))) exit
                        beta=candidate
                        score=newscore
                    end do
                    prob=0.5_dp*erfc(-matmul(zscaled,beta)/sqrt(2.0_dp))
                    out%propensity_params=beta/zscale
                    out%message='Probit coefficients are not representable'
                    if (.not.all(ieee_is_finite(out%propensity_params))) return
                end select
                out%selection_model=link
                out%fitted_propensity=.true.
            else
                out%message='Supply propensity(n) or propensity_exog(n,q) unless method is ra'
                return
            end if
            out%message='Raw propensity scores must be finite probabilities'
            if (.not.all(ieee_is_finite(prob))) return
            if (any(prob<0.0_dp .or. prob>1.0_dp)) return
            out%propensity_raw=prob
            if (present(ps_bounds)) then
                out%n_clipped_lower=count(prob<ps_bounds(1))
                out%n_clipped_upper=count(prob>ps_bounds(2))
                prob=max(ps_bounds(1),min(ps_bounds(2),prob))
            end if
            out%message='Propensity scores must be strictly between zero and one after clipping'
            if (any(prob<=0.0_dp .or. prob>=1.0_dp)) return
        end if
        out%propensity=prob
        target=1.0_dp
        if (group==0) target=real(1-treatment,dp)
        if (group==1) target=real(treatment,dp)

        if (need_models) then
            out%message='Outcome regressors must have full rank within each group'
            select case(choice)
            case ('ipw_ra')
                allocate(w0(out%n0),w1(out%n1))
                select case(group)
                case(-1)
                    w0=1.0_dp/(1.0_dp-prob(i0))
                    w1=1.0_dp/prob(i1)
                case(0)
                    w0=1.0_dp
                    w1=(1.0_dp-prob(i1))/prob(i1)
                case(1)
                    w0=prob(i0)/(1.0_dp-prob(i0))
                    w1=1.0_dp
                end select
            case ('aipw_wls')
                allocate(w0(out%n0),w1(out%n1))
                w0=prob(i0)/(1.0_dp-prob(i0))**2
                w1=(1.0_dp-prob(i1))/prob(i1)**2
            end select
            if (allocated(w0)) then
                if (.not.all(ieee_is_finite(w0)) .or. .not.all(ieee_is_finite(w1))) then
                    out%message='Extreme propensity scores caused nonfinite regression weights'
                    return
                end if
                ols0=wls(y(i0),x(i0,:),w0)
                ols1=wls(y(i1),x(i1,:),w1)
            else
                ols0=ols(y(i0),x(i0,:))
                ols1=ols(y(i1),x(i1,:))
            end if
            if (ols0%status/=0 .or. ols1%status/=0) return
            if (ols0%rank/=k .or. ols1%rank/=k) return
            out%params0=ols0%params
            out%params1=ols1%params
            pred0=matmul(x,ols0%params)
            pred1=matmul(x,ols1%params)
            out%predicted0=pred0
            out%predicted1=pred1
        end if

        select case(choice)
        case('ipw')
            ! Hájek/normalized IPW, including propensity-targeted groups.
            ! Unlike RA/IPW-RA, statsmodels targets ATT with p and ATU with (1-p),
            ! rather than the realized treatment-group indicator.
            if (group==0) target=1.0_dp-prob
            if (group==1) target=prob
            allocate(w0(n),w1(n))
            w0=target*real(1-treatment,dp)/(1.0_dp-prob)
            w1=target*real(treatment,dp)/prob
            out%message='Effective inverse-propensity weights must be positive'
            if (sum(w0)<=0.0_dp .or. sum(w1)<=0.0_dp) return
            out%pom0=dot_product(w0,y)/sum(w0)
            out%pom1=dot_product(w1,y)/sum(w1)
        case('ra','ipw_ra')
            out%pom0=dot_product(target,pred0)/sum(target)
            out%pom1=dot_product(target,pred1)/sum(target)
        case('aipw','aipw_wls')
            ! The target denominator is the realized group count, not the
            ! sum of inverse propensity weights (unlike normalized IPW).
            select case(group)
            case(0)
                out%pom0=sum(y(i0))/real(out%n0,dp)
                out%pom1=(sum(pred1(i0))+sum((1.0_dp-prob(i1))/prob(i1)*(y(i1)-pred1(i1))))/real(out%n0,dp)
            case(1)
                out%pom0=(sum(pred0(i1))+sum(prob(i0)/(1.0_dp-prob(i0))*(y(i0)-pred0(i0))))/real(out%n1,dp)
                out%pom1=sum(y(i1))/real(out%n1,dp)
            case default
                out%pom0=sum(pred0+real(1-treatment,dp)*(y-pred0)/(1.0_dp-prob))/real(n,dp)
                out%pom1=sum(pred1+real(treatment,dp)*(y-pred1)/prob)/real(n,dp)
            end select
        end select
        out%ate=out%pom1-out%pom0
        out%message='Calculated treatment effect must be finite'
        if (.not.all(ieee_is_finite([out%ate,out%pom0,out%pom1]))) return
        out%status=0
        out%treatment=treatment
        if (out%fitted_propensity) out%selection_exog=propensity_exog
        out%message='OK'
        do_inference=.true.
        if (present(inference)) do_inference=inference
        if (do_inference) call te_covariance(y,x,treatment,propensity_exog,out)
    end function teffects_fit

    function overlap_summary(treatment, propensity, ps_bounds) result(out)
        !! Elements 1 and 2 correspond to controls and treated observations.
        integer, intent(in) :: treatment(:)
        real(dp), intent(in) :: propensity(:) !! Raw, unclipped probabilities
        real(dp), intent(in), optional :: ps_bounds(:)
        type(te_overlap_results) :: out
        real(dp), allocatable :: values(:)
        real(dp) :: bounds(2), q(5)
        integer :: g, r
        out%message='Require equally sized binary treatment and finite probability vectors'
        if (.not.valid_diagnostic_sample(treatment,propensity)) return
        out%message='Require both treatment groups'
        if (min(count(treatment==0),count(treatment==1))==0) return
        out%message='Invalid propensity bounds'
        bounds=[0.001_dp,0.999_dp]
        if (present(ps_bounds)) then
            if (size(ps_bounds)/=2) return
            bounds=ps_bounds
        end if
        if (.not.valid_diagnostic_bounds(bounds)) return
        out%ps_bounds=bounds
        do g=0,1
            r=g+1
            values=pack(propensity,treatment==g)
            q=quantiles(values,[0.0_dp,0.25_dp,0.5_dp,0.75_dp,1.0_dp],alphap=1.0_dp,betap=1.0_dp)
            out%nobs(r)=size(values)
            out%minimum(r)=q(1); out%q25(r)=q(2); out%median(r)=q(3)
            out%q75(r)=q(4); out%maximum(r)=q(5)
            out%n_below(r)=count(values<bounds(1))
            out%n_above(r)=count(values>bounds(2))
        end do
        out%status=0; out%message='OK'
    end function overlap_summary

    function balance_table(treatment, propensity, exog, effect_group, ps_bounds) result(out)
        !! Normalized inverse probability weighted means and fixed-scale SMDs.
        !! Default clipping follows upstream. Pass [0,1] to disable clipping.
        integer, intent(in) :: treatment(:)
        real(dp), intent(in) :: propensity(:), exog(:,:)
        integer, intent(in), optional :: effect_group
        real(dp), intent(in), optional :: ps_bounds(:)
        type(te_balance_results) :: out
        real(dp), allocatable :: p0(:),p1(:),w0(:),w1(:),a(:),b(:)
        real(dp) :: bounds(2),maxabs,ref0,ref1,m0,m1,mw0,mw1,sd0,sd1,den,nan,lo0,hi0,lo1,hi1
        integer :: n0,n1,k,j,expo,g
        out%message='Require equally sized binary treatment and finite probability vectors'
        if (.not.valid_diagnostic_sample(treatment,propensity)) return
        n0=count(treatment==0); n1=count(treatment==1)
        out%message='Balance requires at least two observations per group'
        if (min(n0,n1)<2) return
        k=size(exog,2)
        out%message='Covariates must be finite with one row per observation and at least one column'
        if (size(exog,1)/=size(treatment).or.k<1) return
        if (.not.all(ieee_is_finite(exog))) return
        out%message='Invalid propensity bounds'
        bounds=[0.001_dp,0.999_dp]
        if (present(ps_bounds)) then
            if (size(ps_bounds)/=2) return
            bounds=ps_bounds
        end if
        if (.not.valid_diagnostic_bounds(bounds)) return
        p0=max(bounds(1),min(bounds(2),pack(propensity,treatment==0)))
        p1=max(bounds(1),min(bounds(2),pack(propensity,treatment==1)))
        out%message='Effective propensity scores must be strictly interior'
        if (any(p0<=0.0_dp.or.p0>=1.0_dp).or.any(p1<=0.0_dp.or.p1>=1.0_dp)) return
        g=-1
        if (present(effect_group)) g=effect_group
        out%message='effect_group must be -1, 0, or 1'
        ! Normalize on the log scale, avoiding overflow in inverse probability weights.
        select case(g)
        case(-1)
            w0=-log(1.0_dp-p0); w1=-log(p1)
        case(0)
            w0=spread(0.0_dp,1,n0); w1=log(1.0_dp-p1)-log(p1)
        case(1)
            w0=log(p0)-log(1.0_dp-p0); w1=spread(0.0_dp,1,n1)
        case default
            return
        end select
        w0=exp(w0-maxval(w0)); w0=w0/sum(w0)
        w1=exp(w1-maxval(w1)); w1=w1/sum(w1)
        allocate(out%mean_control(k),out%mean_treated(k),out%mean_control_weighted(k), &
                 out%mean_treated_weighted(k),out%smd(k),out%smd_weighted(k))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%smd=nan; out%smd_weighted=nan
        do j=1,k
            ! Power-of-two scaling preserves nearby floating-point values and
            ! avoids overflowing variances of extremely large covariates.
            maxabs=maxval(abs(exog(:,j)))
            expo=0
            if (maxabs>0.0_dp) expo=exponent(maxabs)
            a=scale(pack(exog(:,j),treatment==0),-expo)
            b=scale(pack(exog(:,j),treatment==1),-expo)
            lo0=minval(a); hi0=maxval(a); lo1=minval(b); hi1=maxval(b)
            ref0=a(1); ref1=b(1)
            ! Subtract a reference before taking means to avoid cancellation
            ! in the variance of nearly constant columns.
            a=a-ref0; b=b-ref1
            m0=sum(a)/real(n0,dp); m1=sum(b)/real(n1,dp)
            mw0=dot_product(w0,a); mw1=dot_product(w1,b)
            if (g==0) mw0=m0
            if (g==1) mw1=m1
            out%mean_control(j)=scale(min(hi0,max(lo0,ref0+m0)),expo)
            out%mean_treated(j)=scale(min(hi1,max(lo1,ref1+m1)),expo)
            out%mean_control_weighted(j)=scale(min(hi0,max(lo0,ref0+mw0)),expo)
            out%mean_treated_weighted(j)=scale(min(hi1,max(lo1,ref1+mw1)),expo)
            if (all(a==0.0_dp).and.all(b==0.0_dp)) cycle
            sd0=norm2(a-m0)/sqrt(real(n0-1,dp)); sd1=norm2(b-m1)/sqrt(real(n1-1,dp))
            den=norm2([sd0,sd1])/sqrt(2.0_dp)
            if (den>0.0_dp) then
                out%smd(j)=((ref1-ref0)+(m1-m0))/den
                out%smd_weighted(j)=((ref1-ref0)+(mw1-mw0))/den
            end if
        end do
        out%nobs=[n0,n1]; out%effect_group=g; out%ps_bounds=bounds
        out%status=0; out%message='OK'
    end function balance_table

    logical function valid_diagnostic_sample(treatment,p) result(ok)
        integer, intent(in) :: treatment(:)
        real(dp), intent(in) :: p(:)
        ok=.false.
        if (size(treatment)/=size(p).or.size(p)==0) return
        if (any(treatment/=0.and.treatment/=1)) return
        if (.not.all(ieee_is_finite(p))) return
        ok=all(p>=0.0_dp.and.p<=1.0_dp)
    end function valid_diagnostic_sample

    logical function valid_diagnostic_bounds(b) result(ok)
        real(dp), intent(in) :: b(2)
        ok=.false.
        if (.not.all(ieee_is_finite(b))) return
        ! (0,1) is the existing Fortran no-clipping convention.
        if (all(b==[0.0_dp,1.0_dp])) then
            ok=.true.
        else
            ok=b(1)>0.0_dp.and.b(2)<1.0_dp.and.b(1)<b(2)
        end if
    end function valid_diagnostic_bounds

    function te_overlap_summary(self) result(out)
        class(treatment_effects_results), intent(in) :: self
        type(te_overlap_results) :: out
        out%message='Diagnostics require actual propensity scores and a fitted treatment sample'
        if (self%status/=0.or..not.allocated(self%treatment).or..not.allocated(self%propensity_raw)) return
        out=overlap_summary(self%treatment,self%propensity_raw,self%ps_bounds)
    end function te_overlap_summary

    function te_balance_table(self,exog,effect_group) result(out)
        class(treatment_effects_results), intent(in) :: self
        real(dp), intent(in), optional :: exog(:,:)
        integer, intent(in), optional :: effect_group
        type(te_balance_results) :: out
        out%message='Diagnostics require actual propensity scores and a fitted treatment sample'
        if (self%status/=0.or..not.allocated(self%treatment).or..not.allocated(self%propensity_raw)) return
        if (.not.allocated(self%propensity)) return
        if (present(exog)) then
            out=balance_table(self%treatment,self%propensity,exog,effect_group,[0.0_dp,1.0_dp])
        else if (allocated(self%selection_exog)) then
            out=balance_table(self%treatment,self%propensity,self%selection_exog,effect_group,[0.0_dp,1.0_dp])
        else
            out%message='Supply exog when propensity scores were supplied rather than fitted'
        end if
        if (out%status==0) out%ps_bounds=self%ps_bounds
    end function te_balance_table

    subroutine te_covariance(y,x,treatment,z,out)
        ! Let m be the stacked observation-level estimating equations and J their
        ! average derivative. The influence rows are -m J^{-T}. Solve the
        ! selection block first, then outcome regressions, then the two POMs.
        ! Work in scaled design and response units. This does not change the
        ! resulting POM influence functions, but improves numerical conditioning.
        real(dp), intent(in) :: y(:),x(:,:)
        integer, intent(in) :: treatment(:)
        real(dp), intent(in), optional :: z(:,:)
        type(treatment_effects_results), intent(inout) :: out
        real(dp), allocatable :: xs(:,:), zs(:,:), scores(:,:), ig(:,:), ib(:,:), &
            yscaled(:), t(:), p(:), w(:), dw(:), g(:), target(:), residual(:), pred(:), &
            d(:), phi(:,:), v(:,:), cross(:,:), raw(:), active(:), &
            eta(:), selection_score(:), selection_info(:), scaled_params(:)
        real(dp) :: ys, xscl, mu, denom, wmax, nan, eff(3), cov(3,3)
        real(dp) :: sign_y, val, der, curvature
        integer :: n,k,q,j,h,grp,i
        logical :: ok
        character(len=16) :: method
        n=size(y); k=size(x,2); q=0
        method=out%method; grp=out%effect_group
        out%inference_message='Nonfinite or rank-deficient selection estimating equations'
        ys=maxval(abs(y)); if (ys==0.0_dp) ys=1.0_dp
        yscaled=y/ys
        t=real(treatment,dp); p=out%propensity
        active=spread(1.0_dp,1,n)
        if (out%fitted_propensity) then
            if (.not.present(z)) return
            raw=out%propensity_raw
            ! Selection likelihood is not clipped. Derivatives of the
            ! downstream clipped probabilities vanish outside the bounds.
            if (any(raw==out%ps_bounds(1).or.raw==out%ps_bounds(2))) then
                out%inference_message='Clipping boundary is nondifferentiable for fitted propensity'
                return
            end if
            where(raw<out%ps_bounds(1).or.raw>out%ps_bounds(2)) active=0.0_dp
            q=size(z,2)
            if (q>n) return
            allocate(zs(n,q),scores(n,q),scaled_params(q))
            do j=1,q
                xscl=maxval(abs(z(:,j)))
                if (xscl==0.0_dp) return
                zs(:,j)=z(:,j)/xscl
                scaled_params(j)=out%propensity_params(j)*xscl
            end do
            if (out%selection_model=='probit') then
                eta=matmul(zs,scaled_params)
                allocate(selection_score(n),selection_info(n))
                if (.not.all(ieee_is_finite(eta))) return
                do i=1,n
                    sign_y=2.0_dp*t(i)-1.0_dp
                    ! Observed (not expected) information for Probit likelihood.
                    ! The signed inverse Mills ratio is stable even in the tails.
                    call link_derivatives(sign_y*eta(i),'probit',.true.,val,der,curvature)
                    selection_score(i)=sign_y*der
                    selection_info(i)=-curvature
                    if (active(i)>0.0_dp) then
                        ! Existing weight derivatives are expressed in log-odds
                        ! units. Chain rule: d logit(Phi(eta)) / d eta.
                        call link_derivatives(eta(i),'probit',.false.,val,der,curvature)
                        active(i)=(der/p(i))/(1.0_dp-p(i))
                    end if
                end do
                do j=1,q
                    scores(:,j)=zs(:,j)*selection_score
                end do
                call solve_scores(zs,selection_info,scores,ig,ok)
            else
                do j=1,q
                    scores(:,j)=zs(:,j)*(t-raw)
                end do
                call solve_scores(zs,raw*(1.0_dp-raw),scores,ig,ok)
            end if
            if (.not.ok) return
            deallocate(scores)
        end if
        out%inference_message='Nonfinite or rank-deficient outcome estimating equations'
        if (method/='ipw') then
            allocate(xs(n,k))
            do j=1,k
                xscl=maxval(abs(x(:,j)))
                if (xscl==0.0_dp) return
                xs(:,j)=x(:,j)/xscl
            end do
        end if
        allocate(phi(n,2),w(n),dw(n),g(n),target(n),d(n))
        target=1.0_dp
        if (grp==0) target=1.0_dp-t
        if (grp==1) target=t
        do h=0,1
            if (h==0) then
                mu=out%pom0/ys
                g=1.0_dp-t
                if (method/='ipw') pred=out%predicted0/ys
            else
                mu=out%pom1/ys
                g=t
                if (method/='ipw') pred=out%predicted1/ys
            end if
            call ipw_weights(h,grp,g,p,w,dw)
            if (method=='ipw') then
                ! Weighted mean, including propensity-targeted ATT/ATU.
                wmax=maxval(w)
                if (.not.ieee_is_finite(wmax).or.wmax<=0.0_dp) return
                w=w/wmax; dw=dw*active/wmax
                denom=sum(w)/real(n,dp)
                if (denom<=0.0_dp) return
                phi(:,h+1)=w*(yscaled-mu)/denom
                d=dw*(yscaled-mu)/denom
            else
                residual=yscaled-pred
                ! Outcome regression estimating equations, with method-specific
                ! weights and their derivatives with respect to log-odds; active
                ! converts to the fitted link derivative and applies clipping.
                select case(method)
                case('ra','aipw')
                    w=g; dw=0.0_dp
                case('aipw_wls')
                    if (h==0) then
                        w=(g*p/(1.0_dp-p))/(1.0_dp-p)
                        dw=w*(1.0_dp+p)
                    else
                        w=(g*(1.0_dp-p)/p)/p
                        dw=-w*(2.0_dp-p)
                    end if
                end select
                wmax=maxval(w)
                if (.not.ieee_is_finite(wmax).or.wmax<=0.0_dp) return
                w=w/wmax; dw=dw*active/wmax
                allocate(scores(n,k))
                do j=1,k
                    scores(:,j)=xs(:,j)*w*residual
                end do
                if (q>0) then
                    ! d(mean outcome score)/d(gamma), in scaled coordinates.
                    cross=matmul(transpose(xs),zs*spread(dw*residual/real(n,dp),2,q))
                    scores=scores+matmul(ig,transpose(cross))
                end if
                call solve_scores(xs,w,scores,ib,ok)
                deallocate(scores)
                if (.not.ok) return
                if (method=='ra'.or.method=='ipw_ra') then
                    denom=sum(target)/real(n,dp)
                    phi(:,h+1)=target*(pred-mu)/denom
                    phi(:,h+1)=phi(:,h+1)+matmul(ib,matmul(target,xs)/real(n,dp)/denom)
                    d=0.0_dp
                else
                    call ipw_weights(h,grp,g,p,w,dw)
                    denom=sum(target)/real(n,dp)
                    phi(:,h+1)=(target*(pred-mu)+w*residual)/denom
                    phi(:,h+1)=phi(:,h+1)+matmul(ib,matmul(target-w,xs)/real(n,dp)/denom)
                    d=dw*active*residual/denom
                    ! The factual target-group mean is exactly the observed
                    ! mean; avoid unnecessary cancellation through predictions.
                    if (h==grp) then
                        phi(:,h+1)=target*(yscaled-mu)/denom
                        d=0.0_dp
                    end if
                end if
            end if
            if (q>0) phi(:,h+1)=phi(:,h+1)+matmul(ig,matmul(d,zs)/real(n,dp))
        end do
        ! The centering is immaterial for exactly solved moments, and avoids
        ! introducing covariance from finite numerical residuals in the moments.
        out%inference_message='Effect covariance is not representable'
        if (.not.all(ieee_is_finite(phi))) return
        do j=1,2
            phi(:,j)=phi(:,j)-sum(phi(:,j))/real(n,dp)
        end do
        allocate(v(n,3))
        v(:,2:3)=phi/real(n,dp)
        v(:,1)=v(:,3)-v(:,2)
        cov=(matmul(transpose(v),v)*ys)*ys
        if (.not.all(ieee_is_finite(cov))) return
        out%cov_params=cov
        allocate(out%bse(3),out%zvalues(3),out%pvalues(3))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        eff=[out%ate,out%pom0,out%pom1]
        do j=1,3
            out%bse(j)=sqrt(max(0.0_dp,cov(j,j)))
            out%zvalues(j)=nan; out%pvalues(j)=nan
            if (out%bse(j)>0.0_dp) then
                out%zvalues(j)=eff(j)/out%bse(j)
                out%pvalues(j)=2.0_dp*normal_sf(abs(out%zvalues(j)))
            end if
        end do
        out%inference_valid=.true.
        out%inference_message='OK (HC0 joint estimating equations)'
    end subroutine te_covariance

    subroutine ipw_weights(h,grp,g,p,w,dw)
        ! g is the realized group indicator. dw = dw/d(logit index).
        integer, intent(in) :: h,grp
        real(dp), intent(in) :: g(:),p(:)
        real(dp), intent(out) :: w(:),dw(:)
        if (h==0) then
            select case(grp)
            case(0)
                w=g; dw=0.0_dp
            case(1)
                w=g*p/(1.0_dp-p); dw=w
            case default
                w=g/(1.0_dp-p); dw=w*p
            end select
        else
            select case(grp)
            case(0)
                w=g*(1.0_dp-p)/p; dw=-w
            case(1)
                w=g; dw=0.0_dp
            case default
                w=g/p; dw=-w*(1.0_dp-p)
            end select
        end if
    end subroutine ipw_weights

    subroutine solve_scores(x,w,score,inf,ok)
        ! Apply (X' W X / n)^-1 on the right, via the weighted design SVD,
        ! without forming or decomposing the squared-condition normal matrix.
        real(dp), intent(in) :: x(:,:),w(:),score(:,:)
        real(dp), allocatable, intent(out) :: inf(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: u(:,:),s(:),vt(:,:),a(:,:),f(:,:)
        integer :: n,k,info,j
        real(dp) :: tol
        ok=.false.
        n=size(x,1); k=size(x,2)
        if (k>n) return
        if (.not.all(ieee_is_finite(w)).or..not.all(ieee_is_finite(score))) return
        if (any(w<0.0_dp)) return
        allocate(u(n,k),s(k),vt(k,k),a(n,k),f(n,k))
        do j=1,k
            a(:,j)=x(:,j)*sqrt(w)
        end do
        call svd(a,u,s,vt,info)
        if (info/=linalg_status_success) return
        tol=real(max(n,k),dp)*epsilon(1.0_dp)*s(1)
        if (any(s<=tol)) return
        f=matmul(score,transpose(vt))
        do j=1,k
            f(:,j)=(f(:,j)/s(j))*(real(n,dp)/s(j))
        end do
        inf=matmul(f,vt)
        ok=all(ieee_is_finite(inf))
    end subroutine solve_scores

    function te_conf_int(self,alpha) result(ci)
        class(treatment_effects_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp) :: ci(3,2), a, c, eff(3)
        ci=ieee_value(0.0_dp,ieee_quiet_nan)
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.(a>0.0_dp.and.a<1.0_dp)) return
        if (.not.self%inference_valid) return
        c=normal_isf(a/2.0_dp)
        eff=[self%ate,self%pom0,self%pom1]
        ci(:,1)=eff-c*self%bse
        ci(:,2)=eff+c*self%bse
    end function te_conf_int

    pure function lower(value) result(result_value)
        character(len=*), intent(in) :: value          !! Method string
        character(len=len(value)) :: result_value      !! ASCII lower case
        integer :: j,c
        result_value=value
        do j=1,len(value)
            c=iachar(value(j:j))
            if (c>=iachar('A') .and. c<=iachar('Z')) result_value(j:j)=achar(c+32)
        end do
    end function lower
end module statsmodels_treatment_effects
