! SPDX-License-Identifier: MIT
! Treatment effects under conditional independence, independent Fortran formulas.
! References: statsmodels.treatment.treatment_effects (BSD-3-Clause),
! Rosenbaum & Rubin (1983), Robins, Rotnitzky & Zhao (1994).
! No Python source has been copied.
!
! Point estimation corresponding to TreatmentEffect.*(return_results=False).
! Standard errors from statsmodels' joint nuisance-adjusted GMM are not yet
! available, so this module intentionally reports no standard errors.
module statsmodels_treatment_effects
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, wls, regression_results
    use statsmodels_glm, only : glm_binomial, glm_results
    implicit none
    private
    integer, parameter :: dp=real64
    public :: teffects_fit, treatment_effects_fit, treatment_effects_results

    type :: treatment_effects_results
        real(dp) :: ate=0.0_dp                 !! POM1 - POM0 for requested target group
        real(dp) :: pom0=0.0_dp                !! Mean potential outcome without treatment
        real(dp) :: pom1=0.0_dp                !! Mean potential outcome under treatment
        real(dp), allocatable :: propensity(:)  !! Estimated or supplied Pr(T=1|Z), (n)
        real(dp), allocatable :: propensity_params(:) !! Logit coefficients, if fitted
        real(dp), allocatable :: params0(:)     !! Control-group outcome-model coefficients
        real(dp), allocatable :: params1(:)     !! Treated-group outcome-model coefficients
        real(dp), allocatable :: predicted0(:)  !! Fitted outcome E[Y(0)|X], (n)
        real(dp), allocatable :: predicted1(:)  !! Fitted outcome E[Y(1)|X], (n)
        integer :: nobs=0                      !! Number of records
        integer :: n0=0                        !! Number of untreated records
        integer :: n1=0                        !! Number of treated records
        integer :: effect_group=-1             !! -1 population, 0 controls, 1 treated
        integer :: status=1                    !! 0 successful point estimation
        logical :: fitted_propensity=.false.  !! True if logistic selection was estimated
        character(len=16) :: method=''         !! ipw, ra, aipw, aipw_wls, ipw_ra
        character(len=160) :: message='Not fitted' !! Error details or OK
    end type treatment_effects_results

    interface treatment_effects_fit
        module procedure teffects_fit
    end interface
contains
    function teffects_fit(y,x,treatment,method,propensity,propensity_exog,effect_group) result(out)
        !! Fit binary-treatment potential-outcome means; conditional ignorability
        !! and positivity are identification assumptions, not established by fit.
        real(dp), intent(in) :: y(:)                        !! Response observations (n)
        real(dp), intent(in) :: x(:,:)                      !! Outcome regressors including any intercept (n,k)
        integer, intent(in) :: treatment(:)                !! Zero/one treatment indicator (n)
        character(len=*), intent(in) :: method            !! ipw, ra, aipw, aipw_wls, ipw_ra
        real(dp), intent(in), optional :: propensity(:)    !! Pr(T=1|Z), length n; not needed for ra
        real(dp), intent(in), optional :: propensity_exog(:,:) !! Logit propensity design (n,q), includes intercept
        integer, intent(in), optional :: effect_group     !! -1 all (default), 0 untreated, 1 treated
        type(treatment_effects_results) :: out            !! Point estimates and diagnostics
        type(regression_results) :: ols0,ols1
        type(glm_results) :: logistic
        real(dp), allocatable :: prob(:), w0(:), w1(:), pred0(:), pred1(:), target(:)
        integer, allocatable :: i0(:),i1(:)
        integer :: n,k,j,group
        character(len=:), allocatable :: choice
        logical :: need_prob,need_models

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
        if ((choice=='aipw' .or. choice=='aipw_wls') .and. group/=-1) then
            out%message='AIPW and AIPW-WLS currently support average treatment effect only'
            return
        end if
        out%message='At least one observation in each treatment group is required'
        if (out%n0==0 .or. out%n1==0) return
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
            else if (present(propensity_exog)) then
                out%message='Propensity design must have n rows and at least one column'
                if (size(propensity_exog,1)/=n .or. size(propensity_exog,2)<1) return
                if (.not.all(ieee_is_finite(propensity_exog))) then
                    out%message='Propensity design must be finite'
                    return
                end if
                logistic=glm_binomial(real(treatment,dp),propensity_exog)
                out%message='Logistic propensity regression did not converge'
                if (logistic%status/=0) return
                prob=logistic%fittedvalues
                out%propensity_params=logistic%params
                out%fitted_propensity=.true.
            else
                out%message='Supply propensity(n) or propensity_exog(n,q) unless method is ra'
                return
            end if
            out%message='Propensity scores must be finite and strictly between zero and one'
            if (.not.all(ieee_is_finite(prob))) return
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
            out%pom0=sum(pred0+real(1-treatment,dp)*(y-pred0)/(1.0_dp-prob))/real(n,dp)
            out%pom1=sum(pred1+real(treatment,dp)*(y-pred1)/prob)/real(n,dp)
        end select
        out%ate=out%pom1-out%pom0
        out%message='Calculated treatment effect must be finite'
        if (.not.all(ieee_is_finite([out%ate,out%pom0,out%pom1]))) return
        out%status=0
        out%message='OK'
    end function teffects_fit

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
