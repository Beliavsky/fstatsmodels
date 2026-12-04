! SPDX-License-Identifier: MIT
! Fixed-alpha NB2 generalized linear models with configurable links.
! Based on the public mathematical specification of
! statsmodels.genmod.families.family.NegativeBinomial and GLM IRLS.
! This estimator does not estimate alpha.  It is distinct from NB2 discrete MLE.
module statsmodels_glm_negative_binomial
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, wls, ols, add_constant
    use statsmodels_binary_margins, only: count_mean_marginal_effects, binary_marginal_effects_results, &
        glm_mean_marginal_effects
    use statsmodels_conditional_enet, only : conditional_enet_result, fit_conditional_enet
    use statsmodels_glm_power, only : prepare_power_weights, discrete_glm_scale, &
        refit_options_valid, expand_refit_covariance
    use statsmodels_sandwich_covariance, only : clustered_meat, cluster_factor, &
        panel_hac_covariance, sandwich_covariance_result
    use scifort_math, only : log1p_safe, expm1_safe
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use scifort_log_gamma, only : log_gamma_difference, log_gamma_ratio_scaled
    use statsmodels_glm_influence, only : glm_influence, glm_influence_results
    use statsmodels_glm_prediction, only: glm_prediction_results, glm_prediction_from_fit, &
        glm_set_inference, glm_coefficient_intervals
    use statsmodels_glm_score_core, only: glm_score_test_result, glm_score_test_from_eta
    use statsmodels_glm_wald, only: glm_contrast_results, glm_wald_results, &
        contrast_test => glm_t_test, joint_test => glm_wald_test, &
        glm_wald_term_results, glm_wald_constraint, term_test => glm_wald_test_terms
    implicit none
    private
    public :: glm_negative_binomial_log, glm_negative_binomial, glm_negative_binomial_results
    public :: glm_nb_loglike, glm_negative_binomial_fit_regularized, glm_nb_regularized_results

    interface glm_negative_binomial
        module procedure glm_negative_binomial_log
    end interface

    type :: glm_negative_binomial_results
        real(dp), allocatable :: params(:)            !! Fixed-effect coefficients (k)
        real(dp), allocatable :: cov_params(:,:)      !! Model-based or robust covariance (k,k)
        real(dp), allocatable :: bse(:)               !! Coefficient standard errors (k)
        real(dp), allocatable :: zvalues(:)           !! Wald normal statistics (k)
        real(dp), allocatable :: pvalues(:)           !! Two-sided Wald p-values (k)
        real(dp), allocatable :: fittedvalues(:)      !! Fitted means mu, (n)
        real(dp), allocatable :: fitted_variance(:)   !! scale*(mu + alpha*mu**2), without analytic weights (n)
        real(dp), allocatable :: zero_probability(:)  !! Unit-scale NB2 P(Y=0), (n)
        real(dp), allocatable :: resid_response(:)    !! y - fitted mean (n)
        real(dp), allocatable :: resid_pearson(:), resid_deviance(:) !! Variance-weighted residuals
        real(dp), allocatable :: freq_weights(:), var_weights(:) !! Observation weights
        real(dp) :: nobs_effective = 0.0_dp          !! Sum of frequency weights
        character(len=12) :: cov_type = "nonrobust"
        real(dp) :: scaling_factor=1.0_dp !! Multiplicative robust covariance adjustment
        integer :: hac_lags = 0, n_clusters = 0
        real(dp) :: alpha = 1.0_dp                   !! FIXED ancillary NB2 dispersion parameter
        character(len=20) :: link = "log"            !! Fitted mean link
        real(dp) :: link_power = 0.0_dp             !! Exponent for power link
        real(dp) :: scale = 1.0_dp                   !! GLM scale, default one
        real(dp) :: llf = 0.0_dp                     !! Weighted NB2 log likelihood
        real(dp) :: deviance = 0.0_dp                !! Weighted NB2 deviance
        real(dp) :: pearson_chi2 = 0.0_dp            !! Weighted Pearson chi-square
        real(dp) :: aic = 0.0_dp                     !! -2*llf + 2*k, alpha NOT estimated
        real(dp) :: bic_llf = 0.0_dp                 !! -2*llf + log(sum(freq))*k
        integer :: nobs = 0                         !! Number of input rows
        real(dp) :: df_resid = 0.0_dp                !! Sum of frequency weights - k
        logical :: use_t=.false.
        real(dp) :: df_resid_inference=-1.0_dp
        integer :: iterations = 0                   !! Accepted IRLS iterations
        integer :: status = 1                       !! 0 success; 1 invalid input; 2 numerical failure; 3 covariance failure
        logical :: converged = .false.              !! Whether IRLS converged
        logical :: inserted_intercept = .false.     !! Whether a leading one column was inserted
        character(len=180) :: message = 'Not fitted' !! Explanatory status
        real(dp), allocatable :: exog(:,:), offset(:) !! Training design and combined offset
    contains
        procedure :: conf_int => glm_nb_conf_int
        procedure, private :: glm_nb_t_vector, glm_nb_t_matrix
        generic :: t_test => glm_nb_t_vector, glm_nb_t_matrix
        procedure :: wald_test => glm_nb_wald_test
        procedure :: f_test => glm_nb_f_test
        procedure :: wald_test_terms => glm_nb_wald_test_terms
        procedure :: get_prediction => glm_nb_get_prediction
        procedure :: score_test => glm_nb_score_test
        procedure :: get_influence => glm_nb_get_influence
        procedure :: get_margeff => glm_nb_marginal_effects
        procedure :: predict => glm_nb_predict
    end type glm_negative_binomial_results

    type, extends(glm_negative_binomial_results) :: glm_nb_regularized_results
        type(conditional_enet_result) :: regularization
    end type glm_nb_regularized_results
contains
    function glm_nb_t_vector(self,r,q,use_t,alpha) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in) :: r(:)
        real(dp), intent(in), optional :: q,alpha
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        logical :: student
        real(dp) :: df
        out%message='Contrast inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        student=self%use_t
        if(present(use_t)) student=use_t
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=contrast_test(self%params,self%cov_params,r,q,student,df,alpha)
    end function

    function glm_nb_t_matrix(self,r,q,use_t,alpha) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:),alpha
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        logical :: student
        real(dp) :: df
        out%message='Contrast inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        student=self%use_t
        if(present(use_t)) student=use_t
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=contrast_test(self%params,self%cov_params,r,q,student,df,alpha)
    end function

    function glm_nb_wald_test(self,r,q,use_f) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        logical, intent(in), optional :: use_f
        type(glm_wald_results) :: out
        logical :: ftest
        real(dp) :: df
        out%message='Wald inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        ftest=self%use_t
        if(present(use_f)) ftest=use_f
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=joint_test(self%params,self%cov_params,r,q,ftest,df)
    end function

    function glm_nb_wald_test_terms(self,term_names,skip_single,combine_terms,extra_constraints,use_f) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        character(*), intent(in), optional :: term_names(:),combine_terms(:)
        logical, intent(in), optional :: skip_single,use_f
        type(glm_wald_constraint), intent(in), optional :: extra_constraints(:)
        type(glm_wald_term_results) :: out
        logical :: ftest
        real(dp) :: df
        out%message='Wald inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        ftest=self%use_t
        if(present(use_f)) ftest=use_f
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=term_test(self%params,self%cov_params,term_names,skip_single, &
            combine_terms,extra_constraints,ftest,df)
    end function

    function glm_nb_f_test(self,r,q) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(glm_wald_results) :: out
        out=self%wald_test(r,q,use_f=.true.)
    end function

    function glm_nb_conf_int(self,alpha) result(ci)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        ci=glm_coefficient_intervals(self%params,self%bse,self%status,self%use_t,self%df_resid_inference,alpha)
    end function

    function glm_nb_get_prediction(self,x,offset,exposure,alpha,which,average,agg_weights,statsmodels_compat) result(out)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:),alpha,agg_weights(:)
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,statsmodels_compat
        type(glm_prediction_results) :: out
        out%message='Prediction inference requires a successful fit with coefficient covariance'
        if (self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        out=glm_prediction_from_fit(self%params,self%cov_params,'negative_binomial',trim(self%link), &
            self%inserted_intercept,self%exog,self%offset,x,offset,exposure,alpha,which,average,agg_weights, &
            link_power=self%link_power,nb_alpha=self%alpha, &
            use_t=self%use_t,df_resid_inference=self%df_resid_inference,df_resid=self%df_resid, &
            statsmodels_compat=statsmodels_compat)
    end function glm_nb_get_prediction

    function glm_nb_score_test(self,exog_extra,cov_type,observed,hypothesis,statsmodels_compat,scale) result(out)
        !! Test omitted regressors using the stored null fit, without refitting.
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in) :: exog_extra(:,:)
        character(len=*), intent(in), optional :: cov_type,hypothesis
        logical, intent(in), optional :: observed,statsmodels_compat
        real(dp), intent(in), optional :: scale
        type(glm_score_test_result) :: out
        real(dp), allocatable :: y(:),eta(:)
        real(dp) :: phi
        character(len=:), allocatable :: ct
        out%message='Score test requires a successful ordinary GLM fit with training data'
        select type(self)
        type is(glm_negative_binomial_results)
        class default
            return
        end select
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%params).or..not.allocated(self%exog)) return
        if (.not.allocated(self%fittedvalues).or..not.allocated(self%resid_response)) return
        if (size(self%fittedvalues)/=size(self%resid_response)) return
        if (size(self%exog,1)/=size(self%fittedvalues).or.size(self%exog,2)/=size(self%params)) return
        y=self%fittedvalues+self%resid_response
        eta=matmul(self%exog,self%params)
        if (allocated(self%offset)) then
            if (size(self%offset)/=size(y)) return
            eta=eta+self%offset
        end if
        phi=self%scale
        if (present(scale)) phi=scale
        ct=trim(self%cov_type)
        if (present(cov_type)) ct=cov_type
        out=glm_score_test_from_eta(y,eta,self%exog,exog_extra,'negative_binomial',trim(self%link),phi, &
            freq_weights=self%freq_weights,var_weights=self%var_weights, &
            nb_alpha=self%alpha,link_power=self%link_power, &
            cov_type=ct,observed=observed,statsmodels_compat=statsmodels_compat,hypothesis=hypothesis)
        out%null_fit_status=self%status
        out%null_params=self%params
    end function glm_nb_score_test

    function glm_nb_get_influence(self,observed) result(out)
        !! One-step influence diagnostics for a successful ordinary fit.
        class(glm_negative_binomial_results), intent(in) :: self
        logical, intent(in), optional :: observed
        type(glm_influence_results) :: out
        real(dp), allocatable :: y(:)
        out%message='Influence requires a successful ordinary GLM fit with covariance and training data'
        select type(self)
        type is(glm_negative_binomial_results)
        class default
            return
        end select
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%params).or..not.allocated(self%cov_params).or..not.allocated(self%exog)) return
        if (.not.allocated(self%fittedvalues).or..not.allocated(self%resid_response)) return
        if (size(self%fittedvalues)/=size(self%resid_response)) return
        y=self%fittedvalues+self%resid_response
        out=glm_influence(y,self%exog,self%params,'negative_binomial',scale=self%scale,observed=observed, &
            offset=self%offset,cov_params=self%cov_params,link=self%link, &
            freq_weights=self%freq_weights,var_weights=self%var_weights,nb_alpha=self%alpha, link_power=self%link_power)
    end function glm_nb_get_influence

    function glm_nb_marginal_effects(self,x,at,method,dummy,count,atexog,alpha,offset,exposure) result(res)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:), atexog(:,:), alpha, offset(:), exposure(:)
        character(len=*), intent(in), optional :: at, method
        logical, intent(in), optional :: dummy, count
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: design(:,:), fixed(:)
        res%message='Need a successful NB fit and reference design'
        if (self%status/=0.or..not.allocated(self%params)) return
        if (present(x)) then
            design=x
        else if (allocated(self%exog)) then
            design=self%exog
        else
            return
        end if
        if (present(offset)) then
            fixed=offset
        else if (.not.present(exposure).and..not.present(x).and..not.present(atexog)) then
            if (allocated(self%offset)) fixed=self%offset
        end if
        if (self%link=='log') then
            res=count_mean_marginal_effects(self%params,design,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,fixed,exposure)
        else
            res=glm_mean_marginal_effects(self%params,design,self%link,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,fixed,exposure,positive_mean=.true., &
                nb_alpha=self%alpha,link_power=self%link_power)
        end if
    end function glm_nb_marginal_effects

    function glm_negative_binomial_log(y,x,alpha,add_intercept,offset,exposure, &
                                       freq_weights,var_weights,max_iter,tol,start_params, &
                                       cov_type,hac_lags,groups,use_correction,groups2,kernel,link,link_power, &
                                       fixed_scale,scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(fit)
        !! Fit an NB2 GLM with known alpha and scale one by default.
        !! Unlike discrete NB2 regression, alpha is not estimated.
        real(dp), intent(in) :: y(:)                 !! Nonnegative responses (n)
        real(dp), intent(in) :: x(:,:)               !! Design matrix (n,p), optionally without intercept
        real(dp), intent(in), optional :: alpha      !! Fixed alpha>0; default 1
        logical, intent(in), optional :: add_intercept !! Add constant if needed; default false
        real(dp), intent(in), optional :: offset(:)  !! Additive predictor offsets (n)
        real(dp), intent(in), optional :: exposure(:) !! Positive exposures (n); adds log(exposure)
        real(dp), intent(in), optional :: freq_weights(:) !! Nonnegative frequency weights (n)
        real(dp), intent(in), optional :: var_weights(:)  !! Positive analytic variance weights (n)
        integer, intent(in), optional :: max_iter    !! Maximum Fisher-scoring iterations; default 200
        real(dp), intent(in), optional :: tol        !! Relative coefficient tolerance; default 1e-10
        real(dp), intent(in), optional :: start_params(:) !! Initial coefficient vector
        character(len=*), intent(in), optional :: cov_type, kernel, scale_type
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        character(len=*), intent(in), optional :: link !! log, identity, cloglog, negative_binomial, power
        real(dp), intent(in), optional :: fixed_scale
        real(dp), intent(in), optional :: link_power  !! Power exponent; default 1 for power link
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_negative_binomial_results) :: fit   !! Fitted coefficients and inference
        type(regression_results) :: stepfit
        real(dp), allocatable :: design(:,:), extra(:), freq(:), variance_weights(:), fw(:)
        real(dp), allocatable :: beta(:), proposal(:), eta(:), trial_eta(:), mu(:), trial_mu(:)
        real(dp), allocatable :: work_weight(:), work_y(:), direction(:), d1(:), d2(:), td1(:), td2(:), ratio(:)
        real(dp) :: a, tolerance, old_ll, trial_ll, factor, initial_y, max_score, target
        integer :: n,k,i,it,maxit,trial
        integer, allocatable :: active(:)
        logical :: accept, add_const, ok

        n=size(y)
        fit%nobs=n
        fit%message='Expected y(n), X(n,p), n>p>=0'
        if (n<3 .or. size(x,1)/=n .or. size(x,2)>=n) return
        fit%message='Nonfinite counts or regressors'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        fit%message='NB2 GLM requires nonnegative responses'
        if (any(y<0.0_dp)) return
        a=1.0_dp
        if (present(alpha)) a=alpha
        fit%message='NB2 GLM fixed alpha must be positive and finite'
        if (.not.ieee_is_finite(a)) return
        if (a<=0.0_dp) return
        fit%message="Fixed alpha outside supported numerical range"
        if (a<exp(-80.0_dp).or.a>exp(80.0_dp)) return
        fit%alpha=a
        fit%message='Unsupported NB2 link'
        if (present(link)) then
            select case(trim(link))
            case('log','identity','cloglog','negative_binomial','power')
                fit%link=trim(link)
            case('canonical','nbinom')
                fit%link='negative_binomial'
            case default
                return
            end select
        end if
        if (fit%link=='power') then
            fit%link_power=1.0_dp
            if (present(link_power)) fit%link_power=link_power
            fit%message='Invalid power exponent; use 1e-6 <= abs(power) <= 10'
            if (.not.ieee_is_finite(fit%link_power)) return
            if (abs(fit%link_power)<1.0e-6_dp.or.abs(fit%link_power)>10.0_dp) then
                return
            end if
        else if (present(link_power)) then
            fit%message='link_power is only valid for the power link'
            return
        end if
        allocate(extra(n))
        extra=0.0_dp
        if (present(offset)) then
            fit%message='Offset must be a finite vector of length n'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=extra+offset
        end if
        if (present(exposure)) then
            fit%message='Exposure requires the log link'
            if (fit%link/='log') return
            fit%message='Exposure must be finite, strictly positive, and length n'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        fit%message='Offset or log exposure is not representable'
        if (.not.all(ieee_is_finite(extra))) return
        add_const=.false.
        if (present(add_intercept)) add_const=add_intercept
        design=x
        if (add_const) design=add_constant(x)
        fit%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        fit%message='Invalid weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,freq,variance_weights,fw,fit%nobs_effective,ok)
        if (.not.ok) return
        fit%df_resid=fit%nobs_effective-real(k,dp)
        active=pack([(i,i=1,n)],freq>0.0_dp)
        fit%message='All positive-frequency responses are zero (no finite intercept MLE)'
        if (k>0.and.all(y(active)<=0.0_dp)) return
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter must be positive; tol must be finite and positive'
        if (maxit<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return

        ! Initialize by a weighted log-count regression with smoothed response.
        fit%message='Unable to initialize NB2 GLM; possibly rank-deficient predictors'
        if (k==0) then
            if (present(start_params)) then
                if (size(start_params)/=0) return
            end if
            allocate(beta(0))
        else if (present(start_params)) then
            if (size(start_params)/=k.or..not.all(ieee_is_finite(start_params))) return
            stepfit=wls(y(active),design(active,:),fw(active))
            if (stepfit%status/=0.or.stepfit%rank/=k) return
            beta=start_params
        else
            initial_y=sum(fw(active)*y(active))/sum(fw(active))
            if (fit%link=='log') then
                stepfit=wls(log(0.5_dp*(y(active)+initial_y)+0.25_dp)-extra(active), &
                    design(active,:),fw(active))
            else
                ! Fit a constant interior target after subtracting offsets.
                ! For the bounded-mean cloglog link the responses are still counts.
                initial_y=max(exp(-20.0_dp),min(exp(20.0_dp),initial_y))
                if (fit%link=='cloglog') initial_y=min(0.8_dp,max(0.1_dp,initial_y))
                target=nb_link_forward(initial_y,a,fit%link,fit%link_power)
                stepfit=wls(target-extra(active),design(active,:),fw(active))
            end if
            if (stepfit%status/=0.or.stepfit%rank/=k) return
            beta=stepfit%params
        end if
        allocate(eta(n),mu(n),trial_mu(n),work_weight(n),work_y(n),d1(n),d2(n),td1(n),td2(n),ratio(n))
        eta=matmul(design,beta)+extra
        fit%message='Initial predictor outside supported link domain; supply feasible start_params'
        call nb_link_values(eta,a,fit%link,fit%link_power,mu,d1,d2,ok)
        if (.not.ok) return
        old_ll=glm_nb_loglike(y,mu,a,fw)
        fit%message='Initial NB2 likelihood is not finite'
        if (.not.ieee_is_finite(old_ll)) return

        if (k==0) fit%converged=.true.
        do it=1,merge(maxit,0,k>0)
            ratio=nb_score_ratio(mu,d1,a,fit%link)
            work_weight=fw*d1*ratio
            work_y=eta+(y-mu)/d1-extra
            stepfit=wls(work_y(active),design(active,:),work_weight(active))
            fit%message='NB2 IRLS weighted solve is singular or failed'
            if (stepfit%status/=0 .or. stepfit%rank/=k) then
                fit%status=2
                return
            end if
            direction=stepfit%params-beta
            factor=1.0_dp
            accept=.false.
            do trial=1,45
                proposal=beta+factor*direction
                trial_eta=matmul(design,proposal)+extra
                call nb_link_values(trial_eta,a,fit%link,fit%link_power,trial_mu,td1,td2,ok)
                if (ok) then
                    trial_ll=glm_nb_loglike(y,trial_mu,a,fw)
                    if (ieee_is_finite(trial_ll)) then
                        if (trial_ll>=old_ll-1.0e-12_dp*max(1.0_dp,abs(old_ll))) then
                            accept=.true.
                            exit
                        end if
                    end if
                end if
                factor=0.5_dp*factor
            end do
            fit%message='NB2 IRLS line search failed'
            if (.not.accept) then
                fit%status=2
                return
            end if
            beta=proposal
            eta=trial_eta
            mu=trial_mu
            d1=td1; d2=td2
            old_ll=trial_ll
            fit%iterations=it
            ratio=nb_score_ratio(mu,d1,a,fit%link)
            max_score=maxval(abs(matmul(transpose(design(active,:)),fw(active)*(y(active)-mu(active))*ratio(active))))
            if (maxval(abs(direction))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. &
                max_score<=1.0e-7_dp*max(1.0_dp,sum(fw))) then
                fit%converged=.true.
                exit
            end if
        end do
        fit%message='NB2 GLM did not converge before max_iter'
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        if (k==0) then
            allocate(stepfit%normalized_cov_params(0,0))
        else
            work_weight=fw*d1*ratio
            work_y=eta+(y-mu)/d1-extra
            stepfit=wls(work_y(active),design(active,:),work_weight(active))
            fit%message='NB2 final information matrix is singular'
            if (stepfit%status/=0 .or. stepfit%rank/=k) then
                fit%status=2
                return
            end if
        end if
        fit%exog=design
        fit%offset=extra
        fit%freq_weights=freq
        fit%var_weights=variance_weights
        fit%params=beta
        fit%cov_params=stepfit%normalized_cov_params
        fit%message='Final NB2 covariance matrix contains nonpositive diagonal'
        if (.not.all(ieee_is_finite(fit%cov_params)) .or. &
            any([(fit%cov_params(i,i)<=0.0_dp,i=1,k)])) then
            fit%status=2
            return
        end if
        fit%bse=sqrt([(fit%cov_params(i,i),i=1,k)])
        fit%zvalues=beta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        fit%fittedvalues=mu
        fit%fitted_variance=mu*(1.0_dp+a*mu)
        fit%zero_probability=exp(-log1p_safe(a*mu)/a)
        fit%resid_response=y-mu
        fit%llf=old_ll
        fit%resid_pearson=sqrt(variance_weights)*(y-mu)/sqrt(fit%fitted_variance)
        allocate(fit%resid_deviance(n))
        do i=1,n
            fit%resid_deviance(i)=sign(sqrt(max(0.0_dp,variance_weights(i)*nb_deviance_obs(y(i),mu(i),a))),y(i)-mu(i))
        end do
        fit%pearson_chi2=sum(freq(active)*fit%resid_pearson(active)**2)
        fit%deviance=glm_nb_deviance(y,mu,a,fw)
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(k,dp)
        fit%bic_llf=-2.0_dp*fit%llf+log(sum(freq))*real(k,dp)
        fit%status=0
        fit%message='OK'
        call nb_robust_covariance(fit,y,active,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
            time,hac_correction,scaling_factor)
        call apply_nb_scale(fit,fixed_scale,scale_type)
        call glm_set_inference(fit%status,fit%message,fit%df_resid,fit%n_clusters,fit%cov_type, &
            fit%zvalues,fit%pvalues,fit%use_t,fit%df_resid_inference,use_t,df_correction)
    end function glm_negative_binomial_log

    subroutine apply_nb_scale(fit,fixed_scale,scale_type)
        type(glm_negative_binomial_results), intent(inout) :: fit
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        real(dp) :: phi
        logical :: ok
        if (fit%status/=0) return
        if (.not.present(fixed_scale).and..not.present(scale_type)) return
        call discrete_glm_scale(fit%pearson_chi2,fit%deviance,fit%df_resid,fixed_scale,scale_type,phi,ok)
        fit%status=1; fit%converged=.false.
        fit%message='Use positive finite fixed_scale or scale_type="X2" or "dev" with positive estimated scale'
        if (.not.ok) return
        fit%scale=phi
        fit%llf=fit%llf/phi
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(size(fit%params),dp)
        fit%bic_llf=-2.0_dp*fit%llf+log(fit%nobs_effective)*real(size(fit%params),dp)
        ! Preserve the legacy unweighted variance convention. Residuals and
        ! unit-scale NB2 zero probabilities are unaffected by GLM scale.
        fit%fitted_variance=phi*fit%fitted_variance
        if (fit%cov_type=='nonrobust') then
            fit%cov_params=phi*fit%cov_params
            fit%bse=sqrt(phi)*fit%bse
            fit%zvalues=fit%params/fit%bse
            fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        end if
        fit%status=2; fit%message='Dispersion-adjusted NB2 diagnostics not representable'
        if (.not.all(ieee_is_finite([fit%llf,fit%aic,fit%bic_llf])).or. &
            .not.all(ieee_is_finite(fit%fitted_variance)).or.any(fit%fitted_variance<=0.0_dp).or. &
            .not.all(ieee_is_finite(fit%cov_params))) return
        if (fit%cov_type=='nonrobust') then
            if (any(fit%bse<=0.0_dp).or..not.all(ieee_is_finite(fit%zvalues))) return
        end if
        fit%status=0; fit%converged=.true.; fit%message='OK'
    end subroutine apply_nb_scale

    function glm_negative_binomial_fit_regularized(y,x,alpha,penalty_alpha,l1_wt,alpha_vector, &
            add_intercept,offset,exposure,start_params,refit,max_iter,max_cd_iter,tol, &
            link,link_power,freq_weights,var_weights, &
            refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Fixed-alpha NB2 GLM elastic net, minimizing -weighted loglik/n plus penalty.
        !! alpha is the NB2 dispersion; penalty_alpha or alpha_vector controls shrinkage.
        !! n is the physical row count, not the sum of frequency weights.
        !! Noncanonical links may be nonconvex; convergence implies local stationarity.
        real(dp), intent(in) :: y(:),x(:,:)
        real(dp), intent(in), optional :: alpha,penalty_alpha,l1_wt,alpha_vector(:)
        logical, intent(in), optional :: add_intercept,refit
        real(dp), intent(in), optional :: offset(:),exposure(:),start_params(:),tol
        integer, intent(in), optional :: max_iter,max_cd_iter
        character(len=*), intent(in), optional :: link
        real(dp), intent(in), optional :: link_power,freq_weights(:),var_weights(:)
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_nb_regularized_results) :: res
        type(glm_negative_binomial_results) :: reduced
        integer, allocatable :: selected(:)
        real(dp) :: phi
        type(regression_results) :: initial
        real(dp), allocatable :: design(:,:),extra(:),freq(:),variance_weights(:),fw(:)
        real(dp), allocatable :: beta(:),eta(:),mu(:),d1(:),d2(:),cols(:),sw(:),target(:)
        integer, allocatable :: active(:)
        real(dp) :: a,pen,nan,initial_y,target_eta,ll
        integer :: n,k,i,j,m,maxit
        logical :: add_const,ok

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%llf=nan; res%aic=nan; res%bic_llf=nan; res%df_resid=-1.0_dp
        n=size(y)
        res%nobs=n
        res%message='Refit inference options require refit=.true. and valid scale/covariance arguments'
        if (.not.refit_options_valid(refit,refit_scale,refit_scale_type,cov_type,hac_lags, &
            groups,use_correction,groups2,kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)) return
        res%message='Expected y(n), X(n,p), n>=2, p>=1'
        if (n<2 .or. size(x,1)/=n .or. size(x,2)<1) return
        res%message='Nonfinite counts or regressors'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        res%message='NB2 GLM requires nonnegative responses'
        if (any(y<0.0_dp)) return
        a=1.0_dp
        if (present(alpha)) a=alpha
        res%message='NB2 GLM fixed alpha must be positive and finite'
        if (.not.ieee_is_finite(a)) return
        if (a<=0.0_dp) return
        res%message="Fixed alpha outside supported numerical range"
        if (a<exp(-80.0_dp).or.a>exp(80.0_dp)) return
        res%alpha=a
        res%message='Unsupported NB2 link'
        if (present(link)) then
            select case(trim(link))
            case('log','identity','cloglog','negative_binomial','power')
                res%link=trim(link)
            case('canonical','nbinom')
                res%link='negative_binomial'
            case default
                return
            end select
        end if
        if (res%link=='power') then
            res%link_power=1.0_dp
            if (present(link_power)) res%link_power=link_power
            res%message='Invalid power exponent; use 1e-6 <= abs(power) <= 10'
            if (.not.ieee_is_finite(res%link_power)) return
            if (abs(res%link_power)<1.0e-6_dp.or.abs(res%link_power)>10.0_dp) then
                return
            end if
        else if (present(link_power)) then
            res%message='link_power is only valid for the power link'
            return
        end if
        allocate(extra(n))
        extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be a finite vector of length n'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=extra+offset
        end if
        if (present(exposure)) then
            res%message='Exposure requires the log link'
            if (res%link/='log') return
            res%message='Exposure must be finite, strictly positive, and length n'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        res%message='Offset or log exposure is not representable'
        if (.not.all(ieee_is_finite(extra))) return
        add_const=.false.
        if (present(add_intercept)) add_const=add_intercept
        design=x
        if (add_const) design=add_constant(x)
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        res%message='Invalid weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,freq,variance_weights,fw,res%nobs_effective,ok, &
            allow_underdetermined=.true.)
        if (.not.ok) return
        active=pack([(i,i=1,n)],freq>0.0_dp)
        allocate(beta(k),eta(n),mu(n),d1(n),d2(n))
        beta=0.0_dp
        res%message='Starting coefficients must imply valid interior means; supply feasible start_params'
        if (present(start_params)) then
            if (size(start_params)/=k) return
            if (.not.all(ieee_is_finite(start_params))) return
            beta=start_params
        else
            ! Keep a feasible origin for log-link fits, including underdetermined ridge.
            call nb_link_values(extra,a,res%link,res%link_power,mu,d1,d2,ok)
            if (.not.ok) then
                initial_y=sum((fw(active)/maxval(fw))*y(active))/sum(fw(active)/maxval(fw))
                initial_y=max(exp(-20.0_dp),min(exp(20.0_dp),initial_y))
                if (res%link=='cloglog') initial_y=min(0.8_dp,max(0.1_dp,initial_y))
                target_eta=nb_link_forward(initial_y,a,res%link,res%link_power)
                ! Prefer an exact constant-column start when possible. Otherwise
                ! project the constant target minus offsets onto the weighted design.
                do j=1,k
                    if (design(1,j)==0.0_dp) cycle
                    if (.not.all(design(:,j)==design(1,j))) cycle
                    beta(j)=(target_eta-sum(fw(active)/maxval(fw)*extra(active))/ &
                        sum(fw(active)/maxval(fw)))/design(1,j)
                    exit
                end do
                call nb_link_values(matmul(design,beta)+extra,a,res%link,res%link_power,mu,d1,d2,ok)
                if (.not.ok) then
                    cols=maxval(abs(design),dim=1)
                    where (cols==0.0_dp) cols=1.0_dp
                    sw=sqrt(fw(active)/maxval(fw))
                    target=sw*(target_eta-extra(active))
                    initial=ols(target,design(active,:)*spread(sw,2,k)/spread(cols,1,size(active)))
                    if (allocated(initial%params)) beta=initial%params/cols
                end if
            end if
        end if
        call nb_link_values(matmul(design,beta)+extra,a,res%link,res%link_power,mu,d1,d2,ok)
        if (.not.ok) return
        pen=0.05_dp
        if (present(penalty_alpha)) pen=penalty_alpha
        maxit=500
        if (present(max_iter)) maxit=max_iter
        if (present(alpha_vector)) then
            res%message='Specify penalty_alpha or alpha_vector, not both'
            if (present(penalty_alpha)) return
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha_vector=alpha_vector, &
                l1_wt=l1_wt,start_params=beta,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        else
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha=pen, &
                l1_wt=l1_wt,start_params=beta,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        end if
        res%status=res%regularization%status
        res%message=res%regularization%message
        res%converged=res%regularization%converged
        res%iterations=res%regularization%iterations
        if (.not.allocated(res%regularization%params)) return
        res%params=res%regularization%params
        res%exog=design; res%offset=extra
        res%freq_weights=freq; res%var_weights=variance_weights
        eta=matmul(design,res%params)+extra
        call nb_link_values(eta,a,res%link,res%link_power,mu,d1,d2,ok)
        if (.not.ok) then
            res%status=3; res%converged=.false.; res%message='Invalid final mean'
            return
        end if
        ll=glm_nb_loglike(y,mu,a,fw)
        res%llf=ll
        res%fittedvalues=mu
        res%fitted_variance=mu*(1.0_dp+a*mu)
        res%zero_probability=exp(-log1p_safe(a*mu)/a)
        res%resid_response=y-mu
        res%resid_pearson=sqrt(variance_weights)*(y-mu)/sqrt(res%fitted_variance)
        allocate(res%resid_deviance(n))
        do i=1,n
            res%resid_deviance(i)=sign(sqrt(max(0.0_dp,variance_weights(i)*nb_deviance_obs(y(i),mu(i),a))),y(i)-mu(i))
        end do
        res%pearson_chi2=sum(freq(active)*res%resid_pearson(active)**2)
        res%deviance=glm_nb_deviance(y,mu,a,fw)
        if (res%regularization%refitted) then
            selected=res%regularization%selected
            m=size(selected)
            res%df_resid=res%nobs_effective-real(m,dp)
            call discrete_glm_scale(res%pearson_chi2,res%deviance,res%df_resid,refit_scale,refit_scale_type,phi,ok)
            if (.not.ok) then
                res%status=4; res%converged=.false.; res%message='Invalid selected-model dispersion'; return
            end if
            res%cov_params=res%regularization%cov_params
            reduced=res%glm_negative_binomial_results
            allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
            reduced%params=res%params(selected); reduced%exog=design(:,selected)
            reduced%cov_params=res%cov_params(selected,selected)
            reduced%bse=sqrt(max(0.0_dp,[(reduced%cov_params(i,i),i=1,m)]))
            reduced%zvalues=reduced%bse; reduced%pvalues=reduced%bse
            if (present(cov_type)) then
                if (trim(cov_type)/='nonrobust') then
                    if (m==0.or.m>=n) then
                        res%status=4; res%converged=.false.
                        res%message='Robust refit requires 1 <= selected coefficients < physical rows'; return
                    end if
                    call nb_robust_covariance(reduced,y,active,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
                        time,hac_correction,scaling_factor)
                    if (reduced%status/=0) then
                        res%status=4; res%converged=.false.; res%message=reduced%message; return
                    end if
                end if
            end if
            if (reduced%cov_type=='nonrobust') reduced%cov_params=phi*reduced%cov_params
            if (.not.all(ieee_is_finite(reduced%cov_params))) then
                res%status=4; res%converged=.false.; res%message='Nonrepresentable refit covariance'; return
            end if
            call expand_refit_covariance(selected,reduced%cov_params,res%cov_params, &
                res%bse,res%zvalues,res%pvalues,res%params)
            res%regularization%cov_params=res%cov_params
            res%cov_type=reduced%cov_type; res%n_clusters=reduced%n_clusters; res%hac_lags=reduced%hac_lags
            res%scaling_factor=reduced%scaling_factor
            call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
                res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
            if (res%status/=0) then
                res%converged=.false.; return
            end if
            res%scale=phi; res%fitted_variance=phi*res%fitted_variance
            res%llf=res%llf/phi
            res%aic=-2.0_dp*res%llf+2.0_dp*real(m,dp)
            res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(m,dp)
            if (.not.all(ieee_is_finite(res%fitted_variance)).or.any(res%fitted_variance<=0.0_dp).or. &
                .not.all(ieee_is_finite([res%llf,res%aic,res%bic_llf]))) then
                res%status=4; res%converged=.false.; res%message='Nonrepresentable refit dispersion diagnostics'
            end if
        end if
    contains
        subroutine evaluate(b,ll,score,info,valid)
            real(dp), intent(in) :: b(:)
            real(dp), intent(out) :: ll,score(:),info(:,:)
            logical, intent(out) :: valid
            real(dp) :: lin(n),mean(n),jac(n),d2(n),ratio(n),w(n),s(n)
            integer :: j
            lin=matmul(design,b)+extra
            call nb_link_values(lin,a,res%link,res%link_power,mean,jac,d2,valid)
            if (.not.valid) return
            ll=glm_nb_loglike(y,mean,a,fw)
            ratio=nb_score_ratio(mean,jac,a,res%link)
            w=fw*jac*ratio
            s=0.0_dp
            s(active)=fw(active)*(y(active)-mean(active))*ratio(active)
            score=matmul(transpose(design),s)
            do j=1,k
                info(:,j)=matmul(transpose(design),w*design(:,j))
            end do
            valid=ieee_is_finite(ll).and.all(ieee_is_finite(score)).and.all(ieee_is_finite(info))
        end subroutine evaluate
    end function glm_negative_binomial_fit_regularized

    pure function nb_link_forward(mu,a,link,p) result(eta)
        real(dp), intent(in) :: mu,a,p
        character(len=*), intent(in) :: link
        real(dp) :: eta
        select case(link)
        case('log'); eta=log(mu)
        case('identity'); eta=mu
        case('cloglog'); eta=log(-log1p_safe(-mu))
        case('negative_binomial'); eta=-log1p_safe(1.0_dp/(a*mu))
        case('power'); eta=exp(p*log(mu))
        case default; eta=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
    end function nb_link_forward

    subroutine nb_link_values(eta,a,link,p,mu,d1,d2,ok)
        !! Inverse link and its first two derivatives. Reject invalid domains,
        !! rather than clip trial values (which changes the objective).
        real(dp), intent(in) :: eta(:),a,p
        character(len=*), intent(in) :: link
        real(dp), intent(out) :: mu(:),d1(:),d2(:)
        logical, intent(out) :: ok
        real(dp) :: t(size(eta))
        ok=.false.
        if (.not.all(ieee_is_finite(eta))) return
        select case(link)
        case('log')
            if (any(abs(eta)>40.0_dp)) return
            mu=exp(eta); d1=mu; d2=mu
        case('identity')
            mu=eta; d1=1.0_dp; d2=0.0_dp
        case('cloglog')
            if (any(eta< -40.0_dp).or.any(eta>log(-log(epsilon(1.0_dp))))) return
            t=exp(eta); mu=-expm1_safe(-t)
            d1=t*exp(-t); d2=d1*(1.0_dp-t)
            if (any(mu>=1.0_dp)) return
        case('negative_binomial')
            if (any(eta>=0.0_dp).or.any(eta< -120.0_dp)) return
            mu=exp(eta)/(a*(-expm1_safe(eta)))
            if (any(mu<exp(-40.0_dp)).or.any(mu>exp(40.0_dp))) return
            d1=mu*(1.0_dp+a*mu); d2=d1*(1.0_dp+2.0_dp*a*mu)
        case('power')
            if (any(eta<exp(-40.0_dp)).or.any(eta>exp(40.0_dp)).or.p==0.0_dp) return
            t=log(eta)/p
            if (any(abs(t)>40.0_dp)) return
            mu=exp(t); d1=mu/(p*eta); d2=d1*(1.0_dp/p-1.0_dp)/eta
        case default
            return
        end select
        if (.not.all(ieee_is_finite(mu)).or..not.all(ieee_is_finite(d1)).or..not.all(ieee_is_finite(d2))) return
        if (any(mu<exp(-40.0_dp)).or.any(mu>exp(40.0_dp)).or.any(d1==0.0_dp)) return
        ok=.true.
    end subroutine nb_link_values

    pure function nb_score_ratio(mu,d1,a,link) result(r)
        real(dp), intent(in) :: mu(:),d1(:),a
        character(len=*), intent(in) :: link
        real(dp) :: r(size(mu))
        select case(link)
        case('log'); r=1.0_dp/(1.0_dp+a*mu)
        case('negative_binomial'); r=1.0_dp
        case default; r=d1/(mu*(1.0_dp+a*mu))
        end select
    end function nb_score_ratio

    subroutine nb_information_inverse(x,w,bread,ok)
        !! Observed row weights need not be positive for noncanonical links;
        !! invert the full SPD information matrix, not a weighted design.
        real(dp), intent(in) :: x(:,:),w(:)
        real(dp), allocatable, intent(out) :: bread(:,:)
        logical, intent(out) :: ok
        real(dp) :: info(size(x,2),size(x,2)),lower(size(x,2),size(x,2)), &
            unit(size(x,2)),tmp(size(x,2)),sol(size(x,2))
        integer :: k,i,j,status
        k=size(x,2); ok=.false.
        allocate(bread(k,k))
        info=matmul(transpose(x),x*spread(w,2,k))
        if (.not.all(ieee_is_finite(info))) return
        call cholesky_lower(info,lower,status)
        if (status/=linalg_status_success) return
        do j=1,k
            unit=0.0_dp; unit(j)=1.0_dp
            call solve_lower(lower,unit,tmp,status)
            if (status/=linalg_status_success) return
            sol=0.0_dp
            do i=k,1,-1
                sol(i)=(tmp(i)-dot_product(lower(i+1:k,i),sol(i+1:k)))/lower(i,i)
            end do
            bread(:,j)=sol
        end do
        bread=0.5_dp*(bread+transpose(bread))
        ok=all(ieee_is_finite(bread))
    end subroutine nb_information_inverse

    subroutine nb_robust_covariance(res,y,active,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
            time,hac_correction,scaling_factor)
        !! Use observed information for robust inference.
        !! HC/HAC use sqrt(frequency); cluster sums use full frequency.
        type(glm_negative_binomial_results), intent(inout) :: res
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: active(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(sandwich_covariance_result) :: panel
        logical, intent(in), optional :: use_correction
        character(len=:), allocatable :: ct, kern
        real(dp), allocatable :: score_factor(:), scores(:,:), cv(:,:), cross(:,:), m2(:,:), m12(:,:)
        real(dp), allocatable :: mu(:), obs(:), bread(:,:), eta(:), d1(:), d2(:), r(:)
        type(regression_results) :: stepfit
        real(dp) :: w, nan
        integer :: n,k,i,lag,lags,ng,ng2,ng12
        logical :: corrected, ok
        if (res%status/=0) return
        ct='nonrobust'
        if (present(cov_type)) ct=trim(cov_type)
        if (present(scaling_factor)) then
            if (.not.ieee_is_finite(scaling_factor).or.scaling_factor<=0.0_dp.or.ct=='nonrobust') then
                res%status=3; res%message='scaling_factor requires robust covariance and a positive finite value'
                return
            end if
        end if
        if (ct=='nonrobust') return
        res%status=3
        res%message='Unsupported covariance type: use nonrobust, HC0-HC3, HAC, cluster, hac-panel or hac-groupsum'
        select case(ct)
        case('hc0','HC0'); ct='HC0'
        case('hc1','HC1'); ct='HC1'
        case('hc2','HC2'); ct='HC2'
        case('hc3','HC3'); ct='HC3'
        case('hac','HAC'); ct='HAC'
        case('cluster','hac-panel','hac-groupsum')
        case default; return
        end select
        n=res%nobs; k=size(res%params)
        if (k==0) then
            res%converged=.false.; res%message='Robust covariance requires at least one free coefficient'; return
        end if
        corrected=ct=='cluster'
        if (present(use_correction)) corrected=use_correction
        lags=0; kern='bartlett'; ng=0
        if (ct=='hac-panel'.or.ct=='hac-groupsum') then
            res%message='Panel HAC does not accept groups2'
            if (present(groups2)) return
            res%message='Panel HAC requires hac_lags'
            if (.not.present(hac_lags)) return
            lags=hac_lags
        else if (ct=='HAC') then
            res%message='HAC needs hac_lags in [0,n-1] and kernel bartlett or uniform'
            if (.not.present(hac_lags)) return
            lags=hac_lags
            if (lags<0.or.lags>=n) return
            if (present(kernel)) kern=trim(kernel)
            if (kern/='bartlett'.and.kern/='uniform') return
        else if (ct=='cluster') then
            res%message='Cluster covariance needs n integer group labels per dimension'
            if (.not.present(groups)) return
            if (size(groups)/=n) return
            if (present(groups2)) then
                if (size(groups2)/=n) return
            end if
        end if
        res%message='Robust covariance is not representable'
        mu=res%fittedvalues(active)
        allocate(score_factor(n)); score_factor=0.0_dp
        if (res%link=='log') then
            ! Preserve the cancellation-free log-link expression at small alpha.
            obs=res%freq_weights(active)*res%var_weights(active)*mu/(1.0_dp+res%alpha*mu)* &
                ((1.0_dp+res%alpha*y(active))/(1.0_dp+res%alpha*mu))
            if (.not.all(ieee_is_finite(obs)).or.any(obs<=0.0_dp)) return
            stepfit=wls(res%resid_response(active),res%exog(active,:),obs)
            if (stepfit%status/=0.or.stepfit%rank/=k) then
                res%message='Observed NB2 information is singular'
                return
            end if
            bread=stepfit%normalized_cov_params
            score_factor(active)=res%resid_response(active)/(1.0_dp+res%alpha*mu)*res%var_weights(active)
        else
            eta=matmul(res%exog(active,:),res%params)+res%offset(active)
            allocate(d1(size(active)),d2(size(active)))
            call nb_link_values(eta,res%alpha,res%link,res%link_power,mu,d1,d2,ok)
            if (.not.ok) return
            r=nb_score_ratio(mu,d1,res%alpha,res%link)
            obs=d1*r
            if (res%link/='negative_binomial') then
                obs=obs-res%resid_response(active)*r*(d2/d1-r*(1.0_dp+2.0_dp*res%alpha*mu))
            end if
            obs=obs*res%freq_weights(active)*res%var_weights(active)
            if (.not.all(ieee_is_finite(obs))) return
            call nb_information_inverse(res%exog(active,:),obs,bread,ok)
            if (.not.ok) then
                res%message='Observed NB2 information is not positive definite'
                return
            end if
            score_factor(active)=res%resid_response(active)*r*res%var_weights(active)
        end if
        if (ct=='cluster') then
            score_factor(active)=score_factor(active)*res%freq_weights(active)
        else
            score_factor(active)=score_factor(active)*sqrt(res%freq_weights(active))
        end if
        if (.not.all(ieee_is_finite(score_factor))) return
        scores=matmul(res%exog,bread)*spread(score_factor,2,k)
        if (.not.all(ieee_is_finite(scores))) return
        select case(ct)
        case('hac-panel','hac-groupsum')
            scores=res%exog*spread(score_factor,2,k)
            panel=panel_hac_covariance(scores,bread,ct,hac_lags,groups,time,kernel,hac_correction,use_correction)
            res%message=panel%message
            if (panel%status/=0) return
            cv=panel%cov; ng=panel%n_clusters
        case('cluster')
            call clustered_meat(scores,groups,cv,ng)
            res%message='At least two distinct clusters per dimension are required'
            if (ng<2) return
            if (corrected) cv=cv*cluster_factor(n,k,ng)
            if (present(groups2)) then
                call clustered_meat(scores,groups2,m2,ng2)
                if (ng2<2) return
                call clustered_meat(scores,groups,m12,ng12,groups2)
                if (corrected) then
                    m2=m2*cluster_factor(n,k,ng2)
                    m12=m12*cluster_factor(n,k,ng12)
                end if
                cv=cv+m2-m12
                ng=min(ng,ng2)
            end if
        case default
            cv=matmul(transpose(scores),scores)
            if (ct=='HAC') then
                do lag=1,lags
                    w=1.0_dp
                    if (kern=='bartlett') w=1.0_dp-real(lag,dp)/real(lags+1,dp)
                    cross=matmul(transpose(scores(lag+1:n,:)),scores(:n-lag,:))
                    cv=cv+w*(cross+transpose(cross))
                end do
                if (corrected) cv=cv*real(n,dp)/real(n-k,dp)
            end if
            ! All four GLM HC labels dispatch to uncorrected score White in
            ! statsmodels 0.14.6 (not the leverage-adjusted OLS formulas).
        end select
        res%message='Robust covariance is not representable'
        cv=0.5_dp*cv+0.5_dp*transpose(cv)
        if (present(scaling_factor)) cv=cv*scaling_factor
        if (.not.all(ieee_is_finite(cv))) return
        res%scaling_factor=1.0_dp
        if (present(scaling_factor)) res%scaling_factor=scaling_factor
        res%cov_params=cv
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        do i=1,k
            res%bse(i)=nan; res%zvalues(i)=nan; res%pvalues(i)=nan
            ! Uniform HAC and two-way cluster estimates can be indefinite.
            if (cv(i,i)<0.0_dp) cycle
            res%bse(i)=sqrt(cv(i,i))
            if (res%bse(i)>0.0_dp) then
                res%zvalues(i)=res%params(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
            end if
        end do
        res%cov_type=ct; res%hac_lags=lags; res%n_clusters=ng
        res%status=0; res%message='OK'
    end subroutine nb_robust_covariance

    pure function glm_nb_loglike(y,mu,alpha,weights) result(ll)
        !! Total fixed-alpha NB2 likelihood; weights are freq*var weights.
        real(dp), intent(in) :: y(:)                 !! Nonnegative responses (n)
        real(dp), intent(in) :: mu(:)                !! Strictly positive mean (n)
        real(dp), intent(in) :: alpha                !! Fixed alpha>0
        real(dp), intent(in), optional :: weights(:) !! Nonnegative combined weights (n)
        real(dp) :: ll                             !! Weighted total log likelihood
        real(dp) :: a_inv, amu, logterm, term, w
        integer :: i
        ll=0.0_dp
        a_inv=1.0_dp/alpha
        do i=1,size(y)
            w=1.0_dp
            if (present(weights)) w=weights(i)
            if (w==0.0_dp) cycle
            amu=alpha*mu(i)
            logterm=log1p_safe(amu)
            ! Combine y*log(alpha) with the gamma ratio for small alpha.
            if (a_inv>=10.0_dp) then
                term=log_gamma_ratio_scaled(a_inv,y(i))+y(i)*log(mu(i))
            else
                term=log_gamma_difference(a_inv,y(i))+y(i)*log(amu)
            end if
            term=term-log_gamma(y(i)+1.0_dp)-(a_inv+y(i))*logterm
            ll=ll+w*term
        end do
    end function glm_nb_loglike

    pure function glm_nb_deviance(y,mu,alpha,weights) result(dev)
        !! NB2 deviance with saturated mean y; alpha fixed.
        real(dp), intent(in) :: y(:)                 !! Counts (n)
        real(dp), intent(in) :: mu(:)                !! Predicted means (n)
        real(dp), intent(in) :: alpha                !! Fixed dispersion
        real(dp), intent(in) :: weights(:)           !! Combined positive weights (n)
        real(dp) :: dev
        real(dp) :: term
        integer :: i
        dev=0.0_dp
        do i=1,size(y)
            if (weights(i)==0.0_dp) cycle
            term=nb_deviance_obs(y(i),mu(i),alpha)
            dev=dev+weights(i)*term
        end do
    end function glm_nb_deviance

    pure elemental function nb_deviance_obs(y,mu,a) result(dev)
        real(dp), intent(in) :: y,mu,a
        real(dp) :: dev
        dev=-(y+1.0_dp/a)*(log1p_safe(a*y)-log1p_safe(a*mu))
        if (y>0.0_dp) dev=dev+y*(log(y)-log(mu))
        dev=2.0_dp*dev
    end function nb_deviance_obs

    function glm_nb_predict(self,xnew,offset,exposure,valid) result(mean)
        !! Predict E[Y|X] with the fitted link, optionally including offsets/exposures.
        class(glm_negative_binomial_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)            !! New design (m,p), with or without added intercept
        real(dp), intent(in), optional :: offset(:)  !! New additive offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New positive exposures (m)
        logical, intent(out), optional :: valid      !! True if input is valid and predictions computed
        real(dp), allocatable :: mean(:)             !! Predicted means (m); empty when invalid
        real(dp), allocatable :: eta(:), mu(:), d1(:), d2(:)
        integer :: m,k
        logical :: ok
        if (present(valid)) valid=.false.
        allocate(mean(0))
        if (self%status/=0 .or. .not.allocated(self%params)) return
        m=size(xnew,1)
        k=size(self%params)
        if (.not.all(ieee_is_finite(xnew))) return
        if (self%inserted_intercept .and. size(xnew,2)==k-1) then
            eta=self%params(1)+matmul(xnew,self%params(2:))
        else if (size(xnew,2)==k) then
            eta=matmul(xnew,self%params)
        else
            return
        end if
        if (present(offset)) then
            if (size(offset)/=m) return
            if (.not.all(ieee_is_finite(offset))) return
            eta=eta+offset
        end if
        if (present(exposure)) then
            if (self%link/='log') return
            if (size(exposure)/=m) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            eta=eta+log(exposure)
        end if
        allocate(mu(m),d1(m),d2(m))
        call nb_link_values(eta,self%alpha,self%link,self%link_power,mu,d1,d2,ok)
        if (.not.ok) return
        mean=mu
        if (present(valid)) valid=.true.
    end function glm_nb_predict
end module statsmodels_glm_negative_binomial
