! SPDX-License-Identifier: MIT
! Weighted binomial and Poisson GLMs via damped IRLS.
module statsmodels_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, wls, add_constant
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_binary_margins, only: binary_marginal_effects, binary_marginal_effects_results, &
        count_mean_marginal_effects, glm_mean_marginal_effects
    use statsmodels_glm_power, only : prepare_power_weights, discrete_glm_scale, &
        refit_options_valid, expand_refit_covariance
    use statsmodels_sandwich_covariance, only : clustered_meat, cluster_factor, &
        panel_hac_covariance, sandwich_covariance_result
    use statsmodels_conditional_enet, only : conditional_enet_result, fit_conditional_enet
    use scifort_math, only : log1p_safe, expm1_safe
    use scifort_normal, only : normal_isf
    use statsmodels_glm_influence, only : glm_influence, glm_influence_results
    use statsmodels_glm_prediction, only: glm_prediction_results, glm_prediction_from_fit, &
        glm_set_inference, glm_coefficient_intervals
    use statsmodels_glm_score_core, only: glm_score_test_result, glm_score_test_from_eta
    use statsmodels_glm_wald, only: glm_contrast_results, glm_wald_results, &
        contrast_test => glm_t_test, joint_test => glm_wald_test, &
        glm_wald_term_results, glm_wald_constraint, term_test => glm_wald_test_terms
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: glm_results, glm_binomial, glm_poisson
    public :: glm_regularized_results, glm_binomial_fit_regularized, glm_poisson_fit_regularized

    interface glm_binomial_fit_regularized
        module procedure glm_binomial_regularized_vector, glm_binomial_regularized_grouped
    end interface

    interface glm_binomial
        module procedure glm_binomial_vector, glm_binomial_grouped
    end interface

    type :: glm_results
        real(dp), allocatable :: exog(:,:)       !! Training design
        !! GLM with dispersion equal to one by default.
        real(dp), allocatable :: params(:)       !! coefficient estimates, length k
        real(dp), allocatable :: bse(:)          !! asymptotic standard errors, length k
        real(dp), allocatable :: zvalues(:)      !! coefficients / standard errors
        real(dp), allocatable :: pvalues(:)      !! two-sided Wald p-values (normal or Student-t)
        real(dp), allocatable :: cov_params(:,:) !! Model-based or robust covariance
        real(dp), allocatable :: fittedvalues(:) !! fitted means in response space
        real(dp), allocatable :: resid_response(:) !! n_trials*(y-mu) for binomial; y-mu for Poisson
        real(dp) :: llf = 0.0_dp                 !! maximized log likelihood
        real(dp) :: aic = 0.0_dp                 !! -2*LL + 2*k
        real(dp) :: bic_llf = 0.0_dp             !! -2*LL + log(sum(freq_weights))*k
        real(dp) :: deviance = 0.0_dp            !! weighted total deviance
        real(dp) :: pearson_chi2 = 0.0_dp        !! weighted Pearson chi-square
        real(dp) :: scale = 1.0_dp               !! dispersion, default one
        integer :: nobs = 0                     !! observation count
        real(dp) :: df_resid = 0.0_dp           !! Sum of frequency weights minus rank(X)
        logical :: use_t=.false.
        real(dp) :: df_resid_inference=-1.0_dp
        real(dp) :: nobs_effective = 0.0_dp     !! Sum of frequency weights
        integer :: iterations = 0               !! accepted IRLS iterations
        integer :: status = 1                   !! zero on success
        logical :: converged = .false.          !! true when IRLS converges
        logical :: inserted_intercept = .false. !! whether a column of ones was prepended
        character(len=12) :: cov_type = 'nonrobust' !! Score covariance type
        real(dp) :: scaling_factor=1.0_dp !! Multiplicative robust covariance adjustment
        integer :: n_clusters = 0               !! Minimum cluster count (two-way)
        integer :: hac_lags = 0                 !! HAC maximum lag
        character(len=12) :: link = 'logit'       !! Inverse-link identifier
        character(len=12) :: family = ''         !! binomial or poisson
        character(len=160) :: message = 'Not fitted'
        real(dp), allocatable :: offset(:)       !! Optional combined fixed training linear predictor
        real(dp), allocatable :: freq_weights(:), var_weights(:), n_trials(:)
        real(dp), allocatable :: fitted_variance(:) !! Dispersion-adjusted proportion/rate variance
    contains
        procedure :: conf_int => glm_conf_int
        procedure, private :: glm_t_vector, glm_t_matrix
        generic :: t_test => glm_t_vector, glm_t_matrix
        procedure :: wald_test => glm_wald_test
        procedure :: f_test => glm_f_test
        procedure :: wald_test_terms => glm_wald_test_terms
        procedure :: get_prediction => glm_get_prediction
        procedure :: score_test => glm_score_test
        procedure :: get_influence => glm_get_influence
        procedure :: get_margeff => logit_marginal_effects
        procedure :: predict => glm_predict
    end type glm_results

    type, extends(glm_results) :: glm_regularized_results
        type(conditional_enet_result) :: regularization
    end type glm_regularized_results

contains
    function glm_t_vector(self,r,q,use_t,alpha) result(out)
        class(glm_results), intent(in) :: self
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

    function glm_t_matrix(self,r,q,use_t,alpha) result(out)
        class(glm_results), intent(in) :: self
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

    function glm_wald_test(self,r,q,use_f) result(out)
        class(glm_results), intent(in) :: self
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

    function glm_wald_test_terms(self,term_names,skip_single,combine_terms,extra_constraints,use_f) result(out)
        class(glm_results), intent(in) :: self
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

    function glm_f_test(self,r,q) result(out)
        class(glm_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(glm_wald_results) :: out
        out=self%wald_test(r,q,use_f=.true.)
    end function

    function glm_conf_int(self,alpha) result(ci)
        class(glm_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        ci=glm_coefficient_intervals(self%params,self%bse,self%status,self%use_t,self%df_resid_inference,alpha)
    end function

    function glm_get_prediction(self,x,offset,exposure,alpha,which,average,agg_weights,statsmodels_compat) result(out)
        class(glm_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:),alpha,agg_weights(:)
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,statsmodels_compat
        type(glm_prediction_results) :: out
        out%message='Prediction inference requires a successful fit with coefficient covariance'
        if (self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        out=glm_prediction_from_fit(self%params,self%cov_params,trim(self%family),trim(self%link), &
            self%inserted_intercept,self%exog,self%offset,x,offset,exposure,alpha,which,average,agg_weights, &
            use_t=self%use_t,df_resid_inference=self%df_resid_inference,df_resid=self%df_resid, &
            statsmodels_compat=statsmodels_compat)
    end function glm_get_prediction

    function glm_score_test(self,exog_extra,cov_type,observed,hypothesis,statsmodels_compat,scale) result(out)
        !! Test omitted regressors using the stored null fit, without refitting.
        class(glm_results), intent(in) :: self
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
        type is(glm_results)
        class default
            return
        end select
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%params).or..not.allocated(self%exog)) return
        if (.not.allocated(self%fittedvalues).or..not.allocated(self%resid_response)) return
        if (size(self%fittedvalues)/=size(self%resid_response)) return
        if (size(self%exog,1)/=size(self%fittedvalues).or.size(self%exog,2)/=size(self%params)) return
        y=self%fittedvalues+self%resid_response
        if (allocated(self%n_trials)) then
            if (size(self%n_trials)/=size(y)) return
            if (any(self%n_trials<=0.0_dp)) return
            y=self%fittedvalues+self%resid_response/self%n_trials
        end if
        eta=matmul(self%exog,self%params)
        if (allocated(self%offset)) then
            if (size(self%offset)/=size(y)) return
            eta=eta+self%offset
        end if
        phi=self%scale
        if (present(scale)) phi=scale
        ct=trim(self%cov_type)
        if (present(cov_type)) ct=cov_type
        out=glm_score_test_from_eta(y,eta,self%exog,exog_extra,trim(self%family),trim(self%link),phi, &
            freq_weights=self%freq_weights,var_weights=self%var_weights, &
            n_trials=self%n_trials, &
            cov_type=ct,observed=observed,statsmodels_compat=statsmodels_compat,hypothesis=hypothesis)
        out%null_fit_status=self%status
        out%null_params=self%params
    end function glm_score_test

    function glm_get_influence(self,observed) result(out)
        !! One-step influence diagnostics for a successful ordinary fit.
        class(glm_results), intent(in) :: self
        logical, intent(in), optional :: observed
        type(glm_influence_results) :: out
        real(dp), allocatable :: y(:)
        out%message='Influence requires a successful ordinary GLM fit with covariance and training data'
        select type(self)
        type is(glm_results)
        class default
            return
        end select
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%params).or..not.allocated(self%cov_params).or..not.allocated(self%exog)) return
        if (.not.allocated(self%fittedvalues).or..not.allocated(self%resid_response)) return
        if (size(self%fittedvalues)/=size(self%resid_response)) return
        y=self%fittedvalues+self%resid_response
        if (allocated(self%n_trials)) then
            if (size(self%n_trials)/=size(y)) return
            if (any(self%n_trials<=0.0_dp)) return
            y=self%fittedvalues+self%resid_response/self%n_trials
        end if
        out=glm_influence(y,self%exog,self%params,self%family,scale=self%scale,observed=observed, &
            offset=self%offset,cov_params=self%cov_params,link=self%link, &
            freq_weights=self%freq_weights,var_weights=self%var_weights,n_trials=self%n_trials)
    end function glm_get_influence


    function logit_marginal_effects(self,x,at,method,dummy,count,atexog,alpha,offset,exposure) result(res)
        class(glm_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:)
        character(len=*), intent(in), optional :: at
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: dummy
        logical, intent(in), optional :: count
        real(dp), intent(in), optional :: atexog(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: offset(:), exposure(:)
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: design(:,:), fixed(:)
        if (self%family=='poisson') then
            res%message='Need a successful Poisson fit and reference design'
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
            ! Legacy manually constructed Poisson results may retain the
            ! default logit label; retain their historical log-link behavior.
            if (self%link/='identity'.and.self%link/='sqrt') then
                res=count_mean_marginal_effects(self%params,design,self%cov_params,self%inserted_intercept, &
                    at,method,dummy,count,atexog,alpha,fixed,exposure)
            else
                if (present(exposure)) then
                    res%message='Exposure is supported only with the log link'
                    return
                end if
                res=glm_mean_marginal_effects(self%params,design,self%link,self%cov_params,self%inserted_intercept, &
                    at,method,dummy,count,atexog,alpha,fixed,exposure,positive_mean=.true.)
            end if
            return
        end if
        res%message='Exposure is not supported for binomial marginal effects'
        if (present(exposure)) return
        res%message='Need a successful binary GLM fit and reference design'
        if (self%status/=0.or.self%family/='binomial'.or..not.allocated(self%params)) return
        if (present(x)) then
            design=x
        else if (allocated(self%exog)) then
            design=self%exog
        else
            return
        end if
        if (present(offset)) then
            fixed=offset
        else if (.not.present(x).and..not.present(atexog)) then
            if (allocated(self%offset)) fixed=self%offset
        end if
        res=glm_mean_marginal_effects(self%params,design,self%link,self%cov_params,self%inserted_intercept, &
            at,method,dummy,count,atexog,alpha,fixed,probability_mean=.true.)
    end function logit_marginal_effects


    function glm_binomial_vector(y, x, add_intercept, max_iter, tol, offset, freq_weights, var_weights, &
        cov_type, hac_lags, groups, use_correction, groups2, kernel, link, start_params, fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Bernoulli outcomes or binomial proportions in [0,1], with a selectable binomial link.
        real(dp), intent(in) :: y(:), x(:,:)
        logical, intent(in), optional :: add_intercept
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol, offset(:), freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel, link, scale_type
        real(dp), intent(in), optional :: start_params(:), fixed_scale
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_results) :: res
        call fit_glm(y,x,'binomial',res,add_intercept,max_iter,tol,offset,freq_weights,var_weights, &
            link=link,start_params=start_params)
        call glm_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call apply_glm_scale(res,fixed_scale,scale_type)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_binomial_vector

    function glm_binomial_grouped(y, x, add_intercept, max_iter, tol, offset, freq_weights, var_weights, &
        cov_type, hac_lags, groups, use_correction, groups2, kernel, link, start_params, fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Each row of y holds [successes, failures], both nonnegative integer counts.
        real(dp), intent(in) :: y(:,:), x(:,:)
        logical, intent(in), optional :: add_intercept
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol, offset(:), freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel, link, scale_type
        real(dp), intent(in), optional :: start_params(:), fixed_scale
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_results) :: res
        real(dp), allocatable :: trials(:)
        res%family='binomial'; res%nobs=size(y,1)
        res%message='Grouped binomial response requires two finite nonnegative integer count columns'
        if (size(y,2)/=2) return
        if (.not.all(ieee_is_finite(y))) return
        if (any(y<0.0_dp).or.any(y/=anint(y)).or.any(y>exp(40.0_dp))) return
        trials=y(:,1)+y(:,2)
        res%message='Grouped binomial rows require at least one trial'
        if (any(trials<=0.0_dp)) return
        call fit_glm(y(:,1)/trials,x,'binomial',res,add_intercept,max_iter,tol,offset, &
            freq_weights,var_weights,trials=trials,link=link,start_params=start_params)
        call glm_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call apply_glm_scale(res,fixed_scale,scale_type)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_binomial_grouped

    function glm_poisson(y, x, add_intercept, max_iter, tol, offset, freq_weights, var_weights, exposure, &
        cov_type, hac_lags, groups, use_correction, groups2, kernel, link, start_params, fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Nonnegative counts, or rates with supplied variance weights; log/identity/sqrt link.
        real(dp), intent(in) :: y(:), x(:,:)
        logical, intent(in), optional :: add_intercept
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol, offset(:), freq_weights(:), var_weights(:), exposure(:)
        character(len=*), intent(in), optional :: cov_type, kernel, link, scale_type
        real(dp), intent(in), optional :: start_params(:), fixed_scale
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_results) :: res
        call fit_glm(y,x,'poisson',res,add_intercept,max_iter,tol,offset,freq_weights,var_weights,exposure, &
            link=link,start_params=start_params)
        call glm_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call apply_glm_scale(res,fixed_scale,scale_type)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_poisson

    function glm_binomial_regularized_vector(y,x,alpha,l1_wt,alpha_vector,add_intercept,offset, &
        start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,link, &
        refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Elastic-net binomial GLM for Bernoulli or proportion responses.
        real(dp), intent(in) :: y(:), x(:,:)
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),offset(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:)
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept,refit
        integer, intent(in), optional :: max_iter,max_cd_iter
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_regularized_results) :: res
        call fit_glm_enet(y,x,'binomial',res,alpha,l1_wt,alpha_vector,add_intercept,offset, &
            start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,link=link, &
            refit_scale=refit_scale,refit_scale_type=refit_scale_type,cov_type=cov_type,hac_lags=hac_lags, &
            groups=groups,use_correction=use_correction,groups2=groups2,kernel=kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)
    end function glm_binomial_regularized_vector

    function glm_binomial_regularized_grouped(y,x,alpha,l1_wt,alpha_vector,add_intercept,offset, &
        start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,link, &
        refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Elastic-net grouped binomial GLM; columns are successes and failures.
        real(dp), intent(in) :: y(:,:), x(:,:)
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),offset(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:)
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept,refit
        integer, intent(in), optional :: max_iter,max_cd_iter
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_regularized_results) :: res
        real(dp), allocatable :: nt(:)
        res%family='binomial'; res%nobs=size(y,1)
        res%message='Grouped binomial response requires two finite nonnegative integer count columns'
        if (size(y,2)/=2) return
        if (.not.all(ieee_is_finite(y))) return
        if (any(y<0.0_dp).or.any(y/=anint(y)).or.any(y>exp(40.0_dp))) return
        nt=y(:,1)+y(:,2)
        res%message='Grouped binomial rows require at least one trial'
        if (any(nt<=0.0_dp)) return
        call fit_glm_enet(y(:,1)/nt,x,'binomial',res,alpha,l1_wt,alpha_vector,add_intercept,offset, &
            start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,trials=nt,link=link, &
            refit_scale=refit_scale,refit_scale_type=refit_scale_type,cov_type=cov_type,hac_lags=hac_lags, &
            groups=groups,use_correction=use_correction,groups2=groups2,kernel=kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)
    end function glm_binomial_regularized_grouped

    function glm_poisson_fit_regularized(y,x,alpha,l1_wt,alpha_vector,add_intercept,offset, &
        start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,exposure,link, &
        refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Elastic-net Poisson GLM for counts or variance-weighted rates.
        real(dp), intent(in) :: y(:), x(:,:)
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),offset(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),exposure(:)
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept,refit
        integer, intent(in), optional :: max_iter,max_cd_iter
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_regularized_results) :: res
        call fit_glm_enet(y,x,'poisson',res,alpha,l1_wt,alpha_vector,add_intercept,offset, &
            start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,exposure=exposure,link=link, &
            refit_scale=refit_scale,refit_scale_type=refit_scale_type,cov_type=cov_type,hac_lags=hac_lags, &
            groups=groups,use_correction=use_correction,groups2=groups2,kernel=kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)
    end function glm_poisson_fit_regularized

    subroutine fit_glm_enet(y,x,family,res,alpha,l1_wt,alpha_vector,add_intercept,offset, &
        start_params,refit,max_iter,max_cd_iter,tol,freq_weights,var_weights,exposure,trials,link, &
        refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor)
        !! Minimize -weighted loglike/n + elastic-net penalty, using the physical row count n.
        real(dp), intent(in) :: y(:),x(:,:)
        character(len=*), intent(in) :: family
        character(len=*), intent(in), optional :: link
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_regularized_results), intent(out) :: res
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),offset(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),exposure(:),trials(:)
        logical, intent(in), optional :: add_intercept,refit
        integer, intent(in), optional :: max_iter,max_cd_iter
        real(dp), allocatable :: design(:,:),fixed(:),fw(:),vw(:),iw(:),nt(:),weight(:),constant(:)
        real(dp), allocatable :: eta(:),mu(:),variance(:),score(:),info(:,:)
        real(dp), allocatable :: initial(:),target(:)
        integer, allocatable :: active(:)
        type(regression_results) :: aux
        type(glm_results) :: reduced
        integer, allocatable :: selected(:)
        real(dp) :: phi,pearson
        real(dp) :: pen,nan,ll,bound,scalar,mean_y,lower_eta,upper_eta,shift_lo,shift_hi
        integer :: n,k,i,m,maxit,j,intercept_col
        logical :: ok,noncanonical,positive_poisson,restricted_binomial

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%llf=nan; res%aic=nan; res%bic_llf=nan; res%df_resid=-1.0_dp
        n=size(y); res%nobs=n; res%family=family
        res%message='Refit inference options require refit=.true. and valid scale/covariance arguments'
        if (.not.refit_options_valid(refit,refit_scale,refit_scale_type,cov_type,hac_lags, &
            groups,use_correction,groups2,kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)) return
        if (family=='poisson') then
            res%link='log'
            if (present(link)) then
                select case(trim(link))
                case('log','identity','sqrt')
                    res%link=trim(link)
                case default
                    res%message='Unsupported Poisson link'
                    return
                end select
            end if
        else if (present(link)) then
            select case(trim(link))
            case('logit','probit','cloglog','loglog','cauchit','identity','log','logc')
                res%link=trim(link)
            case('cauchy')
                res%link='cauchit'
            case('log-complement','log_complement')
                res%link='logc'
            case default
                res%message='Unsupported binomial link'
                return
            end select
        end if
        noncanonical=family=='binomial'.and.res%link/='logit'
        positive_poisson=family=='poisson'.and.res%link/='log'
        restricted_binomial=family=='binomial'.and.restricted_binomial_link(res%link)
        res%message='Expected finite y(n), x(n,k) with n>=1 and fitted design columns>=1'
        if (n<1.or.size(x,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2)
        if (k<1) return
        res%inserted_intercept=k>size(x,2)
        res%message='Invalid frequency or variance weights'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok, &
            allow_underdetermined=.true.)
        if (.not.ok) return
        allocate(nt(n),fixed(n),constant(n),eta(n),mu(n),variance(n),score(k),info(k,k))
        nt=1.0_dp; fixed=0.0_dp
        if (present(trials)) nt=trials
        if (present(offset)) then
            res%message='Offset must be a finite n-vector'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        if (present(exposure)) then
            if (positive_poisson) then
                res%message='Exposure is supported only with the log link'
                return
            end if
            res%message='Exposure must be a positive finite n-vector'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        res%message='Nonfinite combined offset'
        if (.not.all(ieee_is_finite(fixed))) return
        select case(family)
        case('binomial')
            res%message='Binomial response proportions must lie in [0,1]'
            if (any(y<0.0_dp).or.any(y>1.0_dp)) return
            constant=log_gamma(nt+1.0_dp)-log_gamma(nt*y+1.0_dp)-log_gamma(nt*(1.0_dp-y)+1.0_dp)
            bound=27.0_dp
        case('poisson')
            res%message='Poisson response must be nonnegative; rates require variance weights'
            if (any(y<0.0_dp).or.(.not.present(var_weights).and.any(y/=anint(y)))) return
            constant=-log_gamma(y+1.0_dp)
            bound=30.0_dp
        case default
            res%message='Unsupported family'
            return
        end select
        weight=iw*nt
        res%message='Nonfinite weighted likelihood constants'
        if (.not.all(ieee_is_finite(weight)).or..not.all(ieee_is_finite(constant))) return
        ! Unlike log-link Poisson, zero coefficients need not be feasible.
        ! Preserve explicit starts and try a positive constant mean or a
        ! weighted projection for automatic starts. The likelihood callback
        ! enforces positivity for every row during fitting and refitting.
        if (present(start_params)) then
            initial=start_params
        else if (positive_poisson) then
            allocate(initial(k)); initial=0.0_dp
            mean_y=max(sum(weight*y)/sum(weight),1.0e-4_dp)
            scalar=mean_y
            if (res%link=='sqrt') scalar=sqrt(mean_y)
            intercept_col=0
            do j=1,k
                if (design(1,j)==0.0_dp) cycle
                if (all(design(:,j)==design(1,j))) then
                    intercept_col=j
                    exit
                end if
            end do
            if (.not.valid_poisson_eta(fixed,res%link)) then
                if (intercept_col>0) then
                    initial(intercept_col)=(scalar-min(0.0_dp,minval(fixed)))/design(1,intercept_col)
                else
                    active=pack([(j,j=1,n)],fw>0.0_dp)
                    target=0.5_dp*y+0.5_dp*mean_y
                    if (res%link=='sqrt') target=sqrt(target)
                    aux=wls(target(active)-fixed(active),design(active,:),weight(active))
                    if (aux%status==0.and.allocated(aux%params)) initial=aux%params
                end if
            end if
        else if (restricted_binomial) then
            ! Zero coefficients are admissible only if the offset itself is
            ! interior. Otherwise try a constant mean, then a weighted
            ! projection and recentering (when a constant column exists).
            allocate(initial(k)); initial=0.0_dp
            call link_inverse(fixed,family,mu,res%link)
            if (.not.valid_binomial_mean(mu)) then
                mean_y=max(1.0e-4_dp,min(1.0_dp-1.0e-4_dp,sum(weight*y)/sum(weight)))
                scalar=binomial_forward(mean_y,trim(res%link))
                intercept_col=0
                do j=1,k
                    if (design(1,j)==0.0_dp) cycle
                    if (all(design(:,j)==design(1,j))) then
                        intercept_col=j
                        initial(j)=scalar/design(1,j)
                        exit
                    end if
                end do
                eta=fixed+matmul(design,initial)
                call link_inverse(eta,family,mu,res%link)
                if (.not.valid_binomial_mean(mu)) then
                    active=pack([(j,j=1,n)],fw>0.0_dp)
                    target=0.5_dp*y+0.5_dp*mean_y
                    do j=1,n
                        target(j)=binomial_forward(target(j),trim(res%link))
                    end do
                    aux=wls(target(active)-fixed(active),design(active,:),weight(active))
                    if (aux%status==0.and.allocated(aux%params)) initial=aux%params
                    eta=fixed+matmul(design,initial)
                    call link_inverse(eta,family,mu,res%link)
                    if (.not.valid_binomial_mean(mu).and.intercept_col>0.and.all(ieee_is_finite(eta))) then
                        lower_eta=1.0e-10_dp; upper_eta=1.0_dp-1.0e-10_dp
                        if (res%link/='identity') then
                            lower_eta=log(1.0e-10_dp); upper_eta=log1p_safe(-1.0e-10_dp)
                        end if
                        shift_lo=lower_eta-minval(eta); shift_hi=upper_eta-maxval(eta)
                        if (shift_lo<shift_hi) then
                            initial(intercept_col)=initial(intercept_col)+ &
                                (0.5_dp*shift_lo+0.5_dp*shift_hi)/design(1,intercept_col)
                        end if
                    end if
                end if
            end if
        end if
        if (restricted_binomial) then
            res%message='Need feasible initial binomial probabilities; supply start_params if needed'
            if (size(initial)/=k.or..not.all(ieee_is_finite(initial))) return
            call link_inverse(fixed+matmul(design,initial),family,mu,res%link)
            if (.not.valid_binomial_mean(mu)) return
        end if
        if (positive_poisson) then
            res%message='Need feasible positive initial predictor; supply start_params if needed'
            if (size(initial)/=k.or..not.all(ieee_is_finite(initial))) return
            if (.not.valid_poisson_eta(fixed+matmul(design,initial),res%link)) return
        end if
        ! Match the positive-response regularized GLM interface, including the
        ! default alpha and retaining coefficients with no L1 penalty in refits.
        pen=0.05_dp
        if (present(alpha)) pen=alpha
        maxit=500
        if (present(max_iter)) maxit=max_iter
        if (present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            if (present(alpha)) return
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha_vector=alpha_vector, &
                l1_wt=l1_wt,start_params=initial,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        else
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha=pen, &
                l1_wt=l1_wt,start_params=initial,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        end if
        res%status=res%regularization%status
        res%message=res%regularization%message
        res%converged=res%regularization%converged.and.res%status==0
        res%iterations=res%regularization%iterations
        if (.not.allocated(res%regularization%params)) return
        res%params=res%regularization%params
        res%exog=design
        if (present(offset).or.present(exposure)) res%offset=fixed
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        if (family=='binomial') res%n_trials=nt
        call evaluate(res%params,ll,score,info,ok)
        if (.not.ok) then
            res%status=3; res%converged=.false.; res%message='Invalid final linear predictor'
            return
        end if
        eta=matmul(design,res%params)+fixed
        call link_inverse(eta,family,mu,res%link)
        variance=mu
        if (family=='binomial') variance=mu*(1.0_dp-mu)
        res%fittedvalues=mu
        res%resid_response=nt*(y-mu)
        res%fitted_variance=variance/(vw*nt)
        res%llf=ll
        res%pearson_chi2=sum(weight*(y-mu)**2/variance)
        res%deviance=0.0_dp
        do i=1,n
            if (fw(i)==0.0_dp) cycle
            if (family=='binomial') then
                if (y(i)>0.0_dp) res%deviance=res%deviance+2.0_dp*weight(i)*y(i)*log(y(i)/mu(i))
                if (y(i)<1.0_dp) res%deviance=res%deviance+ &
                    2.0_dp*weight(i)*(1.0_dp-y(i))*log((1.0_dp-y(i))/(1.0_dp-mu(i)))
            else
                res%deviance=res%deviance+2.0_dp*iw(i)*(mu(i)-y(i))
                if (y(i)>0.0_dp) res%deviance=res%deviance+2.0_dp*iw(i)*y(i)*log(y(i)/mu(i))
            end if
        end do
        if (res%regularization%refitted) then
            selected=res%regularization%selected
            m=size(selected)
            res%df_resid=res%nobs_effective-real(m,dp)
            pearson=res%pearson_chi2
            if (family=='binomial') pearson=sum(iw*(y-mu)**2/variance)
            call discrete_glm_scale(pearson,res%deviance,res%df_resid,refit_scale,refit_scale_type,phi,ok)
            if (.not.ok) then
                res%status=4; res%converged=.false.; res%message='Invalid selected-model dispersion'; return
            end if
            res%cov_params=res%regularization%cov_params
            reduced=res%glm_results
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
                    call glm_robust_covariance(reduced,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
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
            if (family=='poisson') res%llf=res%llf/phi
            res%aic=-2.0_dp*res%llf+2.0_dp*real(m,dp)
            res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(m,dp)
            if (.not.all(ieee_is_finite(res%fitted_variance)).or.any(res%fitted_variance<=0.0_dp).or. &
                .not.all(ieee_is_finite([res%llf,res%aic,res%bic_llf]))) then
                res%status=4; res%converged=.false.; res%message='Nonrepresentable refit dispersion diagnostics'
            end if
        end if
    contains
        subroutine evaluate(beta,ll,gradient,fisher,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll,gradient(:),fisher(:,:)
            logical, intent(out) :: ok
            real(dp) :: lin(n),mean(n),w(n),s(n),term(n),d1(n),d2(n),v(n)
            integer :: j
            ok=.false.
            ll=0.0_dp; gradient=0.0_dp; fisher=0.0_dp
            lin=matmul(design,beta)+fixed
            if (.not.all(ieee_is_finite(lin))) return
            ! Stay within the inverse-link range shared with glm_results%predict.
            if (positive_poisson) then
                if (.not.valid_poisson_eta(lin,res%link)) return
                call link_inverse(lin,family,mean,res%link)
                term=constant+y*log(mean)-mean
                if (res%link=='identity') then
                    s=weight*(y-mean)/mean
                    w=weight/mean
                else
                    s=2.0_dp*weight*(y-mean)/lin
                    w=4.0_dp*weight
                end if
            else if (noncanonical) then
                ! Fisher scoring supplies a positive semidefinite quadratic
                ! model even when the observed Hessian is indefinite (cauchit).
                call binomial_link_values(lin,res%link,mean,d1,d2)
                if (.not.valid_binomial_mean(mean)) return
                v=mean*(1.0_dp-mean)
                term=constant+nt*(y*log(mean)+(1.0_dp-y)*log1p_safe(-mean))
                s=weight*(y-mean)*d1/v
                w=weight*d1**2/v
            else
                if (any(abs(lin)>bound)) return
                call link_inverse(lin,family,mean)
                s=weight*(y-mean)
                if (family=='binomial') then
                    ! Stable canonical log likelihood, avoiding log(1-mean) cancellation.
                    term=constant-nt*(log1p_safe(exp(-abs(lin)))+ &
                        max(lin,0.0_dp)*(1.0_dp-y)+max(-lin,0.0_dp)*y)
                    w=weight*mean*(1.0_dp-mean)
                else
                    term=constant+y*lin-mean
                    w=weight*mean
                end if
            end if
            ll=sum(iw*term)
            gradient=matmul(transpose(design),s)
            do j=1,k
                fisher(:,j)=matmul(transpose(design),w*design(:,j))
            end do
            ok=ieee_is_finite(ll).and.all(ieee_is_finite(gradient)).and.all(ieee_is_finite(fisher))
        end subroutine evaluate
    end subroutine fit_glm_enet

    subroutine fit_glm(y,x,family,res,add_intercept,max_iter,tol,offset,freq_weights,var_weights,exposure,trials, &
        link,start_params)
        real(dp), intent(in) :: y(:)                    !! responses, n
        real(dp), intent(in) :: x(:,:)                  !! original design matrix (n,p)
        character(len=*), intent(in) :: family        !! binomial or poisson
        character(len=*), intent(in), optional :: link
        type(glm_results), intent(out) :: res         !! estimated GLM
        logical, intent(in), optional :: add_intercept !! add constant when absent
        integer, intent(in), optional :: max_iter    !! IRLS limit, default 100
        real(dp), intent(in), optional :: tol        !! convergence threshold
        real(dp), intent(in), optional :: offset(:)   !! fixed linear predictor
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:), exposure(:), trials(:), start_params(:)
        real(dp), allocatable :: fixed(:), fw(:), vw(:), iw(:), nt(:), weight(:), base_var(:)
        integer, allocatable :: active(:)
        real(dp), allocatable :: design(:,:), beta(:), candidate(:), eta(:), mu(:), w(:), z(:)
        real(dp), allocatable :: trial_eta(:), trial_mu(:), direction(:)
        type(regression_results) :: aux
        real(dp) :: mean_y, old_ll, new_ll, alpha, tolerance, scalar, lower_eta, upper_eta, shift_lo, shift_hi
        integer :: n, k, maxit, it, j, trial, information_status, constant
        logical :: make_const, accepted, ok
        logical :: noncanonical, positive_poisson, restricted_binomial, constrained_domain
        n=size(y)
        res%nobs=n
        res%family=family
        if (family=='poisson') then
            res%link='log'
            if (present(link)) then
                select case(trim(link))
                case('log','identity','sqrt')
                    res%link=trim(link)
                case default
                    res%message='Unsupported Poisson link'
                    return
                end select
            end if
        else
            if (present(link)) then
                select case(trim(link))
                case('logit','probit','cloglog','loglog','cauchit','identity','log','logc')
                    res%link=trim(link)
                case('cauchy')
                    res%link='cauchit'
                case('log-complement','log_complement')
                    res%link='logc'
                case default
                    res%message='Unsupported binomial link'
                    return
                end select
            end if
        end if
        noncanonical=family=='binomial'.and.res%link/='logit'
        positive_poisson=family=='poisson'.and.res%link/='log'
        restricted_binomial=family=='binomial'.and.restricted_binomial_link(res%link)
        constrained_domain=positive_poisson.or.restricted_binomial
        if (n < 3 .or. size(x,1) /= n) then
            res%message='Need y(n), x(n,k), n>=3'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite response or predictor'
            return
        end if
        allocate(fixed(n))
        fixed=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) then
                res%message='Need finite offset of length n'
                return
            end if
            fixed=offset
        end if
        if (present(exposure)) then
            if (positive_poisson) then
                res%message='Exposure is supported only with the log link'
                return
            end if
            res%message='Exposure must be finite, positive, and length n'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        if (.not.all(ieee_is_finite(fixed))) then
            res%message='Nonfinite combined offset'
            return
        end if
        if (.not.present(offset).and..not.present(exposure).and.size(x,2)==0) then
            res%message='Need at least one predictor unless offset is supplied'
            return
        end if
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) then
            design=add_constant(x)
            res%inserted_intercept=(size(design,2) > size(x,2))
        end if
        k=size(design,2)
        if (k >= n) then
            res%message='Number of design columns must be less than n'
            return
        end if
        res%message='Invalid frequency/variance weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok)
        if (.not.ok) return
        active=pack([(j,j=1,n)],fw>0.0_dp)
        allocate(nt(n)); nt=1.0_dp
        if (present(trials)) nt=trials
        weight=iw*nt
        if (.not.all(ieee_is_finite(weight))) return
        select case (family)
        case ('binomial')
            if (any(y<0.0_dp).or.any(y>1.0_dp)) then
                res%message='Binomial response proportions must lie in [0,1]'
                return
            end if
            if (k>0.and.(all(y(active)==0.0_dp).or.all(y(active)==1.0_dp))) then
                res%message='All-equal active binary responses have no finite intercept MLE'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp).or.(.not.present(var_weights).and.any(y/=anint(y)))) then
                res%message='Poisson response must be nonnegative; rates require variance weights'
                return
            end if
            if (k>0.and.all(y(active)==0.0_dp)) then
                res%message='All-zero active counts have no finite intercept MLE'
                return
            end if
        case default
            res%message='Unsupported family'
            return
        end select
        maxit=100
        if (constrained_domain) maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        if (maxit < 1 .or. .not. ieee_is_finite(tolerance) .or. tolerance <= 0.0_dp) then
            res%message='max_iter must be positive; tol finite and positive'
            return
        end if
        allocate(beta(k),eta(n),mu(n),w(n),z(n),trial_mu(n))
        beta=0.0_dp
        mean_y=sum(weight*y)/sum(weight)
        ! Start with sample mean for a constant-column design to improve stability.
        scalar=0.0_dp
        if (k>0) then
            if (family == 'binomial') scalar=binomial_forward(mean_y,trim(res%link))
            if (family == 'poisson') then
                select case(res%link)
                case('identity'); scalar=mean_y
                case('sqrt'); scalar=sqrt(mean_y)
                case default; scalar=log(mean_y)
                end select
            end if
        end if
        constant=0
        do j=1,k
            if (design(1,j) == 0.0_dp) cycle
            if (all(design(:,j) == design(1,j))) then
                beta(j)=scalar/design(1,j)
                constant=j
                exit
            end if
        end do
        if (present(start_params)) then
            res%message='Invalid starting coefficients'
            if (size(start_params)/=k.or..not.all(ieee_is_finite(start_params))) return
            beta=start_params
        end if
        eta=fixed+matmul(design,beta)
        if (positive_poisson) then
            ! First try a constant-mean start. For other designs or large offsets,
            ! project a strictly positive starting mean onto the weighted design.
            if (.not.valid_poisson_eta(eta,res%link).and..not.present(start_params).and.k>0) then
                z=0.5_dp*y+0.5_dp*mean_y
                if (res%link=='sqrt') z=sqrt(z)
                aux=wls(z(active)-fixed(active),design(active,:),weight(active))
                res%message='Starting weighted design is singular'
                if (aux%status/=0.or.aux%rank/=k) return
                beta=aux%params
                eta=fixed+matmul(design,beta)
                if (.not.valid_poisson_eta(eta,res%link).and.constant>0.and.all(ieee_is_finite(eta))) then
                    beta(constant)=beta(constant)+max(0.0_dp,0.1_dp*scalar-minval(eta))/design(1,constant)
                    eta=fixed+matmul(design,beta)
                end if
            end if
            res%message='Need feasible positive initial predictor; supply start_params if needed'
            if (.not.valid_poisson_eta(eta,res%link)) return
        else if (restricted_binomial) then
            ! Try a constant-mean predictor, then a weighted projection of
            ! interior response means. A constant column permits recentering
            ! within the feasible interval when its width is sufficient.
            call link_inverse(eta,family,mu,res%link)
            if (.not.valid_binomial_mean(mu).and..not.present(start_params).and.k>0) then
                z=0.5_dp*y+0.5_dp*mean_y
                do j=1,n
                    z(j)=binomial_forward(z(j),trim(res%link))
                end do
                aux=wls(z(active)-fixed(active),design(active,:),weight(active))
                res%message='Starting weighted design is singular'
                if (aux%status/=0.or.aux%rank/=k) return
                beta=aux%params
                eta=fixed+matmul(design,beta)
                call link_inverse(eta,family,mu,res%link)
                if (.not.valid_binomial_mean(mu).and.constant>0.and.all(ieee_is_finite(eta))) then
                    lower_eta=1.0e-10_dp; upper_eta=1.0_dp-1.0e-10_dp
                    if (res%link/='identity') then
                        lower_eta=log(1.0e-10_dp); upper_eta=log1p_safe(-1.0e-10_dp)
                    end if
                    shift_lo=lower_eta-minval(eta); shift_hi=upper_eta-maxval(eta)
                    if (shift_lo<shift_hi) then
                        beta(constant)=beta(constant)+(0.5_dp*shift_lo+0.5_dp*shift_hi)/design(1,constant)
                        eta=fixed+matmul(design,beta)
                    end if
                end if
            end if
            call link_inverse(eta,family,mu,res%link)
            res%message='Need feasible initial binomial probabilities; supply start_params if needed'
            if (.not.valid_binomial_mean(mu)) return
        else if (present(start_params)) then
            res%message='Starting predictor outside numerical range'
            if (.not.all(ieee_is_finite(eta))) return
            if (.not.noncanonical.and.any(abs(eta)>30.0_dp)) return
        end if
        call link_inverse(eta,family,mu,res%link)
        if (noncanonical) then
            if (.not.valid_binomial_mean(mu)) then
                res%message='Initial binomial means outside numerical range'
                return
            end if
        end if
        old_ll=glm_loglike(y,mu,family,iw,nt)
        if (constrained_domain.and..not.ieee_is_finite(old_ll)) then
            res%message='Initial likelihood is not representable'
            return
        end if
        if (k==0) res%converged=.true.
        if (k>0) then
            do it=1,maxit
                call working_data(y,eta,mu,family,w,z,res%link)
                w=w*weight
                if (positive_poisson) then
                    z=y-mu
                    if (res%link=='sqrt') z=z/(2.0_dp*eta)
                    aux=wls(z(active),design(active,:),w(active))
                else if (restricted_binomial) then
                    ! Solve directly for the scoring increment, not the
                    ! updated coefficients, to avoid subtractive cancellation.
                    select case(res%link)
                    case('identity'); z=y-mu
                    case('log'); z=(y-mu)/mu
                    case('logc'); z=-(y-mu)/(1.0_dp-mu)
                    end select
                    aux=wls(z(active),design(active,:),w(active))
                else
                    aux=wls(z(active)-fixed(active),design(active,:),w(active))
                end if
                if (aux%status /= 0 .or. aux%rank /= k) then
                    res%message='IRLS weighted least squares failed or design is rank deficient'
                    return
                end if
                direction=aux%params-beta
                if (positive_poisson) then
                    direction=aux%params
                    ! Convergence must use the undamped step; a domain boundary
                    ! can force a tiny accepted step even far from stationarity.
                    if (maxval(abs(matmul(design(active,:),direction)/eta(active)))<=tolerance) then
                        res%converged=.true.
                        exit
                    end if
                end if
                if (restricted_binomial) then
                    direction=aux%params
                    ! Test the undamped change relative to the distance from
                    ! the closest probability boundary, in predictor space.
                    select case(res%link)
                    case('identity'); z=min(mu,1.0_dp-mu)
                    case('log'); z=min(1.0_dp,(1.0_dp-mu)/mu)
                    case('logc'); z=min(1.0_dp,mu/(1.0_dp-mu))
                    end select
                    if (maxval(abs(matmul(design(active,:),direction)/z(active)))<=tolerance) then
                        res%converged=.true.
                        exit
                    end if
                end if
                accepted=.false.
                alpha=1.0_dp
                do trial=1,35
                    candidate=beta+alpha*direction
                    trial_eta=fixed+matmul(design,candidate)
                    if (positive_poisson) then
                        if (.not.valid_poisson_eta(trial_eta,res%link)) then
                            alpha=0.5_dp*alpha
                            cycle
                        end if
                    else if (family == 'poisson' .and. maxval(trial_eta(active)) > 30.0_dp) then
                        alpha=0.5_dp*alpha
                        cycle
                    end if
                    call link_inverse(trial_eta,family,trial_mu,res%link)
                    if (noncanonical) then
                        if (.not.valid_binomial_mean(trial_mu)) then
                            alpha=0.5_dp*alpha
                            cycle
                        end if
                    end if
                    new_ll=glm_loglike(y,trial_mu,family,iw,nt)
                    if (new_ll >= old_ll-1.0e-12_dp*(1.0_dp+abs(old_ll))) then
                        accepted=.true.
                        exit
                    end if
                    alpha=0.5_dp*alpha
                end do
                if (.not. accepted) then
                    res%message='IRLS line search failed; data may be separated or ill-conditioned'
                    return
                end if
                res%iterations=it
                beta=candidate
                eta=trial_eta
                mu=trial_mu
                old_ll=new_ll
                if (.not.constrained_domain.and. &
                    maxval(abs(alpha*direction)) <= tolerance*(1.0_dp+maxval(abs(beta)))) then
                    res%converged=.true.
                    exit
                end if
            end do
        end if
        if (.not. res%converged) then
            res%message='IRLS did not converge within max_iter'
            return
        end if
        ! The original IRLS uses bounded inverse links. Refuse clipped offset fits,
        ! rather than reporting inference for a different model.
        if (present(offset).or.present(exposure).or.present(freq_weights).or.present(var_weights).or.present(trials)) then
            if (.not.all(ieee_is_finite(eta)).or. &
                (family=='poisson'.and.res%link=='log'.and.any(abs(eta)>30.0_dp)).or. &
                (family=='binomial'.and.res%link=='logit'.and.any(abs(eta)>27.0_dp))) then
                res%converged=.false.
                res%message='Final offset-model predictor exceeds inverse-link numerical range'
                return
            end if
        end if
        call working_data(y,eta,mu,family,w,z,res%link)
        base_var=mu
        if (family=='binomial') base_var=mu*(1.0_dp-mu)
        w=w*weight
        res%params=beta
        allocate(res%cov_params(k,k),res%bse(k),res%zvalues(k),res%pvalues(k))
        if (k>0) then
            aux=wls(z(active)-fixed(active),design(active,:),w(active))
            if (aux%status/=0 .or. aux%rank /= k) then
                res%message='Final IRLS Hessian is singular'
                res%converged=.false.
                return
            end if
            call fisher_information_inverse(design,w,res%cov_params,information_status)
            if (information_status /= linalg_status_success) then
                res%message='Final Fisher information is not positive definite'
                res%converged=.false.
                return
            end if
            do j=1,k
                res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
                if (res%bse(j)<=0.0_dp) then
                    res%message='Nonpositive coefficient covariance diagonal'
                    res%converged=.false.
                    return
                end if
            end do
            res%zvalues=beta/res%bse
            res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        end if
        res%fittedvalues=mu
        res%resid_response=nt*(y-mu)
        res%fitted_variance=base_var/(vw*nt)
        res%llf=glm_loglike(y,mu,family,iw,nt)
        res%df_resid=res%nobs_effective-real(k,dp)
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(k,dp)
        res%pearson_chi2=sum(weight*(y-mu)**2/base_var)
        res%deviance=0.0_dp
        do j=1,n
            if (fw(j)==0.0_dp) cycle
            select case (family)
            case ('binomial')
                if (y(j)>0.0_dp) res%deviance=res%deviance+2.0_dp*weight(j)*y(j)*log(y(j)/mu(j))
                if (y(j)<1.0_dp) res%deviance=res%deviance+ &
                    2.0_dp*weight(j)*(1.0_dp-y(j))*log((1.0_dp-y(j))/(1.0_dp-mu(j)))
            case ('poisson')
                res%deviance=res%deviance+2.0_dp*iw(j)*(mu(j)-y(j))
                if (y(j)>0.0_dp) res%deviance=res%deviance+2.0_dp*iw(j)*y(j)*log(y(j)/mu(j))
            end select
        end do
        res%exog=design
        if (present(offset).or.present(exposure)) res%offset=fixed
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        if (family=='binomial') res%n_trials=nt
        if (constrained_domain) then
            res%message='Nonrepresentable GLM diagnostics or variance'
            if (.not.all(ieee_is_finite([res%llf,res%deviance,res%pearson_chi2,res%aic,res%bic_llf])).or. &
                .not.all(ieee_is_finite(res%fitted_variance))) then
                res%converged=.false.
                return
            end if
        end if
        res%status=0
        res%message='OK'
    end subroutine fit_glm

    subroutine apply_glm_scale(res,fixed_scale,scale_type)
        !! Common dispersion multiplies model covariance, but cancels in
        !! both the score and bread of all sandwich covariance estimators.
        type(glm_results), intent(inout) :: res
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        real(dp), allocatable :: term(:), mu(:)
        real(dp) :: pearson,phi
        logical :: ok
        if (res%status/=0) return
        if (.not.present(fixed_scale).and..not.present(scale_type)) return
        pearson=res%pearson_chi2
        if (res%family=='binomial'.and.present(scale_type)) then
            if (trim(scale_type)=='X2'.or.trim(scale_type)=='x2') then
                ! Upstream estimate_scale uses variance(mu)=mu*(1-mu)
                ! even for grouped responses; pearson_chi2 includes trials.
                mu=res%fittedvalues
                term=(res%resid_response/res%n_trials)**2/(mu*(1.0_dp-mu))
                if (allocated(res%var_weights)) term=term*res%var_weights
                if (allocated(res%freq_weights)) then
                    where(res%freq_weights==0.0_dp) term=0.0_dp
                    term=term*res%freq_weights
                end if
                pearson=sum(term)
            end if
        end if
        call discrete_glm_scale(pearson,res%deviance,res%df_resid,fixed_scale,scale_type,phi,ok)
        res%status=1; res%converged=.false.
        res%message='Use positive finite fixed_scale or scale_type="X2" or "dev" with positive estimated scale'
        if (.not.ok) return
        res%scale=phi
        ! Binomial loglike_obs ignores scale in statsmodels 0.14.6.
        if (res%family=='poisson') res%llf=res%llf/phi
        res%aic=-2.0_dp*res%llf+2.0_dp*real(size(res%params),dp)
        res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(size(res%params),dp)
        res%fitted_variance=phi*res%fitted_variance
        if (res%cov_type=='nonrobust') then
            res%cov_params=phi*res%cov_params
            res%bse=sqrt(phi)*res%bse
            res%zvalues=res%params/res%bse
            res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        end if
        res%status=2; res%message='Dispersion-adjusted GLM diagnostics not representable'
        if (.not.all(ieee_is_finite([res%llf,res%aic,res%bic_llf])).or. &
            .not.all(ieee_is_finite(res%fitted_variance)).or.any(res%fitted_variance<=0.0_dp).or. &
            .not.all(ieee_is_finite(res%cov_params))) return
        if (res%cov_type=='nonrobust') then
            if (any(res%bse<=0.0_dp).or..not.all(ieee_is_finite(res%zvalues))) return
        end if
        res%status=0; res%converged=.true.; res%message='OK'
    end subroutine apply_glm_scale

    subroutine glm_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        !! Noncanonical links use observed information for robust inference.
        !! Transform score rows by the fitted inverse information before summing
        !! their outer products. HC/HAC use sqrt(frequency); cluster sums use
        !! full frequency. Grouped-binomial trial counts are in resid_response.
        type(glm_results), intent(inout) :: res
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(sandwich_covariance_result) :: panel
        logical, intent(in), optional :: use_correction
        character(len=:), allocatable :: ct, kern
        real(dp), allocatable :: score_factor(:), scores(:,:), cv(:,:), cross(:,:), m2(:,:), m12(:,:)
        real(dp), allocatable :: eta(:), mu(:), d1(:), d2(:), v(:), obs(:), bread(:,:), weight(:)
        real(dp) :: w, nan
        integer :: n,k,i,lag,lags,ng,ng2,ng12,information_status
        logical :: corrected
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
        bread=res%cov_params
        score_factor=res%resid_response
        if (res%family=='binomial'.and.res%link/='logit') then
            eta=matmul(res%exog,res%params)
            if (allocated(res%offset)) eta=eta+res%offset
            allocate(mu(n),d1(n),d2(n))
            call binomial_link_values(eta,res%link,mu,d1,d2)
            v=mu*(1.0_dp-mu)
            ! -d(score)/d(eta) = ntrials*d1**2/v - residual*d(d1/v)/d(eta).
            obs=res%n_trials*d1**2/v-res%resid_response*(d2/v-d1**2*(1.0_dp-2.0_dp*mu)/v**2)
            weight=spread(1.0_dp,1,n)
            if (allocated(res%var_weights)) weight=weight*res%var_weights
            if (allocated(res%freq_weights)) weight=weight*res%freq_weights
            obs=obs*weight
            if (.not.all(ieee_is_finite(obs))) return
            call fisher_information_inverse(res%exog,obs,bread,information_status)
            if (information_status/=linalg_status_success) then
                res%message='Observed information is not positive definite'
                return
            end if
            score_factor=score_factor*d1/v
        else if (res%family=='poisson'.and.res%link/='log') then
            mu=res%fittedvalues
            ! For identity: score=(y-mu)/mu and -H=y/mu**2.
            ! For sqrt (positive eta): score=2*(y-mu)/eta and -H=2+2*y/mu.
            v=(res%resid_response+mu)/mu
            if (res%link=='identity') then
                obs=v/mu
                score_factor=score_factor/mu
            else
                obs=2.0_dp*(1.0_dp+v)
                score_factor=2.0_dp*score_factor/sqrt(mu)
            end if
            if (allocated(res%var_weights)) obs=obs*res%var_weights
            if (allocated(res%freq_weights)) obs=obs*res%freq_weights
            if (.not.all(ieee_is_finite(obs))) return
            call fisher_information_inverse(res%exog,obs,bread,information_status)
            if (information_status/=linalg_status_success) then
                res%message='Observed information is not positive definite'
                return
            end if
        end if
        if (allocated(res%var_weights)) score_factor=score_factor*res%var_weights
        if (allocated(res%freq_weights)) then
            if (ct=='cluster') then
                score_factor=score_factor*res%freq_weights
            else
                score_factor=score_factor*sqrt(res%freq_weights)
            end if
            ! Give excluded rows exactly zero score even if an intermediate
            ! product overflowed. The upstream division by sqrt(0) is avoided.
            where(res%freq_weights==0.0_dp) score_factor=0.0_dp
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
    end subroutine glm_robust_covariance

    subroutine fisher_information_inverse(design,w,covariance,status)
        !! Invert SPD X'WX by Cholesky; SVD-based WLS handles IRLS steps.
        !! This avoids computing covariance from squared SVD roundoff errors.
        real(dp), intent(in) :: design(:,:)         !! full rank predictor matrix (n,k)
        real(dp), intent(in) :: w(:)                 !! strictly positive working weights, n
        real(dp), intent(out) :: covariance(:,:)    !! inverse observed information (k,k)
        integer, intent(out) :: status              !! linalg_status_success on success
        real(dp), allocatable :: information(:,:), lower(:,:), unit(:), intermediate(:), solution(:)
        integer :: k, i, j
        k=size(design,2)
        allocate(lower(k,k),unit(k),intermediate(k),solution(k))
        information=matmul(transpose(design),design*spread(w,2,k))
        call cholesky_lower(information,lower,status)
        if (status /= linalg_status_success) return
        covariance=0.0_dp
        do j=1,k
            unit=0.0_dp
            unit(j)=1.0_dp
            call solve_lower(lower,unit,intermediate,status)
            if (status /= linalg_status_success) return
            solution=0.0_dp
            do i=k,1,-1
                solution(i)=intermediate(i)
                if (i<k) solution(i)=solution(i)-dot_product(lower(i+1:k,i),solution(i+1:k))
                solution(i)=solution(i)/lower(i,i)
            end do
            covariance(:,j)=solution
        end do
        covariance=0.5_dp*(covariance+transpose(covariance))
        status=linalg_status_success
    end subroutine fisher_information_inverse

    subroutine working_data(y,eta,mu,family,w,z,link)
        real(dp), intent(in) :: y(:)           !! response values, n
        real(dp), intent(in) :: eta(:)         !! linear predictor, n
        real(dp), intent(in) :: mu(:)          !! inverse-linked means, n
        character(len=*), intent(in) :: family !! binomial or poisson
        real(dp), intent(out) :: w(:)          !! IRLS weights, n
        real(dp), intent(out) :: z(:)          !! working responses, n
        character(len=*), intent(in) :: link
        real(dp) :: m(size(mu)), d1(size(mu)), d2(size(mu))
        if (family=='binomial'.and.link/='logit') then
            call binomial_link_values(eta,link,m,d1,d2)
            w=d1**2/(mu*(1.0_dp-mu))
            z=eta+(y-mu)/d1
            return
        end if
        if (family=='poisson') then
            select case(link)
            case('identity')
                w=1.0_dp/mu; z=y
                return
            case('sqrt')
                w=4.0_dp; z=eta+(y-mu)/(2.0_dp*eta)
                return
            end select
        end if
        if (family == 'binomial') then
            w=mu*(1.0_dp-mu)
        else
            w=mu
        end if
        z=eta+(y-mu)/w
    end subroutine working_data

    subroutine link_inverse(eta,family,mu,link)
        real(dp), intent(in) :: eta(:)         !! predictor, n
        character(len=*), intent(in) :: family !! binomial-logit or poisson-log
        real(dp), intent(out) :: mu(:)         !! inverse linked means, n
        character(len=*), intent(in), optional :: link
        real(dp) :: e, d1(size(eta)), d2(size(eta))
        integer :: i
        if (family=='binomial') then
            if (present(link)) then
                if (link/='logit') then
                    call binomial_link_values(eta,link,mu,d1,d2)
                    return
                end if
            end if
        end if
        if (family == 'poisson') then
            if (present(link)) then
                select case(link)
                case('identity'); mu=eta; return
                case('sqrt'); mu=eta**2; return
                end select
            end if
            mu=exp(max(-30.0_dp,min(30.0_dp,eta)))
        else
            do i=1,size(eta)
                if (eta(i)>=0.0_dp) then
                    mu(i)=1.0_dp/(1.0_dp+exp(-eta(i)))
                else
                    e=exp(eta(i))
                    mu(i)=e/(1.0_dp+e)
                end if
            end do
            mu=max(1.0e-12_dp,min(1.0_dp-1.0e-12_dp,mu))
        end if
    end subroutine link_inverse

    pure logical function valid_poisson_eta(eta,link) result(ok)
        !! Match the existing log-link mean range while requiring the positive
        !! branch of the square-root link. No clipping of the fitted predictor.
        real(dp), intent(in) :: eta(:)
        character(len=*), intent(in) :: link
        real(dp) :: limit
        limit=30.0_dp
        if (link=='sqrt') limit=15.0_dp
        ok=all(ieee_is_finite(eta)).and.all(eta>=exp(-limit)).and.all(eta<=exp(limit))
    end function valid_poisson_eta

    pure logical function valid_binomial_mean(mu) result(ok)
        real(dp), intent(in) :: mu(:)
        ok=all(ieee_is_finite(mu)).and.all(mu>=1.0e-12_dp).and.all(mu<=1.0_dp-1.0e-12_dp)
    end function valid_binomial_mean

    pure logical function restricted_binomial_link(link) result(ok)
        character(len=*), intent(in) :: link
        ok=link=='identity'.or.link=='log'.or.link=='logc'
    end function restricted_binomial_link

    pure real(dp) function binomial_forward(mu,link) result(eta)
        real(dp), intent(in) :: mu
        character(len=*), intent(in) :: link
        select case(link)
        case('probit')
            eta=-normal_isf(mu)
        case('cloglog')
            eta=log(-log1p_safe(-mu))
        case('loglog')
            eta=-log(-log(mu))
        case('cauchit')
            eta=tan(pi*(mu-0.5_dp))
        case('identity')
            eta=mu
        case('log')
            eta=log(mu)
        case('logc')
            eta=log1p_safe(-mu)
        case default
            eta=log(mu/(1.0_dp-mu))
        end select
    end function binomial_forward

    pure elemental subroutine binomial_link_values(eta,link,mu,d1,d2)
        !! Inverse mean link and first two derivatives with respect to eta.
        real(dp), intent(in) :: eta
        character(len=*), intent(in) :: link
        real(dp), intent(out) :: mu,d1,d2
        real(dp) :: t
        select case(link)
        case('probit')
            mu=0.5_dp*erfc(-eta/sqrt(2.0_dp))
            d1=0.0_dp; d2=0.0_dp
            if (abs(eta)<40.0_dp) then
                d1=exp(-0.5_dp*eta**2)/sqrt(2.0_dp*pi)
                d2=-eta*d1
            end if
        case('cloglog','loglog')
            t=eta
            if (link=='loglog') t=-eta
            t=exp(min(7.0_dp,t))
            if (link=='cloglog') then
                mu=-expm1_safe(-t)
                d1=t*exp(-t)
                d2=d1*(1.0_dp-t)
            else
                mu=exp(-t)
                d1=t*mu
                d2=d1*(t-1.0_dp)
            end if
        case('cauchit')
            if (abs(eta)>1.0_dp) then
                mu=atan(1.0_dp/abs(eta))/pi
                if (eta>0.0_dp) mu=1.0_dp-mu
                t=1.0_dp/eta
                d1=t**2/(pi*(1.0_dp+t**2))
                d2=-2.0_dp*t*d1/(1.0_dp+t**2)
            else
                mu=0.5_dp+atan(eta)/pi
                d1=1.0_dp/(pi*(1.0_dp+eta**2))
                d2=-2.0_dp*eta*d1/(1.0_dp+eta**2)
            end if
        case('identity')
            mu=eta; d1=1.0_dp; d2=0.0_dp
        case('log','logc')
            ! Both links require a negative predictor. Reject rather than
            ! evaluating an overflowing exponential or clipping a probability.
            if (.not.ieee_is_finite(eta).or.eta>=0.0_dp) then
                mu=ieee_value(0.0_dp,ieee_quiet_nan)
                d1=mu; d2=mu
            else if (link=='log') then
                mu=exp(eta); d1=mu; d2=mu
            else
                mu=-expm1_safe(eta); d1=-exp(eta); d2=d1
            end if
        case default
            mu=ieee_value(0.0_dp,ieee_quiet_nan)
            d1=mu; d2=mu
        end select
    end subroutine binomial_link_values

    function glm_loglike(y,mu,family,iw,nt) result(ll)
        real(dp), intent(in) :: y(:),mu(:),iw(:),nt(:)
        character(len=*), intent(in) :: family
        real(dp) :: ll, successes, failures, term
        integer :: j
        ll=0.0_dp
        do j=1,size(y)
            if (iw(j)==0.0_dp) cycle
            if (family=='binomial') then
                successes=y(j)*nt(j); failures=(1.0_dp-y(j))*nt(j)
                term=log_gamma(nt(j)+1.0_dp)-log_gamma(successes+1.0_dp)-log_gamma(failures+1.0_dp) &
                    +successes*log(mu(j))+failures*log(1.0_dp-mu(j))
            else
                term=y(j)*log(mu(j))-mu(j)-log_gamma(y(j)+1.0_dp)
            end if
            ll=ll+iw(j)*term
        end do
    end function glm_loglike

    function glm_predict(self,new_exog,offset,exposure) result(yhat)
        !! Mean predictions for new observations, using fitted inverse link.
        class(glm_results), intent(in) :: self    !! fitted GLM
        real(dp), intent(in) :: new_exog(:,:)    !! new regressors, (nnew,k or k-1)
        real(dp), intent(in), optional :: offset(:), exposure(:) !! fixed predictor / log-link exposure
        real(dp), allocatable :: yhat(:)         !! predicted response means, nnew
        real(dp), allocatable :: eta(:)
        integer :: k
        if (self%status /= 0) error stop 'glm_predict: model not successfully fitted'
        k=size(self%params)
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            eta=self%params(1)+matmul(new_exog,self%params(2:))
        else if (size(new_exog,2)==k) then
            eta=matmul(new_exog,self%params)
        else
            error stop 'glm_predict: unexpected number of predictor columns'
        end if
        if (present(offset)) then
            if (size(offset)/=size(eta).or..not.all(ieee_is_finite(offset))) &
                error stop "glm_predict: invalid offset"
            eta=eta+offset
        end if
        if (present(exposure)) then
            if (self%family/='poisson'.or.self%link=='identity'.or.self%link=='sqrt') &
                error stop "glm_predict: exposure requires log link"
            if (size(exposure)/=size(eta)) error stop "glm_predict: invalid exposure size"
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) &
                error stop "glm_predict: invalid exposure"
            eta=eta+log(exposure)
        end if
        if (self%family=='poisson'.and.(self%link=='identity'.or.self%link=='sqrt')) then
            if (.not.valid_poisson_eta(eta,self%link)) error stop 'glm_predict: invalid positive Poisson predictor'
        end if
        allocate(yhat(size(eta)))
        call link_inverse(eta,self%family,yhat,self%link)
        if (self%family=='binomial'.and.restricted_binomial_link(self%link)) then
            if (.not.valid_binomial_mean(yhat)) error stop 'glm_predict: invalid binomial probability'
        end if
    end function glm_predict

end module statsmodels_glm
