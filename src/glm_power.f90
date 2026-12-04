! SPDX-License-Identifier: MIT
! Gaussian, positive-response and compound Poisson generalized linear models.
! Independent Fortran implementation of statsmodels.genmod GLM Gaussian, Gamma,
! InverseGaussian, and Tweedie families, with Pearson, deviance or fixed dispersion. Gamma and
! inverse Gaussian also support the non-logarithmic links in statsmodels.
! Tweedie fitting uses the quasi-score; exact compound-Poisson likelihood
! is evaluated at the fitted parameters using a centered log-domain series.
module statsmodels_glm_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, wls, add_constant
    use statsmodels_binary_margins, only: count_mean_marginal_effects, binary_marginal_effects_results, &
        glm_mean_marginal_effects
    use scifort_linalg, only: symmetric_eigen_jacobi
    use statsmodels_sandwich_covariance, only: clustered_meat, cluster_factor, &
        panel_hac_covariance, sandwich_covariance_result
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
    public :: glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results
    public :: glm_gamma, glm_inverse_gaussian, glm_gaussian, glm_tweedie
    public :: tweedie_loglike_obs, tweedie_loglike
    public :: prepare_power_weights ! Shared with the regularized power GLM module
    public :: discrete_glm_scale ! Shared by the discrete-family ordinary fitters
    public :: power_robust_covariance, refit_options_valid, expand_refit_covariance

    type :: glm_power_results
        real(dp), allocatable :: params(:)          !! Fitted regression coefficients, shape (k)
        real(dp), allocatable :: bse(:)             !! Asymptotic standard errors, shape (k)
        real(dp), allocatable :: zvalues(:)         !! Wald z statistics, shape (k)
        real(dp), allocatable :: pvalues(:)         !! Normal or Student-t two-sided p-values, shape (k)
        real(dp), allocatable :: cov_params(:,:)    !! Selected coefficient covariance, (k,k)
        real(dp), allocatable :: fittedvalues(:)    !! Conditional means, shape (n)
        real(dp), allocatable :: resid_response(:)  !! Observed minus conditional means, shape (n)
        real(dp), allocatable :: fitted_variance(:) !! Scale * mean**var_power / var_weights (n)
        real(dp) :: scale = 0.0_dp                  !! Selected dispersion (Pearson, deviance or supplied constant)
        real(dp) :: pearson_chi2 = 0.0_dp           !! Unscaled Pearson chi-square statistic
        real(dp) :: deviance = 0.0_dp               !! Unscaled total deviance
        real(dp) :: llf = 0.0_dp                    !! Family log likelihood; NaN if unavailable
        real(dp) :: aic = 0.0_dp                    !! -2*llf + 2*k; NaN if unavailable
        real(dp) :: bic_llf = 0.0_dp                !! -2*llf + log(n)*k; NaN if unavailable
        real(dp) :: var_power = 2.0_dp             !! Var(Y) = scale * mu**var_power
        integer :: nobs = 0                        !! Observation count
        real(dp) :: df_resid = 0.0_dp               !! Effective residual degrees of freedom
        logical :: use_t=.false.
        real(dp) :: df_resid_inference=-1.0_dp
        real(dp) :: nobs_effective = 0.0_dp         !! Sum of frequency weights
        integer :: iterations = 0                  !! Accepted IRLS iterations
        integer :: status = 1                      !! Zero on convergence; positive on failure
        logical :: converged = .false.             !! Whether Fisher scoring converged
        logical :: inserted_intercept = .false.    !! Whether a leading intercept was inserted
        character(len=20) :: link = 'log'           !! Mean link (legacy fits use log)
        character(len=20) :: family = ''            !! gaussian, gamma, inverse_gaussian, or tweedie
        character(len=12) :: cov_type = 'nonrobust' !! HC0-HC3, HAC, cluster, or nonrobust
        real(dp) :: scaling_factor=1.0_dp !! Multiplicative robust covariance adjustment
        integer :: n_clusters = 0                  !! Minimum cluster count across dimensions
        integer :: hac_lags = 0                    !! HAC bandwidth when selected
        character(len=180) :: message = 'Not fitted'
        real(dp), allocatable :: exog(:,:), offset(:) !! Training design and combined linear offset
        real(dp), allocatable :: freq_weights(:), var_weights(:) !! Supplied observation weights
        real(dp) :: link_power = 0.0_dp              !! Power-link exponent; zero for log
        logical :: eql = .false.                   !! Requested Tweedie extended quasi-likelihood
    contains
        procedure :: predict => glm_power_predict
        procedure :: variance => glm_power_variance
        procedure :: conf_int => glm_power_conf_int
        procedure, private :: glm_power_t_vector, glm_power_t_matrix
        generic :: t_test => glm_power_t_vector, glm_power_t_matrix
        procedure :: wald_test => glm_power_wald_test
        procedure :: f_test => glm_power_f_test
        procedure :: wald_test_terms => glm_power_wald_test_terms
        procedure :: get_prediction => glm_power_get_prediction
        procedure :: score_test => glm_power_score_test
        procedure :: get_influence => glm_power_get_influence
        procedure :: get_margeff => glm_power_marginal_effects
    end type glm_power_results
contains
    function glm_power_t_vector(self,r,q,use_t,alpha) result(out)
        class(glm_power_results), intent(in) :: self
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

    function glm_power_t_matrix(self,r,q,use_t,alpha) result(out)
        class(glm_power_results), intent(in) :: self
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

    function glm_power_wald_test(self,r,q,use_f) result(out)
        class(glm_power_results), intent(in) :: self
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

    function glm_power_wald_test_terms(self,term_names,skip_single,combine_terms,extra_constraints,use_f) result(out)
        class(glm_power_results), intent(in) :: self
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

    function glm_power_f_test(self,r,q) result(out)
        class(glm_power_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(glm_wald_results) :: out
        out=self%wald_test(r,q,use_f=.true.)
    end function

    function glm_power_conf_int(self,alpha) result(ci)
        class(glm_power_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        ci=glm_coefficient_intervals(self%params,self%bse,self%status,self%use_t,self%df_resid_inference,alpha)
    end function

    function glm_power_get_prediction(self,x,offset,exposure,alpha,which,average,agg_weights,statsmodels_compat) result(out)
        class(glm_power_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:),alpha,agg_weights(:)
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,statsmodels_compat
        type(glm_prediction_results) :: out
        out%message='Prediction inference requires a successful fit with coefficient covariance'
        if (self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        out=glm_prediction_from_fit(self%params,self%cov_params,trim(self%family),trim(self%link), &
            self%inserted_intercept,self%exog,self%offset,x,offset,exposure,alpha,which,average,agg_weights, &
            variance_power=self%var_power,link_power=self%link_power, &
            use_t=self%use_t,df_resid_inference=self%df_resid_inference,df_resid=self%df_resid, &
            statsmodels_compat=statsmodels_compat)
    end function glm_power_get_prediction

    function glm_power_score_test(self,exog_extra,cov_type,observed,hypothesis,statsmodels_compat,scale) result(out)
        !! Test omitted regressors using the stored null fit, without refitting.
        class(glm_power_results), intent(in) :: self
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
        type is(glm_power_results)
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
        out=glm_score_test_from_eta(y,eta,self%exog,exog_extra,trim(self%family),trim(self%link),phi, &
            freq_weights=self%freq_weights,var_weights=self%var_weights, &
            variance_power=self%var_power,link_power=self%link_power, &
            cov_type=ct,observed=observed,statsmodels_compat=statsmodels_compat,hypothesis=hypothesis)
        out%null_fit_status=self%status
        out%null_params=self%params
    end function glm_power_score_test

    function glm_power_get_influence(self,observed) result(out)
        !! One-step influence diagnostics for a successful ordinary fit.
        class(glm_power_results), intent(in) :: self
        logical, intent(in), optional :: observed
        type(glm_influence_results) :: out
        real(dp), allocatable :: y(:)
        out%message='Influence requires a successful ordinary GLM fit with covariance and training data'
        select type(self)
        type is(glm_power_results)
        class default
            return
        end select
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%params).or..not.allocated(self%cov_params).or..not.allocated(self%exog)) return
        if (.not.allocated(self%fittedvalues).or..not.allocated(self%resid_response)) return
        if (size(self%fittedvalues)/=size(self%resid_response)) return
        y=self%fittedvalues+self%resid_response
        out=glm_influence(y,self%exog,self%params,self%family,scale=self%scale,observed=observed, &
            offset=self%offset,cov_params=self%cov_params,link=self%link, &
            freq_weights=self%freq_weights,var_weights=self%var_weights,variance_power=self%var_power, link_power=self%link_power)
    end function glm_power_get_influence

    function glm_power_marginal_effects(self,x,at,method,dummy,count,atexog,alpha,offset,exposure) result(res)
        !! Offsets and exposures are fixed in derivatives and contrasts. Stored
        !! training offsets apply only when neither reference nor evaluation
        !! design nor explicit offset/exposure is supplied.
        class(glm_power_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:), atexog(:,:), alpha, offset(:), exposure(:)
        character(len=*), intent(in), optional :: at,method
        logical, intent(in), optional :: dummy,count
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: design(:,:), fixed(:)
        res%message='Need a successful power-family GLM fit and reference design'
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
        ! An unallocated covariance in a penalized fit is an absent optional
        ! argument. Do not manufacture ordinary Wald inference in that case.
        if (self%family=='gaussian'.and.self%link/='log') then
            res=glm_mean_marginal_effects(self%params,design,self%link,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,fixed,exposure,positive_mean=.false.,signed_inverse=.true.)
        else if (self%link=='log') then
            res=count_mean_marginal_effects(self%params,design,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,fixed,exposure)
        else
            res=glm_mean_marginal_effects(self%params,design,self%link,self%cov_params,self%inserted_intercept, &
                at,method,dummy,count,atexog,alpha,fixed,exposure,positive_mean=.true.,link_power=self%link_power)
        end if
    end function glm_power_marginal_effects

    function glm_gamma_log(y, x, add_intercept, offset, exposure, max_iter, tol, &
            freq_weights, var_weights, cov_type, hac_lags, groups, use_correction, groups2, kernel, &
            fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        real(dp), intent(in) :: y(:)                     !! Strictly positive outcomes (n)
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        logical, intent(in), optional :: add_intercept  !! Prepend a constant if needed, default false
        real(dp), intent(in), optional :: offset(:)     !! Additive linear-predictor offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposures multiplying the mean (n)
        integer, intent(in), optional :: max_iter       !! Maximum Fisher scoring iterations, default 200
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        real(dp), intent(in), optional :: tol           !! Relative parameter convergence tolerance, default 1e-10
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res                  !! Model fit, inference, diagnostics
        call fit_power_glm(y,x,2.0_dp,'gamma',res,add_intercept,offset,exposure,max_iter,tol, &
            freq_weights=freq_weights,var_weights=var_weights,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_gamma_log

    function glm_inverse_gaussian_log(y, x, add_intercept, offset, exposure, max_iter, tol, &
            freq_weights, var_weights, cov_type, hac_lags, groups, use_correction, groups2, kernel, &
            fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        real(dp), intent(in) :: y(:)                     !! Strictly positive outcomes (n)
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        logical, intent(in), optional :: add_intercept  !! Prepend constant if absent, default false
        real(dp), intent(in), optional :: offset(:)     !! Offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Exposures (n), positive
        integer, intent(in), optional :: max_iter       !! Iteration limit, default 200
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        real(dp), intent(in), optional :: tol           !! Relative convergence tolerance, default 1e-10
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res                  !! Fitted GLM
        call fit_power_glm(y,x,3.0_dp,'inverse_gaussian',res,add_intercept,offset,exposure,max_iter,tol, &
            freq_weights=freq_weights,var_weights=var_weights,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_inverse_gaussian_log

    function glm_tweedie_log(y, x, var_power, add_intercept, offset, exposure, max_iter, tol, &
            freq_weights, var_weights, cov_type, hac_lags, groups, use_correction, groups2, kernel, eql, fixed_scale, &
            scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        real(dp), intent(in) :: y(:)                     !! Nonnegative outcomes (n), zeros permitted
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        real(dp), intent(in) :: var_power               !! Variance power in [0,4]
        logical, intent(in), optional :: add_intercept  !! Prepend a constant when absent
        real(dp), intent(in), optional :: offset(:)     !! Additive linear predictor (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure multipliers (n)
        integer, intent(in), optional :: max_iter       !! Maximum iterations, default 200
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        real(dp), intent(in), optional :: tol           !! Relative tolerance, default 1e-10
        logical, intent(in), optional :: eql
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res                  !! Estimated quasi-GLM
        call fit_power_glm(y,x,var_power,'tweedie',res,add_intercept,offset,exposure,max_iter,tol, &
            freq_weights=freq_weights,var_weights=var_weights,eql=eql,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_tweedie_log

    function glm_gamma(y,x,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights, var_weights, cov_type, hac_lags, groups, use_correction, groups2, kernel, &
            fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Gamma GLM. Default link is inverse, as in Python statsmodels.
        real(dp), intent(in) :: y(:), x(:,:)
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:), exposure(:), tol, start_params(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res
        character(len=:), allocatable :: lk
        lk='inverse'
        if (present(link)) lk=trim(link)
        call fit_link_glm(y,x,2.0_dp,'gamma',lk,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
                freq_weights,var_weights,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_gamma

    function glm_inverse_gaussian(y,x,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights, var_weights, cov_type, hac_lags, groups, use_correction, groups2, kernel, &
            fixed_scale, scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Inverse Gaussian GLM. Default link is inverse_squared.
        real(dp), intent(in) :: y(:), x(:,:)
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:), exposure(:), tol, start_params(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res
        character(len=:), allocatable :: lk
        lk='inverse_squared'
        if (present(link)) lk=trim(link)
        call fit_link_glm(y,x,3.0_dp,'inverse_gaussian',lk,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
                freq_weights,var_weights,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_inverse_gaussian

    function glm_tweedie(y,x,var_power,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights,var_weights,cov_type,hac_lags,groups,use_correction,groups2,kernel,link_power, &
            eql,fixed_scale,scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Tweedie positive-mean GLM, variance power in [0,4].
        !! The power link g(mu)=mu**link_power is restricted to positive eta.
        !! Log link is the default; its exposure convention is unchanged.
        real(dp), intent(in) :: y(:),x(:,:),var_power
        character(len=*), intent(in), optional :: link,cov_type,kernel
        logical, intent(in), optional :: add_intercept,use_correction,use_t,df_correction
        real(dp), intent(in), optional :: offset(:),exposure(:),tol,start_params(:),freq_weights(:),var_weights(:)
        real(dp), intent(in), optional :: link_power
        integer, intent(in), optional :: max_iter,hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: eql
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res
        character(len=:), allocatable :: lk
        real(dp) :: a
        lk='log'
        if (present(link)) lk=trim(link)
        a=1.0_dp
        if (present(link_power)) a=link_power
        if (present(link_power).and.lk/='power') then
            res%message='link_power requires link="power"'; return
        end if
        select case(lk)
        case('log','identity','inverse','inverse_power','inverse_squared','sqrt','power')
        case default
            res%message='Unsupported Tweedie link'; return
        end select
        call fit_link_glm(y,x,var_power,'tweedie',lk,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights,var_weights,link_power=a,eql=eql,fixed_scale=fixed_scale,scale_type=scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_tweedie




    function glm_gaussian(y,x,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights,var_weights,cov_type,hac_lags,groups,use_correction,groups2,kernel,fixed_scale,scale_type, &
            use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! Gaussian GLM with identity (default), log or inverse link.
        !! Frequency weights count observations; variance weights are precision.
        real(dp), intent(in) :: y(:), x(:,:)
        character(len=*), intent(in), optional :: link,cov_type,kernel
        logical, intent(in), optional :: add_intercept,use_correction,use_t,df_correction
        real(dp), intent(in), optional :: offset(:),exposure(:),tol,start_params(:),freq_weights(:),var_weights(:)
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: max_iter,hac_lags,groups(:),groups2(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: res
        call fit_gaussian_glm(y,x,res,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights,var_weights,fixed_scale,scale_type)
        call power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,time,hac_correction,scaling_factor)
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
    end function glm_gaussian

    subroutine fit_gaussian_glm(y,x,res,link,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights,var_weights,fixed_scale,scale_type)
        real(dp), intent(in) :: y(:),x(:,:)
        type(glm_power_results), intent(out) :: res
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:),exposure(:),tol,start_params(:),freq_weights(:),var_weights(:)
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        integer, intent(in), optional :: max_iter
        type(regression_results) :: aux
        real(dp), allocatable :: design(:,:),xs(:,:),cols(:),fac(:),extra(:),off(:),yn(:),fw(:),vw(:),iw(:)
        real(dp), allocatable :: beta(:),trial(:),eta(:),trial_eta(:),mu(:),trial_mu(:),der(:),trial_der(:)
        real(dp), allocatable :: z(:),w(:),step(:),init(:)
        real(dp) :: s,eta_scale,log_s,avg,target,d0,d1,t,tolerance,phi,phi_ll,relstep,sgn
        integer :: n,k,j,constant,iter,ls,maxit
        logical :: ok,accepted,dev_scale_requested
        n=size(y); res%nobs=n; res%family='gaussian'; res%var_power=0.0_dp
        res%link='identity'
        if (present(link)) then
            select case(trim(link))
            case('identity','ident'); res%link='identity'
            case('log'); res%link='log'
            case('inverse','inverse_power','inv'); res%link='inverse'
            case default
                res%message='Gaussian link must be identity, log or inverse'; return
            end select
        end if
        res%message='Need finite Gaussian responses and a finite design with n>k>=0'
        if (n<1.or.size(x,1)/=n.or.n<=size(x,2)) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2); res%inserted_intercept=k>size(x,2)
        if (n<=k) return
        res%message='Invalid frequency/variance weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok)
        if (.not.ok) return
        maxit=200; tolerance=1.0e-10_dp
        if (present(max_iter)) maxit=max_iter
        if (present(tol)) tolerance=tol
        res%message='max_iter and tol must be positive; fixed_scale must be positive and finite'
        if (maxit<=0.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        if (.not.valid_scale_options(res,fixed_scale,scale_type,dev_scale_requested)) return
        allocate(extra(n)); extra=0.0_dp
        if (present(offset)) then
            res%message='Need a finite offset of length n'
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            extra=offset
        end if
        if (present(exposure)) then
            res%message='Exposure requires a log link and positive finite values of length n'
            if (res%link/='log'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        s=maxval(abs(y)); if (s==0.0_dp) s=1.0_dp
        log_s=log(s)
        res%message='Response, design or offset outside supported numerical range'
        if (abs(log_s)>120.0_dp) return
        cols=maxval(abs(design),dim=1)
        if (any(cols<=0.0_dp)) return
        if (maxval(abs(log(cols)))>100.0_dp) return
        yn=y/s; xs=design/spread(cols,1,n)
        eta_scale=1.0_dp
        if (res%link=='identity') eta_scale=s
        if (res%link=='inverse') eta_scale=1.0_dp/s
        fac=eta_scale/cols; off=extra/eta_scale
        if (.not.all(ieee_is_finite(off)).or.maxval(abs(off))>exp(80.0_dp)) return
        ! Verify full rank separately, also for user-supplied starting values.
        res%message='Need full-rank design and a feasible initial predictor'
        if (k==0) then
            if (present(start_params)) then
                if (size(start_params)/=0) return
            end if
            allocate(beta(0),aux%normalized_cov_params(0,0))
        else
            aux=power_wls(yn,xs,iw)
            if (aux%status/=0.or.aux%rank/=k) return
            if (present(start_params)) then
                if (size(start_params)/=k.or..not.all(ieee_is_finite(start_params))) return
                beta=start_params/fac
            else
                avg=sum(iw*yn)/sum(iw)
                select case(res%link)
                case('identity'); init=yn
                case('log')
                    ! Gaussian data need not be positive even when the mean is.
                    init=log(max(0.5_dp*(yn+max(avg,0.05_dp)),0.01_dp))+log_s
                case('inverse')
                    ! Choose a same-sign branch automatically. A supplied start
                    ! can instead specify different signs in different rows.
                    sgn=sign(1.0_dp,avg)
                    init=sgn/max(0.5_dp*(sgn*yn+max(abs(avg),0.05_dp)),0.05_dp)
                end select
                aux=power_wls(init-off,xs,iw)
                if (aux%status/=0.or.aux%rank/=k) return
                beta=aux%params
            end if
        end if
        eta=matmul(xs,beta)+off
        if (k>0.and.res%link=='inverse'.and..not.present(start_params)) then
            if (any(sgn*eta<=0.0_dp)) then
                constant=0
                do j=1,k
                    if (all(xs(:,j)==xs(1,j)).and.xs(1,j)/=0.0_dp) then
                        constant=j; exit
                    end if
                end do
                if (constant==0.or..not.all(ieee_is_finite(eta))) return
                target=0.1_dp*max(1.0_dp,maxval(abs(eta)))
                beta(constant)=beta(constant)+sgn*(target-minval(sgn*eta))/xs(1,constant)
                eta=matmul(xs,beta)+off
            end if
        end if
        call gaussian_mean(eta,res%link,log_s,mu,der,ok)
        if (.not.ok) return
        d0=sum(iw*(yn-mu)**2)
        if (.not.ieee_is_finite(d0)) return
        if (k==0) res%converged=.true.
        do iter=1,merge(maxit,0,k>0)
            w=iw*der**2; z=(yn-mu)/der
            aux=power_wls(z,xs,w)
            if (aux%status/=0.or.aux%rank/=k) then
                res%status=2; res%message='Gaussian IRLS weighted design is singular'; return
            end if
            step=aux%params
            relstep=maxval(abs(matmul(xs,step)))/max(1.0_dp,maxval(abs(eta)))
            if (res%link=='log') relstep=maxval(abs(matmul(xs,step)))
            if (res%link=='inverse') relstep=maxval(abs(matmul(xs,step)/eta))
            if (relstep<=tolerance) then
                res%converged=.true.; exit
            end if
            t=1.0_dp; accepted=.false.
            do ls=1,60
                trial=beta+t*step
                trial_eta=matmul(xs,trial)+off
                call gaussian_mean(trial_eta,res%link,log_s,trial_mu,trial_der,ok)
                if (res%link=='inverse') then
                    ! Do not cross any inverse-link singularity during fitting.
                    if (any((trial_eta>0.0_dp).neqv.(eta>0.0_dp))) ok=.false.
                end if
                if (ok) then
                    d1=sum(iw*(yn-trial_mu)**2)
                    if (ieee_is_finite(d1)) then
                        if (d1<=d0+64.0_dp*epsilon(1.0_dp)*max(d0,sum(iw*(yn**2+mu**2)))) then
                            accepted=.true.; exit
                        end if
                    end if
                end if
                t=t*0.5_dp
            end do
            if (.not.accepted) then
                res%status=2; res%message='Gaussian IRLS line search failed'; return
            end if
            beta=trial; eta=trial_eta; mu=trial_mu; der=trial_der; d0=d1; res%iterations=iter
        end do
        if (.not.res%converged) then
            res%status=2; res%message='Gaussian IRLS reached max_iter without convergence'; return
        end if
        res%status=3; res%message='Invalid or nonrepresentable Gaussian dispersion/inference'
        res%df_resid=res%nobs_effective-real(k,dp)
        ! For Gaussian, unscaled deviance equals Pearson chi-square.
        phi=d0/res%df_resid
        if (present(fixed_scale)) phi=(fixed_scale/s)/s
        if (.not.ieee_is_finite(phi).or.phi<=0.0_dp) return
        res%scale=phi*s*s; res%deviance=d0*s*s; res%pearson_chi2=res%deviance
        res%params=beta*fac
        res%cov_params=phi*aux%normalized_cov_params*spread(fac,1,k)*spread(fac,2,k)
        if (.not.all(ieee_is_finite(res%params)).or..not.all(ieee_is_finite(res%cov_params))) return
        if (any([(res%cov_params(j,j)<=0.0_dp,j=1,k)])) return
        res%bse=sqrt([(res%cov_params(j,j),j=1,k)])
        res%zvalues=res%params/res%bse; res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        res%exog=design; res%offset=extra
        res%fittedvalues=s*mu; res%resid_response=y-res%fittedvalues
        res%fitted_variance=res%scale/vw
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        ! statsmodels profiles out scale for the identity-link llf, even
        ! when a fixed scale was supplied for covariance estimation.
        phi_ll=phi
        if (res%link=='identity') phi_ll=d0/res%nobs_effective
        if (phi_ll<=0.0_dp) return
        res%llf=-0.5_dp*(d0/phi_ll+sum(fw*(log(2.0_dp*pi)+log(phi_ll)+2.0_dp*log_s-log(vw))))
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(k,dp)
        if (.not.all(ieee_is_finite(res%fittedvalues)).or..not.all(ieee_is_finite(res%fitted_variance))) return
        if (.not.all(ieee_is_finite([res%scale,res%llf,res%deviance,res%pearson_chi2]))) return
        res%status=0; res%message='OK'
    end subroutine fit_gaussian_glm

    subroutine gaussian_mean(eta,link,log_s,mu,der,ok)
        real(dp), intent(in) :: eta(:),log_s
        character(len=*), intent(in) :: link
        real(dp), allocatable, intent(out) :: mu(:),der(:)
        logical, intent(out) :: ok
        ok=.false.
        if (.not.all(ieee_is_finite(eta))) return
        select case(link)
        case('identity')
            mu=eta; allocate(der(size(eta))); der=1.0_dp
        case('log')
            if (any(abs(eta-log_s)>40.0_dp)) return
            mu=exp(eta-log_s); der=mu
        case('inverse')
            if (any(abs(eta)<exp(-40.0_dp)).or.any(abs(eta)>exp(40.0_dp))) return
            mu=1.0_dp/eta; der=-mu**2
        case default
            return
        end select
        ok=all(ieee_is_finite(mu)).and.all(ieee_is_finite(der))
    end subroutine gaussian_mean

    subroutine power_robust_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
            time,hac_correction,scaling_factor)
        !! Score-based sandwich with observed (not Fisher) information, as in
        !! statsmodels.stats.sandwich_covariance for GLMResults. Work in scaled
        !! response and design units; the dispersion cancels from the sandwich.
        type(glm_power_results), intent(inout) :: res
        character(len=*), intent(in), optional :: cov_type, kernel
        integer, intent(in), optional :: hac_lags, groups(:), groups2(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(sandwich_covariance_result) :: panel
        logical, intent(in), optional :: use_correction
        character(len=:), allocatable :: ct, kern
        real(dp), allocatable :: x(:,:), cols(:), mu(:), r(:), fw(:), vw(:), q(:), info(:), sc(:), &
            bread(:,:), meat(:,:), cross(:,:), eig(:), vec(:,:), scores(:,:), cv(:,:), fac(:), m2(:,:), m12(:,:)
        real(dp) :: a,s,g,scale_h,w,correction,nan
        integer :: n,k,i,lags,lag,ng,ng2,ng12,istat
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
        if (k==0) then
            res%converged=.false.; res%message='Robust covariance requires at least one free coefficient'; return
        end if
        corrected=ct=='cluster'
        if (present(use_correction)) corrected=use_correction
        lags=0; kern='bartlett'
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
        res%message='Observed information is singular or covariance is not representable'
        cols=maxval(abs(res%exog),dim=1)
        if (any(cols<=0.0_dp)) return
        x=res%exog/spread(cols,1,n)
        allocate(fw(n),vw(n)); fw=1.0_dp; vw=1.0_dp
        if (allocated(res%freq_weights)) fw=res%freq_weights
        if (allocated(res%var_weights)) vw=res%var_weights
        select case(res%link)
        case('log'); a=0.0_dp; g=1.0_dp
        case('identity'); a=1.0_dp; g=a
        case('inverse'); a=-1.0_dp; g=a
        case('inverse_squared'); a=-2.0_dp; g=a
        case('sqrt'); a=0.5_dp; g=a
        case('power'); a=res%link_power; g=a
        case default; return
        end select
        if (res%family=='gaussian') then
            s=max(maxval(abs(res%fittedvalues)),maxval(abs(res%resid_response)))
            if (s<=0.0_dp) return
            mu=res%fittedvalues/s; r=res%resid_response/s
            ! First and second inverse-link derivatives in normalized units.
            select case(res%link)
            case('identity'); allocate(q(n),info(n)); q=1.0_dp; info=0.0_dp
            case('log'); q=mu; info=mu
            case('inverse'); q=-mu**2; info=2.0_dp*mu**3
            case default; return
            end select
            info=fw*vw*(q*q-r*info)
            sc=vw*r*q
        else
            s=maxval(res%fittedvalues)
            mu=res%fittedvalues/s; r=res%resid_response/res%fittedvalues
            ! q is inverse derivative divided by mu in normalized units.
            q=mu**(-a)/g
            info=fw*vw*mu**(2.0_dp-res%var_power)*q*q
            sc=vw*r*mu**(2.0_dp-res%var_power)*q
            info=info*(1.0_dp+(res%var_power+a-1.0_dp)*r)
        end if
        ! HC/HAC use sqrt(frequency); cluster sums use full frequency.
        if (ct=='cluster') then
            sc=sc*fw
        else
            sc=sc*sqrt(fw)
        end if
        if (.not.all(ieee_is_finite(info)).or..not.all(ieee_is_finite(sc))) return
        scale_h=maxval(abs(info))
        if (scale_h<=0.0_dp) return
        info=info/scale_h; sc=sc/scale_h
        bread=matmul(transpose(x),x*spread(info,2,k))
        bread=0.5_dp*(bread+transpose(bread))
        allocate(eig(k),vec(k,k))
        call symmetric_eigen_jacobi(bread,eig,vec,istat)
        if (istat/=0.or..not.all(ieee_is_finite(eig))) return
        if (minval(abs(eig))<=epsilon(1.0_dp)*real(k,dp)*maxval(abs(eig))) return
        ! Permit nonsingular indefinite observed information (unlike Cholesky).
        bread=matmul(vec/spread(eig,1,k),transpose(vec))
        scores=x*spread(sc,2,k)
        correction=1.0_dp; ng=0
        select case(ct)
        case('hac-panel','hac-groupsum')
            panel=panel_hac_covariance(scores,bread,ct,hac_lags,groups,time,kernel,hac_correction,use_correction)
            res%message=panel%message
            if (panel%status/=0) return
            cv=panel%cov; ng=panel%n_clusters
        case('cluster')
            call clustered_meat(scores,groups,meat,ng)
            res%message='At least two distinct clusters per dimension are required'
            if (ng<2) return
            if (corrected) meat=meat*cluster_factor(n,k,ng)
            if (present(groups2)) then
                call clustered_meat(scores,groups2,m2,ng2)
                if (ng2<2) return
                call clustered_meat(scores,groups,m12,ng12,groups2)
                if (corrected) then
                    m2=m2*cluster_factor(n,k,ng2)
                    m12=m12*cluster_factor(n,k,ng12)
                end if
                meat=meat+m2-m12
                ng=min(ng,ng2)
            end if
        case default
            meat=matmul(transpose(scores),scores)
            if (ct=='HAC') then
                do lag=1,lags
                    w=1.0_dp
                    if (kern=='bartlett') w=1.0_dp-real(lag,dp)/real(lags+1,dp)
                    cross=matmul(transpose(scores(lag+1:n,:)),scores(:n-lag,:))
                    meat=meat+w*(cross+transpose(cross))
                end do
                if (corrected) correction=real(n,dp)/real(n-k,dp)
            end if
            ! GLMResults in statsmodels 0.14.6 uses the same score-based
            ! uncorrected White estimator for HC0, HC1, HC2 and HC3.
        end select
        res%message='Robust covariance is not representable'
        if (ct/='hac-panel'.and.ct/='hac-groupsum') cv=correction*matmul(bread,matmul(meat,bread))
        fac=s**a/cols
        cv=0.5_dp*(cv+transpose(cv))*spread(fac,1,k)*spread(fac,2,k)
        if (present(scaling_factor)) cv=cv*scaling_factor
        if (.not.all(ieee_is_finite(cv))) return
        res%scaling_factor=1.0_dp
        if (present(scaling_factor)) res%scaling_factor=scaling_factor
        res%cov_params=cv
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        do i=1,k
            ! A two-way estimate (or uniform HAC) can be indefinite. Keep
            ! its covariance, but mark undefined inference with NaN.
            res%bse(i)=nan; res%zvalues(i)=nan; res%pvalues(i)=nan
            if (cv(i,i)<0.0_dp) cycle
            res%bse(i)=sqrt(cv(i,i))
            if (res%bse(i)>0.0_dp) then
                res%zvalues(i)=res%params(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
            end if
        end do
        res%cov_type=ct; res%n_clusters=ng; res%hac_lags=lags
        res%status=0; res%message='OK'
    end subroutine power_robust_covariance

    subroutine prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,n_eff,ok,allow_underdetermined)
        integer, intent(in) :: n,k
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        real(dp), allocatable, intent(out) :: fw(:),vw(:),iw(:)
        real(dp), intent(out) :: n_eff
        logical, intent(out) :: ok
        logical, intent(in), optional :: allow_underdetermined
        logical :: require_df
        require_df=.true.
        if (present(allow_underdetermined)) require_df=.not.allow_underdetermined
        ok=.false.; n_eff=0.0_dp
        allocate(fw(n),vw(n)); fw=1.0_dp; vw=1.0_dp
        if (present(freq_weights)) then
            if (size(freq_weights)/=n) return
            fw=freq_weights
        end if
        if (present(var_weights)) then
            if (size(var_weights)/=n) return
            vw=var_weights
        end if
        if (.not.all(ieee_is_finite(fw)).or..not.all(ieee_is_finite(vw))) return
        if (any(fw<0.0_dp).or.any(vw<=0.0_dp)) return
        if (count(fw>0.0_dp)==0) return
        if (require_df.and.count(fw>0.0_dp)<=k) return
        ! Conservative numerical bounds on weights, before multiplying them.
        if (any(fw>exp(80.0_dp)).or.any(vw>exp(80.0_dp)).or.any(vw<exp(-80.0_dp))) return
        if (any(fw>0.0_dp.and.fw<exp(-80.0_dp))) return
        n_eff=sum(fw)
        if (.not.ieee_is_finite(n_eff).or.n_eff<=0.0_dp) return
        if (require_df.and.n_eff<=real(k,dp)) return
        iw=fw*vw
        if (.not.all(ieee_is_finite(iw))) return
        ok=.true.
    end subroutine prepare_power_weights

    function power_wls(y,x,w) result(fit)
        real(dp), intent(in) :: y(:),x(:,:),w(:)
        type(regression_results) :: fit
        integer, allocatable :: idx(:)
        integer :: i
        if (all(w>0.0_dp)) then
            fit=wls(y,x,w)
        else
            idx=pack([(i,i=1,size(w))],w>0.0_dp)
            fit=wls(y(idx),x(idx,:),w(idx))
        end if
    end function power_wls

    logical function refit_options_valid(refit,refit_scale,refit_scale_type,cov_type,hac_lags, &
            groups,use_correction,groups2,kernel,legacy_scale,use_t,df_correction,time,hac_correction,scaling_factor) result(ok)
        logical, intent(in), optional :: refit,use_correction,legacy_scale,use_t,df_correction
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        logical :: requested,allow_scale
        ok=.false.
        allow_scale=.false.
        if (present(legacy_scale)) allow_scale=legacy_scale
        requested=present(use_t).or.present(df_correction).or.present(refit_scale_type).or. &
            present(time).or.present(hac_correction).or.present(scaling_factor).or. &
            present(cov_type).or.present(hac_lags).or. &
            present(groups).or.present(use_correction).or.present(groups2).or.present(kernel).or. &
            (present(refit_scale).and..not.allow_scale)
        if (requested) then
            if (.not.present(refit)) return
            if (.not.refit) return
        end if
        if (present(refit_scale)) then
            if (present(refit_scale_type)) return
            if (.not.ieee_is_finite(refit_scale).or.refit_scale<=0.0_dp) return
        end if
        if (present(refit_scale_type)) then
            select case(trim(refit_scale_type))
            case('X2','x2','dev','Dev','DEV')
            case default; return
            end select
        end if
        if (present(scaling_factor)) then
            if (.not.ieee_is_finite(scaling_factor).or.scaling_factor<=0.0_dp) return
            if (.not.present(cov_type)) return
            if (trim(cov_type)=='nonrobust') return
        end if
        if (present(cov_type)) then
            if (trim(cov_type)/='hac-panel'.and.trim(cov_type)/='hac-groupsum') then
                if (present(time).or.present(hac_correction)) return
            end if
            select case(trim(cov_type))
            case('nonrobust','HC0','HC1','HC2','HC3','hc0','hc1','hc2','hc3')
                if (present(hac_lags).or.present(groups).or.present(groups2).or.present(kernel)) return
            case('HAC','hac')
                if (.not.present(hac_lags).or.present(groups).or.present(groups2)) return
            case('cluster')
                if (.not.present(groups).or.present(hac_lags).or.present(kernel)) return
            case('hac-panel')
                if (.not.present(hac_lags).or.present(groups2)) return
                if (.not.present(groups).and..not.present(time)) return
            case('hac-groupsum')
                if (.not.present(hac_lags).or.present(groups2).or..not.present(time)) return
            case default; return
            end select
        else
            if (present(hac_lags).or.present(groups).or.present(groups2).or. &
                present(kernel).or.present(use_correction).or.present(time).or.present(hac_correction)) return
        end if
        ok=.true.
    end function refit_options_valid

    subroutine expand_refit_covariance(selected,small,cov,bse,zvalues,pvalues,params)
        !! Conditional inference in original coordinates. Excluded parameters
        !! are fixed at zero and have undefined Wald tests.
        integer, intent(in) :: selected(:)
        real(dp), intent(in) :: small(:,:),params(:)
        real(dp), intent(out) :: cov(:,:),bse(:),zvalues(:),pvalues(:)
        real(dp) :: nan
        integer :: i,j
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        cov=0.0_dp; bse=0.0_dp; zvalues=nan; pvalues=nan
        cov(selected,selected)=small
        do j=1,size(selected)
            i=selected(j)
            bse(i)=nan
            if (small(j,j)<0.0_dp) cycle
            bse(i)=sqrt(small(j,j))
            if (bse(i)>0.0_dp) then
                zvalues(i)=params(i)/bse(i)
                pvalues(i)=erfc(abs(zvalues(i))/sqrt(2.0_dp))
            end if
        end do
    end subroutine expand_refit_covariance

    subroutine discrete_glm_scale(pearson,deviance,df,fixed_scale,scale_type,phi,ok)
        !! Upstream ordinary discrete GLMs default to scale one.  The caller
        !! supplies the appropriate Pearson numerator (without trial counts
        !! for grouped-binomial X2 scale in statsmodels 0.14.6).
        real(dp), intent(in) :: pearson,deviance,df
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        real(dp), intent(out) :: phi
        logical, intent(out) :: ok
        phi=1.0_dp; ok=.false.
        if (present(fixed_scale)) then
            if (present(scale_type)) return
            phi=fixed_scale
        else if (present(scale_type)) then
            if (.not.ieee_is_finite(df).or.df<=0.0_dp) return
            select case(trim(scale_type))
            case('X2','x2'); phi=pearson/df
            case('dev','Dev','DEV'); phi=deviance/df
            case default; return
            end select
        end if
        ok=ieee_is_finite(phi).and.phi>0.0_dp
    end subroutine discrete_glm_scale

    logical function valid_scale_options(res,fixed_scale,scale_type,dev_scale_requested) result(ok)
        type(glm_power_results), intent(inout) :: res
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        logical, intent(out) :: dev_scale_requested
        ok=.false.; dev_scale_requested=.false.
        if (present(scale_type)) then
            res%message='Use scale_type="X2" or "dev", or fixed_scale (not both)'
            if (present(fixed_scale)) return
            select case(trim(scale_type))
            case('X2','x2')
            case('dev','DEV','Dev')
                dev_scale_requested=.true.
            case default
                return
            end select
        end if
        if (present(fixed_scale)) then
            res%message='Fixed scale must be positive and finite'
            if (.not.ieee_is_finite(fixed_scale).or.fixed_scale<=0.0_dp) return
        end if
        ok=.true.
    end function valid_scale_options

    logical function valid_tweedie_options(res,eql,fixed_scale,scale_type,dev_scale_requested) result(ok)
        type(glm_power_results), intent(inout) :: res
        logical, intent(in), optional :: eql
        real(dp), intent(in), optional :: fixed_scale
        character(len=*), intent(in), optional :: scale_type
        logical, intent(out) :: dev_scale_requested
        ok=.false.
        if (.not.valid_scale_options(res,fixed_scale,scale_type,dev_scale_requested)) return
        if (present(eql)) res%eql=eql
        if (res%eql.and.(res%var_power<1.0_dp.or.res%var_power>2.0_dp)) then
            res%message='EQL requires Tweedie variance power in [1,2]'; return
        end if
        ok=.true.
    end function valid_tweedie_options

    subroutine fit_link_glm(y,x,p,family,link,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights, var_weights, link_power,eql,fixed_scale,scale_type)
        !! Positive power-link fits, in normalized response and design units.
        !! g(mu)=mu**a. With s=max(y), normalized eta=g(mu/s)=eta/s**a.
        !! Fit by Fisher scoring on the positive-eta domain, backtracking on
        !! actual deviance. Never declare convergence merely because a boundary
        !! forced a tiny accepted step.
        real(dp), intent(in) :: y(:), x(:,:), p
        character(len=*), intent(in) :: family, link
        type(glm_power_results), intent(out) :: res
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:), exposure(:), tol, start_params(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        real(dp), intent(in), optional :: link_power,fixed_scale
        logical, intent(in), optional :: eql
        character(len=*), intent(in), optional :: scale_type
        type(regression_results) :: aux
        real(dp), allocatable :: design(:,:), xs(:,:), yn(:), extra(:), off(:), cols(:), fac(:)
        real(dp), allocatable :: beta(:), trial(:), eta(:), trial_eta(:), mu(:), trial_mu(:), w(:), z(:), step(:)
        real(dp), allocatable :: fw(:),vw(:),iw(:)
        real(dp) :: a, s, eta_scale, phi, dev_scale, d0, d1, t, tolerance, target, relstep
        integer :: n,k,j,iter,ls,maxit,constant
        logical :: ok, accepted, dev_scale_requested

        res%nobs=size(y); res%family=family; res%var_power=p; res%link=link
        dev_scale_requested=.false.
        if (family=='tweedie') then
            res%message='Tweedie variance power must be in [0,4]'
            if (.not.ieee_is_finite(p)) return
            if (p<0.0_dp.or.p>4.0_dp) return
            if (.not.valid_tweedie_options(res,eql,fixed_scale,scale_type,dev_scale_requested)) return
        else
            if (.not.valid_scale_options(res,fixed_scale,scale_type,dev_scale_requested)) return
        end if
        select case(link)
        case('log')
            call fit_power_glm(y,x,p,family,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
                freq_weights,var_weights,eql,fixed_scale,scale_type)
            return
        case('identity')
            a=1.0_dp
        case('inverse','inverse_power')
            res%link='inverse'; a=-1.0_dp
        case('inverse_squared')
            if (family/='inverse_gaussian'.and.family/='tweedie') then
                res%message='Inverse squared link is supported only for inverse Gaussian'; return
            end if
            a=-2.0_dp
        case('sqrt')
            if (family/='tweedie') return
            a=0.5_dp
        case('power')
            res%message='Tweedie power-link exponent must satisfy 0.01 <= abs(power) <= 4'
            if (family/='tweedie'.or..not.present(link_power)) return
            a=link_power
            if (.not.ieee_is_finite(a)) return
            if (abs(a)<0.01_dp.or.abs(a)>4.0_dp) return
        case default
            res%message='Unsupported link for positive-response GLM'; return
        end select
        res%link_power=a
        res%message='Exposure is supported only with log link'
        if (present(exposure)) return
        n=size(y)
        res%message='Need positive finite responses, finite design and n>k>=0'
        if (n<1.or.size(x,1)/=n.or.n<=size(x,2)) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        if (family=='tweedie') then
            res%message='Tweedie responses must be nonnegative'
            if (any(y<0.0_dp)) return
            if (p>=2.0_dp.and.any(y<=0.0_dp)) then
                res%message='Tweedie variance power >= 2 requires positive responses'; return
            end if
        else
            if (any(y<=0.0_dp)) return
        end if
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2); res%inserted_intercept=k>size(x,2)
        if (n<=k) return
        res%message='Invalid frequency/variance weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok)
        if (.not.ok) return
        if (family=='tweedie') then
            if (k>0.and..not.any(y>0.0_dp.and.fw>0.0_dp)) then
                res%message='Need a positive response with positive frequency'; return
            end if
        end if
        maxit=200; tolerance=1.0e-10_dp
        if (present(max_iter)) maxit=max_iter
        if (present(tol)) tolerance=tol
        res%message='Need positive max_iter and positive finite tol'
        if (maxit<=0.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        allocate(extra(n)); extra=0.0_dp
        if (present(offset)) then
            res%message='Need a finite offset of length n'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=offset
        end if
        s=maxval(y)
        if (s==0.0_dp) s=1.0_dp ! Valid all-zero response when the mean is fixed.
        ! Guard the range needed for physical-scale covariance and likelihood.
        res%message='Response or design magnitude outside supported numerical range'
        if (abs(log(s))>120.0_dp) return
        yn=y/s
        if (family=='tweedie') then
            if (any(yn>0.0_dp.and.yn<exp(-120.0_dp))) return
        else
            if (minval(yn)<exp(-120.0_dp)) return
        end if
        if (family=='tweedie'.and.abs(a*log(s))>120.0_dp) return
        eta_scale=s**a; dev_scale=s**(2.0_dp-p)
        cols=maxval(abs(design),dim=1)
        if (any(cols<=0.0_dp)) return
        if (maxval(abs(log(cols)))>100.0_dp) return
        fac=eta_scale/cols
        xs=design/spread(cols,1,n); off=extra/eta_scale
        if (.not.all(ieee_is_finite(off))) return
        if (maxval(abs(off))>exp(80.0_dp)) return
        res%message='Need full-rank design and a feasible positive initial predictor'
        if (k==0) then
            if (present(start_params)) then
                if (size(start_params)/=0) return
            end if
            allocate(beta(0),aux%normalized_cov_params(0,0))
        else
            if (present(start_params)) then
                if (size(start_params)/=k) return
                if (.not.all(ieee_is_finite(start_params))) return
                beta=start_params/fac
                if (.not.all(ieee_is_finite(beta))) return
                ! Check design rank independently of the supplied start.
                aux=power_wls(yn,xs,iw)
                if (aux%status/=0.or.aux%rank/=k) return
            else
                aux=power_wls((0.5_dp*(yn+sum(yn*iw)/sum(iw)))**a-off,xs,iw)
                if (aux%status/=0.or.aux%rank/=k) return
                beta=aux%params
            end if
        end if
        eta=matmul(xs,beta)+off
        call positive_power_mean(eta,a,mu,ok)
        if (k>0.and..not.ok.and..not.present(start_params)) then
            ! A nonzero constant column lets us shift the entire predictor
            ! into the feasible region. Without it, a user start may be needed.
            constant=0
            do j=1,k
                if (all(xs(:,j)==xs(1,j)).and.xs(1,j)/=0.0_dp) then
                    constant=j; exit
                end if
            end do
            if (constant==0.or..not.all(ieee_is_finite(eta))) return
            target=0.1_dp*max(1.0_dp,maxval(abs(eta)))
            beta(constant)=beta(constant)+max(0.0_dp,target-minval(eta))/xs(1,constant)
            eta=matmul(xs,beta)+off
            call positive_power_mean(eta,a,mu,ok)
        end if
        if (.not.ok) return
        d0=positive_power_deviance(yn,mu,p,iw)
        if (.not.ieee_is_finite(d0)) return
        if (k==0) res%converged=.true.
        do iter=1,merge(maxit,0,k>0)
            ! Inverse-link derivative = mu/(a*eta). Solve the scoring
            ! increment directly, instead of subtracting two close fits.
            w=iw*mu**(2.0_dp-p)/(a*eta)**2
            z=(yn-mu)/mu*(a*eta)
            aux=power_wls(z,xs,w)
            if (aux%status/=0.or.aux%rank/=k) then
                res%status=2; res%message='IRLS weighted design is singular'; return
            end if
            step=aux%params
            relstep=maxval(abs(matmul(xs,step))/eta)
            if (relstep<=tolerance) then
                res%converged=.true.; exit
            end if
            t=1.0_dp; accepted=.false.
            do ls=1,60
                trial=beta+t*step
                trial_eta=matmul(xs,trial)+off
                call positive_power_mean(trial_eta,a,trial_mu,ok)
                if (ok) then
                    d1=positive_power_deviance(yn,trial_mu,p,iw)
                    if (ieee_is_finite(d1)) then
                        if (d1<=d0+32.0_dp*epsilon(1.0_dp)*max(d0,tiny(1.0_dp))) then
                            accepted=.true.; exit
                        end if
                    end if
                end if
                t=0.5_dp*t
            end do
            if (.not.accepted) then
                res%status=2; res%message='Positive-domain IRLS line search failed'; return
            end if
            beta=trial; eta=trial_eta; mu=trial_mu; d0=d1; res%iterations=iter
        end do
        if (.not.res%converged) then
            res%status=2; res%message='Positive-domain IRLS reached max_iter without convergence'; return
        end if
        ! aux from the converged scoring step supplies inverse information.
        res%df_resid=res%nobs_effective-real(k,dp)
        phi=sum(iw*((yn-mu)/mu)**2*mu**(2.0_dp-p))/res%df_resid
        res%status=3; res%message='Invalid or nonrepresentable dispersion/inference'
        res%pearson_chi2=phi*dev_scale*res%df_resid
        if (dev_scale_requested) phi=d0/res%df_resid
        if (present(fixed_scale)) phi=fixed_scale/dev_scale
        if (.not.ieee_is_finite(phi).or.phi<=0.0_dp) return
        res%scale=phi*dev_scale
        if (present(fixed_scale)) res%scale=fixed_scale
        res%deviance=d0*dev_scale
        res%params=beta*fac
        res%cov_params=phi*aux%normalized_cov_params*spread(fac,1,k)*spread(fac,2,k)
        if (.not.all(ieee_is_finite(res%params)).or..not.all(ieee_is_finite(res%cov_params))) return
        if (res%scale<=0.0_dp.or..not.ieee_is_finite(res%scale)) return
        if (any([(res%cov_params(j,j)<=0.0_dp,j=1,k)])) return
        res%bse=sqrt([(res%cov_params(j,j),j=1,k)])
        res%zvalues=res%params/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        res%exog=design; res%offset=extra
        res%fittedvalues=s*mu; res%resid_response=y-res%fittedvalues
        res%fitted_variance=s*s*phi*mu**p/vw
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        ! Continuous density transformation contributes -n*log(s).
        ! Tweedie also has a point mass at zero; use physical units directly.
        if (family=='gamma') then
            res%llf=gamma_loglike(yn,mu,phi,fw,vw)-res%nobs_effective*log(s)
        else if (family=='inverse_gaussian') then
            res%llf=ig_loglike(yn,mu,phi,fw,vw)-res%nobs_effective*log(s)
        else
            res%llf=tweedie_loglike(y,res%fittedvalues,p,res%scale,fw,vw,res%eql)
        end if
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(k,dp)
        if (.not.all(ieee_is_finite(res%fittedvalues)).or..not.all(ieee_is_finite(res%fitted_variance))) return
        if (.not.all(ieee_is_finite([res%deviance,res%pearson_chi2]))) return
        if (family/='tweedie'.and..not.ieee_is_finite(res%llf)) return
        res%status=0; res%message='OK'
    end subroutine fit_link_glm

    subroutine positive_power_mean(eta,a,mu,ok)
        real(dp), intent(in) :: eta(:), a
        real(dp), allocatable, intent(out) :: mu(:)
        logical, intent(out) :: ok
        ok=.false.
        if (.not.all(ieee_is_finite(eta)).or.any(eta<=0.0_dp)) return
        ! Bounds apply to normalized means, not physical response units.
        if (any(abs(log(eta))>40.0_dp*abs(a))) return
        mu=eta**(1.0_dp/a)
        ok=all(ieee_is_finite(mu)).and.all(mu>0.0_dp)
    end subroutine positive_power_mean

    pure function positive_power_deviance(y,mu,p,iw) result(d)
        real(dp), intent(in) :: y(:), mu(:), p, iw(:)
        real(dp) :: d, r, v, lt
        integer :: i
        if (p==2.0_dp) then
            d=0.0_dp
            do i=1,size(y)
                r=(y(i)-mu(i))/mu(i)
                if (abs(r)<1.0e-4_dp) then
                    ! r-log(1+r) through degree six; avoids cancellation.
                    v=r*r*(0.5_dp+r*(-1.0_dp/3.0_dp+r*(0.25_dp+r*(-0.2_dp+r/6.0_dp))))
                else
                    v=r-log(y(i)/mu(i))
                end if
                d=d+2.0_dp*v*iw(i)
            end do
        else if (p==3.0_dp) then
            d=sum(iw*((y-mu)/mu)**2/y)
        else
            d=0.0_dp
            do i=1,size(y)
                if (iw(i)==0.0_dp) cycle
                if (y(i)==0.0_dp) then
                    v=mu(i)**(2.0_dp-p)/(2.0_dp-p)
                else
                    lt=log(mu(i))-log(y(i))
                    if (abs(lt)<0.5_dp) lt=2.0_dp*atanh((mu(i)-y(i))/max(mu(i),y(i))/ &
                        (1.0_dp+min(mu(i),y(i))/max(mu(i),y(i))))
                    v=y(i)**(2.0_dp-p)*tweedie_half_deviance_ratio(lt,p)
                end if
                d=d+2.0_dp*iw(i)*v
            end do
        end if
    end function positive_power_deviance

    pure function tweedie_half_deviance_ratio(d,p) result(v)
        !! Half unit deviance divided by y**(2-p), for y>0.
        real(dp), intent(in) :: d,p
        real(dp) :: v,a,b,term
        integer :: j
        a=2.0_dp-p; b=1.0_dp-p
        if (abs(d)<0.5_dp) then
            term=0.5_dp*d*d; v=term
            do j=3,24
                term=term*d/real(j,dp)
                v=v+term*(a**(j-1)-b**(j-1))
            end do
        else if (a==0.0_dp) then
            v=d-power_expm1(b*d)/b
        else if (b==0.0_dp) then
            v=power_expm1(a*d)/a-d
        else
            v=power_expm1(a*d)/a-power_expm1(b*d)/b
        end if
        if (ieee_is_finite(v)) v=max(0.0_dp,v)
    end function tweedie_half_deviance_ratio

    pure real(dp) function power_expm1(x) result(v)
        real(dp), intent(in) :: x
        if (abs(x)<1.0e-4_dp) then
            v=x*(1.0_dp+x*(0.5_dp+x*(1.0_dp/6.0_dp+x*(1.0_dp/24.0_dp+x/120.0_dp))))
        else
            v=exp(x)-1.0_dp
        end if
    end function power_expm1

    subroutine fit_power_glm(y,x,p,family,res,add_intercept,offset,exposure,max_iter,tol,start_params, &
            freq_weights, var_weights,eql,fixed_scale,scale_type)
        real(dp), intent(in) :: y(:)                     !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                   !! Input design (n,k0)
        real(dp), intent(in) :: p                        !! Variance power
        character(len=*), intent(in) :: family          !! gamma, inverse_gaussian, tweedie
        type(glm_power_results), intent(out) :: res     !! Fit output
        logical, intent(in), optional :: add_intercept  !! Add intercept if absent
        real(dp), intent(in), optional :: offset(:)     !! Linear offsets (n)
        real(dp), intent(in), optional :: exposure(:)   !! Positive exposure (n)
        integer, intent(in), optional :: max_iter       !! Iteration cap
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:), fixed_scale
        logical, intent(in), optional :: eql
        character(len=*), intent(in), optional :: scale_type
        real(dp), intent(in), optional :: tol           !! Relative convergence tolerance
        real(dp), intent(in), optional :: start_params(:) !! Optional coefficients in fitted design order
        type(regression_results) :: aux
        real(dp), allocatable :: design(:,:), extra(:), response(:), beta(:), newbeta(:)
        real(dp), allocatable :: eta(:), mu(:), trial_mu(:), z(:), w(:), step(:)
        real(dp), allocatable :: fw(:),vw(:),iw(:)
        real(dp) :: t, tolerance, old_d, new_d, dev_change, new_eta_min, new_eta_max
        integer :: n, k, iter, maxit, ls, j
        logical :: make_intercept, accepted, ok, weighted, dev_scale_requested
        dev_scale_requested=.false.
        n=size(y)
        weighted=present(freq_weights).or.present(var_weights).or.present(fixed_scale).or.present(scale_type).or. &
            (family=='tweedie'.and.(p<=1.0_dp.or.p>=2.0_dp))
        res%nobs=n
        res%var_power=p
        res%family=family
        res%message='Expected finite data with n>k, k>=0 and valid response domain'
        if (n<1.or.size(x,1)/=n .or. n<=size(x,2)) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (family=='tweedie') then
            res%message='Tweedie variance power must be in [0,4]'
            if (.not.ieee_is_finite(p)) return
            if (p<0.0_dp .or. p>4.0_dp) return
            if (.not.valid_tweedie_options(res,eql,fixed_scale,scale_type,dev_scale_requested)) return
            res%message='Tweedie responses must be nonnegative'
            if (any(y<0.0_dp)) return
            if (p>=2.0_dp.and.any(y<=0.0_dp)) then
                res%message='Tweedie variance power >= 2 requires positive responses'; return
            end if
        else
            if (.not.valid_scale_options(res,fixed_scale,scale_type,dev_scale_requested)) return
            res%message='Gamma and inverse-Gaussian responses must be strictly positive'
            if (any(y<=0.0_dp)) return
        end if
        allocate(extra(n))
        extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be an n-vector with finite entries'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=extra+offset
        end if
        if (present(exposure)) then
            res%message='Exposure must be a strictly positive, finite n-vector'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        make_intercept=.false.
        if (present(add_intercept)) make_intercept=add_intercept
        design=x
        if (make_intercept) design=add_constant(x)
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        res%message='Residual degrees of freedom must be positive'
        if (k>=n) return
        if (family=='tweedie'.and.k>0.and.maxval(y)<=0.0_dp) then
            res%message='Tweedie fitted model needs at least one positive response'; return
        end if
        res%message='Invalid frequency/variance weights or insufficient effective observations'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok)
        if (.not.ok) return
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        res%message='max_iter must be positive and tol must be positive and finite'
        if (maxit<=0 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        res%message='No finite estimate: singular design or invalid likelihood'
        if (k==0) then
            if (present(start_params)) then
                if (size(start_params)/=0) return
            end if
            allocate(beta(0),aux%normalized_cov_params(0,0))
        else
            response=log(max(0.5_dp*(y+sum(y*iw)/sum(iw)),1.0e-12_dp))-extra
            aux=power_wls(response,design,iw)
            if (aux%status/=0 .or. aux%rank/=k) return
            beta=aux%params
            if (present(start_params)) then
                res%message='Invalid starting coefficients'
                if (size(start_params)/=k) return
                if (.not.all(ieee_is_finite(start_params))) return
                beta=start_params
            end if
        end if
        allocate(eta(n),mu(n),trial_mu(n),z(n),w(n),step(k))
        eta=matmul(design,beta)+extra
        if (.not.all(ieee_is_finite(eta))) return
        if (maxval(eta)>40.0_dp .or. minval(eta)<-40.0_dp) return
        mu=exp(eta)
        if ((weighted.and.p>=2.0_dp).or.family=='tweedie') then
            old_d=positive_power_deviance(y,mu,p,iw)
        else
            old_d=power_deviance(y,mu,p,iw)
        end if
        if (.not.ieee_is_finite(old_d)) return
        if (k==0) res%converged=.true.
        do iter=1,merge(maxit,0,k>0)
            w=iw*mu**(2.0_dp-p)
            z=eta+(y-mu)/mu-extra
            aux=power_wls(z,design,w)
            if (aux%status/=0 .or. aux%rank/=k) then
                res%status=2
                res%message='IRLS weighted least-squares solve failed'
                return
            end if
            step=aux%params-beta
            if (weighted) then
                if (maxval(abs(step))<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                    res%converged=.true.
                    exit
                end if
            end if
            accepted=.false.
            t=1.0_dp
            do ls=1,45
                newbeta=beta+t*step
                eta=matmul(design,newbeta)+extra
                new_eta_min=minval(eta)
                new_eta_max=maxval(eta)
                if (new_eta_min>=-40.0_dp .and. new_eta_max<=40.0_dp) then
                    trial_mu=exp(eta)
                    if ((weighted.and.p>=2.0_dp).or.family=='tweedie') then
                        new_d=positive_power_deviance(y,trial_mu,p,iw)
                    else
                        new_d=power_deviance(y,trial_mu,p,iw)
                    end if
                    if (ieee_is_finite(new_d)) then
                        if (new_d <= old_d+1.0e-12_dp*max(merge(tiny(1.0_dp),1.0_dp,weighted),abs(old_d))) then
                            accepted=.true.
                            exit
                        end if
                    end if
                end if
                t=0.5_dp*t
            end do
            if (.not.accepted) then
                if (maxval(abs(step))<10.0_dp*tolerance*(1.0_dp+maxval(abs(beta)))) then
                    res%converged=.true.
                    exit
                end if
                res%status=2
                res%message='Fisher scoring line search failed'
                return
            end if
            dev_change=abs(old_d-new_d)
            beta=newbeta
            mu=trial_mu
            old_d=new_d
            res%iterations=iter
            if (.not.weighted.and.maxval(abs(t*step))<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                res%converged=.true.
                exit
            end if
            if (.not.weighted.and.dev_change <= tolerance*max(1.0_dp,old_d)) then
                if (maxval(abs(matmul(transpose(design),iw*(y-mu)*mu**(1.0_dp-p)))) &
                     < 1.0e-8_dp*real(n,dp)) then
                    res%converged=.true.
                    exit
                end if
            end if
            eta=matmul(design,beta)+extra
        end do
        if (.not.res%converged) then
            res%status=2
            res%message='IRLS did not converge within max_iter'
            return
        end if
        if (k>0) then
            w=iw*mu**(2.0_dp-p)
            aux=power_wls(log(mu)+(y-mu)/mu-extra,design,w)
            if (aux%status/=0 .or. aux%rank/=k) then
                res%status=3
                res%message='Final Fisher information matrix is singular'
                return
            end if
        end if
        res%params=beta
        res%exog=design; res%offset=extra
        res%fittedvalues=mu
        res%resid_response=y-mu
        res%df_resid=res%nobs_effective-real(k,dp)
        res%pearson_chi2=sum(iw*(y-mu)**2/mu**p)
        if ((weighted.and.p>=2.0_dp).or.family=='tweedie') then
            res%deviance=positive_power_deviance(y,mu,p,iw)
        else
            res%deviance=power_deviance(y,mu,p,iw)
        end if
        res%scale=res%pearson_chi2/res%df_resid
        if (dev_scale_requested) res%scale=res%deviance/res%df_resid
        if (present(fixed_scale)) res%scale=fixed_scale
        if (res%scale<=0.0_dp .or. .not.ieee_is_finite(res%scale)) then
            res%status=3
            res%message='Nonpositive or invalid dispersion estimate'
            return
        end if
        res%fitted_variance=res%scale*mu**p/vw
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        res%cov_params=res%scale*aux%normalized_cov_params
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
        do j=1,k
            if (res%cov_params(j,j)<=0.0_dp) then
                res%status=3
                res%message='Nonpositive covariance diagonal'
                return
            end if
        end do
        res%bse=sqrt([(res%cov_params(j,j),j=1,k)])
        res%zvalues=beta/res%bse
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        select case(family)
        case('gamma')
            res%llf=gamma_loglike(y,mu,res%scale,fw,vw)
        case('inverse_gaussian')
            res%llf=ig_loglike(y,mu,res%scale,fw,vw)
        case('tweedie')
            res%llf=tweedie_loglike(y,mu,p,res%scale,fw,vw,res%eql)
        case default
            res%llf=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k,dp)
        res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(k,dp)
        if (weighted) then
            if (.not.all(ieee_is_finite(res%cov_params)).or..not.all(ieee_is_finite(res%fitted_variance)).or. &
                .not.all(ieee_is_finite([res%scale,res%deviance,res%pearson_chi2]))) then
                res%status=3; res%message='Nonrepresentable weighted GLM inference'; return
            end if
            if (family/='tweedie'.and..not.ieee_is_finite(res%llf)) then
                res%status=3; res%message='Nonrepresentable weighted GLM likelihood'; return
            end if
        end if
        res%status=0
        res%message='OK'
    end subroutine fit_power_glm

    pure function power_deviance(y,mu,p,iw) result(dev)
        real(dp), intent(in) :: y(:)   !! Nonnegative response (n)
        real(dp), intent(in) :: mu(:)  !! Positive model means (n)
        real(dp), intent(in) :: p, iw(:) !! Power variance parameter and combined weights
        real(dp) :: dev              !! Unscaled total model deviance
        integer :: i
        real(dp) :: summand
        dev=0.0_dp
        if (p>=2.0_dp .and. p<3.0_dp) then
            do i=1,size(y)
                summand=y(i)/mu(i)-1.0_dp-log(y(i)/mu(i))
                dev=dev+2.0_dp*summand*iw(i)
            end do
        else if (p>=3.0_dp) then
            dev=sum(iw*(y-mu)**2/(y*mu**2))
        else
            do i=1,size(y)
                summand=y(i)**(2.0_dp-p)/((1.0_dp-p)*(2.0_dp-p)) &
                    -y(i)*mu(i)**(1.0_dp-p)/(1.0_dp-p) &
                    +mu(i)**(2.0_dp-p)/(2.0_dp-p)
                dev=dev+2.0_dp*summand*iw(i)
            end do
        end if
    end function power_deviance

    elemental function tweedie_loglike_obs(y,mu,var_power,scale,var_weight,eql) result(ll)
        !! Tweedie log likelihood on [1,2], or EQL on (1,2) for y>0.
        !! Endpoints use upstream Poisson and Gamma likelihoods.
        !! Analytical weight divides dispersion. NaN on invalid inputs or a
        !! series outside the numerical/work limits (see continuation notes).
        real(dp), intent(in) :: y,mu,var_power,scale
        real(dp), intent(in), optional :: var_weight
        logical, intent(in), optional :: eql
        real(dp) :: ll, p,q,r,logphi,loglam,lam,ly,lm,d,halfdev,term,logdev
        real(dp) :: ls,lt,prev,ratio,j,center,logtail,hi,lo,w
        integer :: i,dir,m
        logical :: done, use_eql
        real(dp), parameter :: logtol=log(2.0e-15_dp), loghuge=log(huge(1.0_dp))
        real(dp), parameter :: max_lambda=1.0e10_dp
        integer, parameter :: max_terms=1000000
        ll=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([y,mu,var_power,scale]))) return
        if (y<0.0_dp.or.mu<=0.0_dp.or.scale<=0.0_dp) return
        p=var_power
        if (p<1.0_dp.or.p>2.0_dp) return
        w=1.0_dp
        if (present(var_weight)) w=var_weight
        if (.not.ieee_is_finite(w).or.w<=0.0_dp) return
        use_eql=.false.
        if (present(eql)) use_eql=eql
        logphi=log(scale)-log(w); lm=log(mu)
        ! Upstream delegates to Poisson/Gamma before checking EQL.
        if (p==1.0_dp) then
            if (y==0.0_dp) then
                ll=-mu*(w/scale)
            else
                ly=log(y)
                halfdev=y*tweedie_half_deviance_ratio(lm-ly,p)
                term=-0.5_dp*(log(2.0_dp*pi)+ly)-tweedie_stirling_error(y)
                ll=(term-halfdev)*(w/scale)
            end if
            if (.not.ieee_is_finite(ll)) ll=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        else if (p==2.0_dp) then
            if (y<=0.0_dp) return
            ly=log(y); r=w/scale
            if (.not.ieee_is_finite(r).or.r<=0.0_dp) return
            halfdev=tweedie_half_deviance_ratio(lm-ly,p)
            ll=0.5_dp*(log(r)-log(2.0_dp*pi))-tweedie_stirling_error(r)-ly-r*halfdev
            if (.not.ieee_is_finite(ll)) ll=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        else if (use_eql) then
            ! Continuous EQL approximation is undefined at y=0.
            if (y<=0.0_dp) return
            ly=log(y)
            halfdev=tweedie_half_deviance_ratio(lm-ly,p)
            ll=-0.5_dp*(log(2.0_dp*pi)+logphi+p*ly)-exp((2.0_dp-p)*ly-logphi)*halfdev
            if (.not.ieee_is_finite(ll)) ll=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        q=2.0_dp-p; r=q/(p-1.0_dp)
        if (y==0.0_dp) then
            loglam=q*lm-logphi-log(q)
            if (loglam>loghuge) return
            ll=-exp(loglam)
            return
        end if
        ly=log(y)
        ! At the saturated mean y, Poisson intensity lambda and gamma
        ! argument r*lambda give a stable centered representation of the
        ! Wright series. The nonsaturated log density subtracts half deviance.
        loglam=q*ly-logphi-log(q)
        if (loglam>log(max_lambda)) return
        lam=exp(loglam)
        center=max(1.0_dp,anint(lam)) ! real index avoids default integer overflow
        ls=tweedie_centered_term(center,lam,loglam,r)
        if (.not.ieee_is_finite(ls)) return
        ! Log-concavity of the positive terms bounds each omitted tail by
        ! a geometric series with the last observed term ratio.
        do dir=-1,1,2
            prev=tweedie_centered_term(center,lam,loglam,r)
            j=center
            done=.false.
            do i=1,max_terms
                j=j+real(dir,dp)
                if (j<1.0_dp) then
                    done=.true.; exit
                end if
                lt=tweedie_centered_term(j,lam,loglam,r)
                if (.not.ieee_is_finite(lt)) return
                hi=max(ls,lt); lo=min(ls,lt)
                ls=hi+log(1.0_dp+exp(lo-hi))
                ratio=lt-prev
                if (ratio<0.0_dp) then
                    logtail=lt+ratio-log(-power_expm1(ratio))
                    if (logtail-ls<logtol) then
                        done=.true.; exit
                    end if
                end if
                prev=lt
            end do
            if (.not.done) return
        end do
        ! Stable half deviance / y**q: expm1(q*d)/q - expm1((q-1)*d)/(q-1).
        d=lm-ly
        if (abs(d)<0.1_dp) then
            ! Accurate difference of logs, also when y and mu are very large.
            d=2.0_dp*atanh((mu-y)/max(mu,y)/(1.0_dp+min(mu,y)/max(mu,y)))
            term=0.5_dp*d*d; halfdev=term
            do m=3,18
                term=term*d/real(m,dp)
                halfdev=halfdev+term*(q**(m-1)-(q-1.0_dp)**(m-1))
            end do
        else
            if (max(q*d,(q-1.0_dp)*d)>loghuge-2.0_dp) return
            halfdev=power_expm1(q*d)/q-power_expm1((q-1.0_dp)*d)/(q-1.0_dp)
        end if
        if (.not.ieee_is_finite(halfdev)) return
        if (halfdev<0.0_dp) return
        ll=ls+0.5_dp*log(r)-log(2.0_dp*pi)-ly
        if (halfdev>0.0_dp) then
            logdev=log(halfdev)+q*ly-logphi
            if (logdev>loghuge) then
                ll=ieee_value(0.0_dp,ieee_quiet_nan); return
            end if
            ll=ll-exp(logdev)
        end if
        if (.not.ieee_is_finite(ll)) ll=ieee_value(0.0_dp,ieee_quiet_nan)
    end function tweedie_loglike_obs

    pure function tweedie_centered_term(j,lam,loglam,r) result(v)
        real(dp), intent(in) :: j,lam,loglam,r
        real(dp) :: v,bd,z,z2,term,add
        integer :: k
        ! bd=j*log(j/lambda)+lambda-j. Use the convergent odd-power
        ! expansion near lambda (the usual stable Poisson deviance).
        if (abs(j-lam)<0.1_dp*(j+lam)) then
            z=(j-lam)/(j+lam); z2=z*z
            bd=(j-lam)*z; term=2.0_dp*j*z
            do k=3,31,2
                term=term*z2; add=term/real(k,dp); bd=bd+add
                if (abs(add)<=epsilon(1.0_dp)*abs(bd)) exit
            end do
        else
            bd=j*(log(j)-loglam)+lam-j
        end if
        v=-(1.0_dp+r)*max(0.0_dp,bd)-tweedie_stirling_error(j)-tweedie_stirling_error(r*j)
    end function tweedie_centered_term

    pure function tweedie_stirling_error(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v,t,t2
        if (x<16.0_dp) then
            v=log_gamma(x)-(x-0.5_dp)*log(x)+x-0.5_dp*log(2.0_dp*pi)
        else
            t=1.0_dp/x; t2=t*t
            v=t*(1.0_dp/12.0_dp+t2*(-1.0_dp/360.0_dp+t2*(1.0_dp/1260.0_dp+ &
                t2*(-1.0_dp/1680.0_dp+t2*(1.0_dp/1188.0_dp-t2*691.0_dp/360360.0_dp)))))
        end if
    end function tweedie_stirling_error

    pure function tweedie_loglike(y,mu,var_power,scale,freq_weights,var_weights,eql) result(ll)
        !! Sum frequency-weighted observation log likelihoods. Zero-frequency
        !! observations contribute exactly zero, even if their density is tiny.
        real(dp), intent(in) :: y(:),mu(:),var_power,scale
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:)
        logical, intent(in), optional :: eql
        real(dp) :: ll,fw(size(y)),vw(size(y)),v,total,correction,term,next
        integer :: i,n
        ll=ieee_value(0.0_dp,ieee_quiet_nan); n=size(y)
        if (n==0.or.size(mu)/=n) return
        if (.not.all(ieee_is_finite([var_power,scale]))) return
        if (var_power<1.0_dp.or.var_power>2.0_dp.or.scale<=0.0_dp) return
        fw=1.0_dp; vw=1.0_dp
        if (present(freq_weights)) then
            if (size(freq_weights)/=n) return
            fw=freq_weights
        end if
        if (present(var_weights)) then
            if (size(var_weights)/=n) return
            vw=var_weights
        end if
        if (.not.all(ieee_is_finite(fw)).or.any(fw<0.0_dp)) return
        if (.not.all(ieee_is_finite(vw)).or.any(vw<=0.0_dp)) return
        if (.not.all(ieee_is_finite(y)).or.any(y<0.0_dp)) return
        if (.not.all(ieee_is_finite(mu)).or.any(mu<=0.0_dp)) return
        total=0.0_dp; correction=0.0_dp
        do i=1,n
            if (fw(i)==0.0_dp) cycle
            v=tweedie_loglike_obs(y(i),mu(i),var_power,scale,vw(i),eql)
            if (.not.ieee_is_finite(v)) return
            term=fw(i)*v-correction; next=total+term
            correction=(next-total)-term; total=next
            if (.not.ieee_is_finite(total)) return
        end do
        ll=total
    end function tweedie_loglike

    pure function gamma_loglike(y,mu,scale,fw,vw) result(ll)
        real(dp), intent(in) :: y(:)   !! Positive outcomes (n)
        real(dp), intent(in) :: mu(:)  !! Fitted means (n)
        real(dp), intent(in) :: scale  !! Positive Gamma dispersion
        real(dp) :: ll               !! Gamma log likelihood
        real(dp), intent(in) :: fw(:),vw(:)
        real(dp) :: shape(size(y))
        shape=vw/scale
        ll=sum(fw*((shape-1.0_dp)*log(y)-shape*(log(mu)-log(shape)) &
               -shape*y/mu-log_gamma(shape)))
    end function gamma_loglike

    pure function ig_loglike(y,mu,scale,fw,vw) result(ll)
        real(dp), intent(in) :: y(:)  !! Positive outcomes (n)
        real(dp), intent(in) :: mu(:) !! Fitted means (n)
        real(dp), intent(in) :: scale !! Positive inverse-Gaussian dispersion
        real(dp) :: ll              !! Inverse-Gaussian log likelihood
        real(dp), intent(in) :: fw(:),vw(:)
        ll=-0.5_dp*sum(fw*(vw*((y-mu)/mu)**2/(scale*y)+log(2.0_dp*pi*scale)+3.0_dp*log(y)-log(vw)))
    end function ig_loglike

    function glm_power_predict(self,x,offset,exposure,valid) result(mu)
        class(glm_power_results), intent(in) :: self  !! Fitted model
        real(dp), intent(in) :: x(:,:)                !! New regressor rows (m,k_input)
        real(dp), intent(in), optional :: offset(:)   !! New additive offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New exposure values (m)
        logical, intent(out), optional :: valid       !! True if inputs are valid
        real(dp), allocatable :: mu(:)                 !! Predicted conditional means (m)
        real(dp), allocatable :: design(:,:), eta(:)
        integer :: m,k
        logical :: ok
        m=size(x,1)
        ok=allocated(self%params)
        if (ok) then
            k=size(self%params)
            if (self%inserted_intercept) then
                ok=size(x,2)==k-1
            else
                ok=size(x,2)==k
            end if
        end if
        if (ok) ok=all(ieee_is_finite(x))
        if (present(offset)) then
            if (size(offset)/=m) then
                ok=.false.
            else
                if (.not.all(ieee_is_finite(offset))) ok=.false.
            end if
        end if
        if (present(exposure)) then
            if (self%link/='log') ok=.false.
            if (size(exposure)/=m) then
                ok=.false.
            else
                if (.not.all(ieee_is_finite(exposure))) ok=.false.
                if (any(exposure<=0.0_dp)) ok=.false.
            end if
        end if
        allocate(mu(m))
        if (present(valid)) valid=ok
        if (.not.ok) then
            mu=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (self%inserted_intercept) then
            allocate(design(m,size(self%params)))
            design(:,1)=1.0_dp
            design(:,2:)=x
        else
            design=x
        end if
        eta=matmul(design,self%params)
        if (present(offset)) eta=eta+offset
        if (present(exposure)) eta=eta+log(exposure)
        ok=all(ieee_is_finite(eta))
        if (self%family=='gaussian') then
            if (ok) then
                select case(self%link)
                case('identity'); mu=eta
                case('log')
                    ok=all(eta<log(huge(1.0_dp))).and.all(eta>log(tiny(1.0_dp)))
                    if (ok) mu=exp(eta)
                case('inverse')
                    ok=all(abs(eta)>1.0_dp/huge(1.0_dp))
                    if (ok) mu=1.0_dp/eta
                case default; ok=.false.
                end select
                if (ok) ok=all(ieee_is_finite(mu))
            end if
        else if (self%link=='log') then
            ok=ok.and.all(abs(eta)<=40.0_dp)
            if (ok) mu=exp(eta)
        else
            ok=ok.and.all(eta>0.0_dp)
            if (ok) then
                select case(self%link)
                case('identity')
                    mu=eta
                case('inverse')
                    if (any(eta<1.0_dp/huge(1.0_dp))) then
                        ok=.false.
                    else
                        mu=1.0_dp/eta
                    end if
                case('inverse_squared')
                    mu=1.0_dp/sqrt(eta)
                case('sqrt')
                    if (any(eta>sqrt(huge(1.0_dp)))) then
                        ok=.false.
                    else
                        mu=eta**2
                    end if
                case('power')
                    ok=ieee_is_finite(self%link_power).and.abs(self%link_power)>=0.01_dp &
                        .and.abs(self%link_power)<=4.0_dp
                    if (ok) then
                        ok=all(log(eta)/self%link_power<log(huge(1.0_dp))) &
                            .and.all(log(eta)/self%link_power>log(tiny(1.0_dp)))
                        if (ok) mu=exp(log(eta)/self%link_power)
                    end if
                case default
                    ok=.false.
                end select
            end if
            if (ok) ok=all(ieee_is_finite(mu)).and.all(mu>0.0_dp)
        end if
        if (.not.ok) mu=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(valid)) valid=ok
    end function glm_power_predict

    function glm_power_variance(self,x,offset,exposure,valid,var_weights) result(v)
        class(glm_power_results), intent(in) :: self  !! Fitted model
        real(dp), intent(in) :: x(:,:)                !! New regressors (m,k)
        real(dp), intent(in), optional :: offset(:)   !! New offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New exposures (m)
        logical, intent(out), optional :: valid       !! True if inputs valid
        real(dp), intent(in), optional :: var_weights(:) !! New observation precision weights
        real(dp), allocatable :: v(:)                  !! Variance estimates (m)
        real(dp), allocatable :: mu(:)
        logical :: ok
        mu=self%predict(x,offset,exposure,ok)
        if (self%family=='gaussian') then
            ! Do not let NaN**0 turn invalid Gaussian predictions into valid variance.
            allocate(v(size(mu))); v=self%scale
            if (.not.ok) v=ieee_value(0.0_dp,ieee_quiet_nan)
        else
            v=self%scale*mu**self%var_power
        end if
        if (present(var_weights)) then
            if (size(var_weights)/=size(v)) then
                ok=.false.
            else if (.not.all(ieee_is_finite(var_weights)).or.any(var_weights<=0.0_dp)) then
                ok=.false.
            else
                v=v/var_weights
                ok=ok.and.all(ieee_is_finite(v)).and.all(v>0.0_dp)
            end if
            if (.not.ok) v=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        if (self%link/='log'.and.ok) then
            ok=all(ieee_is_finite(v)).and.all(v>0.0_dp)
            if (.not.ok) v=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        if (present(valid)) valid=ok
    end function glm_power_variance
end module statsmodels_glm_power
