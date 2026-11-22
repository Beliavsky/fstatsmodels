! SPDX-License-Identifier: MIT
! Independently implemented zero-inflated Poisson and NB2 maximum likelihood.
! Statsmodels-compatible ordering [inflation gamma, count beta, (NB2 alpha)].
! Only logit inflation and NB-P power p=2 are currently implemented.
module statsmodels_zero_inflated
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_negative_inf
    use statsmodels_count_margins, only: count_marginal_effects, add_count_marginal_inference, &
        count_sandwich_covariance, count_cluster_covariance, count_cluster2_covariance, &
        count_unique_groups, count_unique_pairs, &
        count_wild_bootstrap_results, count_wild_cluster_bootstrap
    use statsmodels_count_restricted, only: count_joint_wald_results, count_joint_wild_results, &
        count_joint_region_results, count_joint_wald_test, count_joint_wild_refit, count_joint_invert_wild, &
        count_restricted_wild_results, count_restricted_wild_refit, &
        count_bootstrap_confidence_set, count_invert_restricted_wild, &
        count_parametric_lr_results, count_parametric_lr_refit, count_simulate_model, count_invert_parametric_lr
    use statsmodels_regression, only: add_constant, ols, regression_results
    use statsmodels_glm, only: glm_poisson, glm_results
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_incomplete_beta, only: betainc
    use scifort_normal, only: normal_ppf
    use scifort_student_t, only: t_sf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    public :: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results, zero_inflated_diagnostics
    type :: zero_inflated_results
        !! ZIP/ZINB2 fit; parameter order follows statsmodels.discrete.count_model.
        real(dp), allocatable :: params(:)          !! [gamma, beta, alpha if ZINB], alpha on original scale
        real(dp), allocatable :: bse(:)             !! standard errors from selected covariance
        real(dp), allocatable :: cov_params(:,:)    !! selected covariance: nonrobust, HC0, HC1, cluster, cluster2
        real(dp), allocatable :: cov_params_nonrobust(:,:) !! inverse observed information regardless of cov_type
        real(dp), allocatable :: score_obs(:,:)   !! individual fitted scores (n,p), reported parameter scale; robust fits only
        character(len=10) :: cov_type='nonrobust' !! inference used for coefficients and marginal effects
        integer :: n_groups=0                    !! number of groups along first clustering dimension
        integer :: n_groups2=0                   !! number along second dimension (two-way only)
        integer :: n_intersections=0             !! distinct observed first/second group intersections
        integer, allocatable :: cluster_ids(:)     !! stored first-dimension labels for wild score bootstrap
        real(dp), allocatable :: bootstrap_y(:)      !! original counts for null-constrained refits
        real(dp), allocatable :: bootstrap_x(:,:)    !! actual fitted count design
        real(dp), allocatable :: bootstrap_gate(:,:) !! actual fitted zero/inflation design
        real(dp), allocatable :: bootstrap_offset(:) !! combined offset plus log exposure
        integer :: df_inference=0                !! Student-t df: G-1 (one-way), min(G1,G2)-1 (two-way); 0 normal
        logical :: cluster_correction=.true.      !! CR1 scaling for cluster or cluster2, if selected
        real(dp), allocatable :: zvalues(:)         !! coefficients / standard errors (t statistic when clustered)
        real(dp), allocatable :: pvalues(:)         !! two-sided normal or clustered t p-values
        real(dp), allocatable :: fittedvalues(:)    !! overall fitted E[Y] = (1-pi)*mu
        real(dp), allocatable :: resid_response(:)  !! y - overall fitted E[Y]
        real(dp), allocatable :: main_mean(:)       !! fitted underlying Poisson / NB2 mean, mu
        real(dp), allocatable :: inflation_prob(:)  !! fitted probability of structural zero, pi
        real(dp), allocatable :: prob_zero(:)       !! fitted unconditional probability P(Y=0)
        real(dp) :: alpha=0.0_dp                   !! estimated NB2 dispersion, or zero for ZIP
        real(dp) :: llf=0.0_dp                     !! maximized log likelihood
        real(dp) :: aic=0.0_dp                     !! Akaike information criterion
        real(dp) :: bic=0.0_dp                     !! Bayesian information criterion
        real(dp) :: gradient_inf_norm=0.0_dp       !! score infinity norm in internal coordinates
        integer :: nobs=0                         !! sample size
        integer :: df_resid=0                     !! nobs minus ALL estimated parameters
        integer :: n_exog=0                       !! number of count-model columns, including constant
        integer :: n_infl=0                       !! number of inflation-model columns
        integer :: iterations=0                   !! accepted BFGS iterations
        integer :: status=1                       !! zero indicates successful optimizer AND covariance
        logical :: converged=.false.              !! whether numerical fit succeeded
        logical :: inserted_intercept=.false.     !! whether a count-model column of ones was inserted
        logical :: default_inflation=.true.       !! true when inflation design was not supplied
        character(len=6) :: model=''               !! 'zip' or 'zinb2'
        character(len=160) :: message='Not fitted'  !! fit status or reason for failure
    contains
        procedure :: predict => zero_inflated_predict
        procedure :: variance => zero_inflated_variance
        procedure :: predict_prob_zero => zero_inflated_predict_prob_zero
        procedure :: predict_inflation => zero_inflated_predict_inflation
        procedure :: predict_main => zero_inflated_predict_main
        procedure :: predict_prob => zero_inflated_predict_prob
        procedure :: pmf => zero_inflated_pmf
        procedure :: logpmf => zero_inflated_logpmf
        procedure :: cdf => zero_inflated_cdf
        procedure :: diagnose => zero_inflated_diagnose
        procedure :: marginal_effects => zero_inflated_marginal_effects
        procedure :: joint_marginal_effects => zero_inflated_joint_marginal_effects
        procedure :: wild_bootstrap => zero_inflated_wild_bootstrap
        procedure :: joint_wald_test => zero_inflated_joint_wald_test
        procedure :: joint_restricted_wild_bootstrap => zero_inflated_joint_restricted_wild_bootstrap
        procedure :: joint_wild_confidence_region => zero_inflated_joint_wild_confidence_region
        procedure :: restricted_wild_bootstrap => zero_inflated_restricted_wild_bootstrap
        procedure :: restricted_wild_confidence_set => zero_inflated_restricted_wild_confidence_set
        procedure :: parametric_lr_bootstrap => zero_inflated_parametric_lr_bootstrap
        procedure :: parametric_lr_confidence_set => zero_inflated_parametric_lr_confidence_set
    end type zero_inflated_results
    type :: zero_inflated_diagnostics
        !! Descriptive predictive diagnostics, NOT a significance test for zero inflation.
        real(dp), allocatable :: pearson_resid(:)   !! (y-E[Y])/sqrt(Var[Y])
        real(dp), allocatable :: logpmf(:)          !! per-row observed log probability
        real(dp), allocatable :: prob_zero(:)       !! predicted total Pr(Y=0)
        real(dp), allocatable :: pit_lower(:)       !! Pr(Y < y_i), left edge of discrete PIT interval
        real(dp), allocatable :: pit_upper(:)       !! Pr(Y <= y_i), right edge of PIT interval
        real(dp), allocatable :: quantile_resid(:)  !! normal-score randomized PIT; if uniforms provided
        real(dp) :: pearson_chi2=0.0_dp             !! sum squared Pearson residuals
        real(dp) :: mean_log_score=0.0_dp           !! sample-average log predictive density
        real(dp) :: observed_zero_rate=0.0_dp      !! observed fraction of zeros
        real(dp) :: expected_zero_rate=0.0_dp      !! mean predicted unconditional zero probability
        real(dp) :: zero_count_z=0.0_dp            !! descriptive standardized observed-minus-expected zero count
        integer :: nobs=0                          !! number of evaluated observations
        integer :: status=1                        !! 0 = success
        character(len=160) :: message='Not calculated' !! diagnostic status
    end type zero_inflated_diagnostics
contains
    function zero_inflated_poisson_fit(y,x,exog_infl,add_intercept,max_iter,tol,offset,exposure,cov_type, &
            groups,cluster_correction,groups2) result(fit)
        !! Logit-inflated Poisson maximum likelihood; X and inflation designs may differ.
        real(dp), intent(in) :: y(:)                 !! nonnegative integer counts represented as real64, length n
        real(dp), intent(in) :: x(:,:)               !! count design (n,k), no automatic constant
        real(dp), optional, intent(in) :: exog_infl(:,:) !! inflation design (n,q), default ones(n,1)
        logical, optional, intent(in) :: add_intercept !! add constant to count design if missing; default false
        integer, optional, intent(in) :: max_iter    !! BFGS iteration cap, default 500
        real(dp), optional, intent(in) :: tol        !! score tolerance, default 1e-6
        real(dp), optional, intent(in) :: offset(:)  !! count linear predictor offset of length n, default zero
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure of length n, default one
        character(len=*), optional, intent(in) :: cov_type !! nonrobust (default), HC0, HC1 or cluster
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        type(zero_inflated_results) :: fit            !! fit and inference
        call fit_zero_inflated(y,x,'zip',fit,exog_infl,add_intercept,max_iter,tol,offset,exposure,cov_type, &
            groups,cluster_correction,groups2)
    end function zero_inflated_poisson_fit
    function zero_inflated_negative_binomial_fit(y,x,exog_infl,add_intercept,max_iter,tol,offset,exposure,cov_type, &
            groups,cluster_correction,groups2) result(fit)
        !! Logit-inflated NB2: Var(Y_count)=mu+alpha*mu**2; alpha is estimated.
        real(dp), intent(in) :: y(:)                 !! nonnegative integer counts represented as real64, length n
        real(dp), intent(in) :: x(:,:)               !! count design (n,k)
        real(dp), optional, intent(in) :: exog_infl(:,:) !! inflation design (n,q); default ones(n,1)
        logical, optional, intent(in) :: add_intercept !! add count-model constant if missing, default false
        integer, optional, intent(in) :: max_iter    !! BFGS iteration cap, default 500
        real(dp), optional, intent(in) :: tol        !! score tolerance, default 1e-6
        real(dp), optional, intent(in) :: offset(:)  !! count linear predictor offset of length n, default zero
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure of length n, default one
        character(len=*), optional, intent(in) :: cov_type !! nonrobust (default), HC0, HC1 or cluster
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        type(zero_inflated_results) :: fit            !! fitted model with dispersion and inference
        call fit_zero_inflated(y,x,'zinb2',fit,exog_infl,add_intercept,max_iter,tol,offset,exposure,cov_type, &
            groups,cluster_correction,groups2)
    end function zero_inflated_negative_binomial_fit
    subroutine fit_zero_inflated(y,x,model,fit,exog_infl,add_intercept,max_iter,tol,offset,exposure,cov_type, &
            groups,cluster_correction,groups2)
        real(dp), intent(in) :: y(:)                !! observed count outcomes
        real(dp), intent(in) :: x(:,:)              !! count design
        character(len=*), intent(in) :: model      !! zip or zinb2
        type(zero_inflated_results), intent(out) :: fit !! fit results
        real(dp), optional, intent(in) :: exog_infl(:,:) !! inflation design, defaults to intercept
        logical, optional, intent(in) :: add_intercept !! count-model constant, default false
        integer, optional, intent(in) :: max_iter   !! maximum optimizer iterations
        real(dp), optional, intent(in) :: tol       !! score tolerance
        real(dp), optional, intent(in) :: offset(:) !! log-mean offset
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure
        character(len=*), optional, intent(in) :: cov_type !! selected covariance, default nonrobust
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        real(dp), allocatable :: design(:,:),infl(:,:),offset_total(:),theta(:),cov(:,:), &
            mu(:),pi(:),score(:),scores_i(:,:)
        real(dp) :: tolerance,mean_y,var_y,base_p0,initial_pi,alpha_start,loglik,scale
        integer :: n,k,q,m,maxit,j,info
        logical :: add_it,success,valid
        character(len=10) :: covariance_choice
        type(regression_results) :: initial_regression
        type(glm_results) :: initial_poisson
        n=size(y)
        fit%nobs=n
        fit%model=model
        covariance_choice='nonrobust'
        if (present(cov_type)) then
            select case(trim(adjustl(cov_type)))
            case ('nonrobust')
                covariance_choice='nonrobust'
            case ('HC0','hc0')
                covariance_choice='HC0'
            case ('HC1','hc1')
                covariance_choice='HC1'
            case ('cluster','CLUSTER')
                covariance_choice='cluster'
            case ('cluster2','CLUSTER2')
                covariance_choice='cluster2'
            case default
                fit%message='cov_type must be nonrobust, HC0, HC1, cluster or cluster2'
                return
            end select
        end if
        fit%cov_type=covariance_choice
        if (covariance_choice=='cluster' .or. covariance_choice=='cluster2') then
            if (.not. present(groups)) then
                fit%message='cluster covariance requires groups(n)'
                return
            end if
            if (size(groups)/=n) then
                fit%message='groups must have length n'
                return
            end if
            fit%cluster_ids=groups
            fit%n_groups=count_unique_groups(groups)
            if (fit%n_groups<2) then
                fit%message='Cluster covariance needs at least two first-dimension groups'
                return
            end if
            if (covariance_choice=='cluster2') then
                if (.not. present(groups2)) then
                    fit%message='cov_type=cluster2 requires groups2(n)'
                    return
                end if
                if (size(groups2)/=n) then
                    fit%message='groups2 must have length n'
                    return
                end if
                fit%n_groups2=count_unique_groups(groups2)
                if (fit%n_groups2<2) then
                    fit%message='Two-way covariance needs at least two second-dimension groups'
                    return
                end if
                fit%n_intersections=count_unique_pairs(groups,groups2)
                fit%df_inference=min(fit%n_groups,fit%n_groups2)-1
            else
                if (present(groups2)) then
                    fit%message='groups2 requires cov_type=cluster2'
                    return
                end if
                fit%df_inference=fit%n_groups-1
            end if
            if (present(cluster_correction)) fit%cluster_correction=cluster_correction
        else
            if (present(groups) .or. present(groups2) .or. present(cluster_correction)) then
                fit%message='groups and cluster_correction require cluster covariance'
                return
            end if
        end if
        if (n<8 .or. size(x,1)/=n .or. size(x,2)<1) then
            fit%message='Need y(n), x(n,k), n>=8 and k>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            fit%message='Nonfinite count or count-model predictor'
            return
        end if
        if (any(y<0.0_dp) .or. any(y/=anint(y)) .or. any(y>real(huge(0)/2,dp))) then
            fit%message='Counts must be nonnegative, finite, and integer-valued'
            return
        end if
        if (count(y==0.0_dp)==0 .or. count(y>0.0_dp)==0) then
            fit%message='Need observed zeros and positive counts for an interior ZIP/ZINB fit'
            return
        end if
        add_it=.false.
        if (present(add_intercept)) add_it=add_intercept
        design=x
        if (add_it) then
            design=add_constant(x)
            fit%inserted_intercept=size(design,2)>size(x,2)
        end if
        k=size(design,2)
        if (present(exog_infl)) then
            if (size(exog_infl,1)/=n .or. size(exog_infl,2)<1) then
                fit%message='exog_infl must be (n,q), q>=1'
                return
            end if
            if (.not. all(ieee_is_finite(exog_infl))) then
                fit%message='Nonfinite inflation-model predictor'
                return
            end if
            infl=exog_infl
            fit%default_inflation=.false.
        else
            allocate(infl(n,1))
            infl=1.0_dp
            fit%default_inflation=.true.
        end if
        q=size(infl,2)
        m=k+q
        if (model=='zinb2') m=m+1
        fit%n_exog=k
        fit%n_infl=q
        if (n<=m) then
            fit%message='Number of observations must exceed number of parameters'
            return
        end if
        initial_regression=ols(y,design)
        if (initial_regression%status/=0 .or. initial_regression%rank/=k) then
            fit%message='Count design matrix is rank deficient'
            return
        end if
        initial_regression=ols(y,infl)
        if (initial_regression%status/=0 .or. initial_regression%rank/=q) then
            fit%message='Inflation design matrix is rank deficient'
            return
        end if
        allocate(offset_total(n))
        offset_total=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                fit%message='offset must have length n'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                fit%message='Nonfinite count offset'
                return
            end if
            offset_total=offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) then
                fit%message='exposure must have length n'
                return
            end if
            if (.not. all(ieee_is_finite(exposure))) then
                fit%message='Nonfinite exposure'
                return
            end if
            if (any(exposure<=0.0_dp)) then
                fit%message='Exposure must be strictly positive'
                return
            end if
            offset_total=offset_total+log(exposure)
        end if
        maxit=500
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            fit%message='max_iter and tol must be positive'
            return
        end if
        allocate(theta(m),cov(m,m))
        theta=0.0_dp
        initial_poisson=glm_poisson(y,design)
        if (initial_poisson%status==0) theta(q+1:q+k)=initial_poisson%params
        mu=exp(max(-30.0_dp,min(30.0_dp,matmul(design,theta(q+1:q+k))+offset_total)))
        base_p0=sum(exp(-mu))/real(n,dp)
        initial_pi=(real(count(y==0.0_dp),dp)/real(n,dp)-base_p0)/max(1.0e-8_dp,1.0_dp-base_p0)
        initial_pi=max(0.03_dp,min(0.75_dp,initial_pi))
        ! Place a useful intercept-like starting value wherever the inflation design has a constant column.
        do j=1,q
            scale=sum(infl(:,j))/real(n,dp)
            if (abs(scale)>1.0e-12_dp .and. maxval(abs(infl(:,j)-scale))<1.0e-12_dp*abs(scale)) then
                theta(j)=log(initial_pi/(1.0_dp-initial_pi))/scale
                exit
            end if
        end do
        if (model=='zinb2') then
            mean_y=sum(y)/real(n,dp)
            var_y=sum((y-mean_y)**2)/real(n,dp)
            alpha_start=(var_y-mean_y)*(1.0_dp-initial_pi)/max(1.0e-8_dp,mean_y**2)-initial_pi
            alpha_start=max(0.15_dp,min(2.0_dp,alpha_start))
            theta(m)=log(alpha_start)
        end if
        call optimize_zero(y,design,infl,offset_total,model,theta,maxit,tolerance, &
            fit%iterations,fit%gradient_inf_norm,success)
        if (.not. success) then
            fit%message='Zero-inflated maximum-likelihood optimizer did not converge'
            return
        end if
        fit%converged=.true.
        call zero_covariance(y,design,infl,offset_total,model,theta,cov,info)
        if (info/=linalg_status_success) then
            fit%message='Observed information is singular or not positive definite'
            fit%converged=.false.
            return
        end if
        fit%params=theta
        if (model=='zinb2') then
            fit%alpha=exp(theta(m))
            fit%params(m)=fit%alpha
            cov(m,:)=cov(m,:)*fit%alpha
            cov(:,m)=cov(:,m)*fit%alpha
        end if
        if (.not. all(ieee_is_finite(cov))) then
            fit%message='Nonfinite covariance matrix'
            fit%converged=.false.
            return
        end if
        do j=1,m
            if (cov(j,j)<=0.0_dp) then
                fit%message='Nonpositive observed-information variance'
                fit%converged=.false.
                return
            end if
        end do
        fit%cov_params_nonrobust=cov
        fit%cov_params=cov
        if (covariance_choice/='nonrobust') then
            call zero_loglike_score(y,design,infl,offset_total,model,theta,loglik,score,valid,scores_i)
            if (.not. valid .or. .not. all(ieee_is_finite(scores_i))) then
                fit%message='Nonfinite individual likelihood scores'
                fit%converged=.false.
                return
            end if
            if (model=='zinb2') scores_i(:,m)=scores_i(:,m)/fit%alpha
            fit%score_obs=scores_i
            if (covariance_choice=='cluster') then
                fit%cov_params=count_cluster_covariance(cov,scores_i,groups,fit%cluster_correction)
            else if (covariance_choice=='cluster2') then
                fit%cov_params=count_cluster2_covariance(cov,scores_i,groups,groups2,fit%cluster_correction)
            else
                fit%cov_params=count_sandwich_covariance(cov,scores_i,covariance_choice)
            end if
            if (.not. all(ieee_is_finite(fit%cov_params))) then
                fit%message='Nonfinite sandwich covariance matrix'
                fit%converged=.false.
                return
            end if
            if (any([(fit%cov_params(j,j)<=0.0_dp,j=1,m)])) then
                fit%message='Nonpositive sandwich covariance diagonal'
                fit%converged=.false.
                return
            end if
        end if
        fit%bse=sqrt([(fit%cov_params(j,j),j=1,m)])
        fit%zvalues=fit%params/fit%bse
        if (covariance_choice=='cluster' .or. covariance_choice=='cluster2') then
            fit%pvalues=2.0_dp*t_sf(abs(fit%zvalues),real(fit%df_inference,dp))
        else
            fit%pvalues=erfc(abs(fit%zvalues)/sqrt2)
        end if
        mu=exp(matmul(design,theta(q+1:q+k))+offset_total)
        pi=logistic_array(matmul(infl,theta(1:q)))
        fit%main_mean=mu
        fit%inflation_prob=pi
        fit%fittedvalues=(1.0_dp-pi)*mu
        fit%resid_response=y-fit%fittedvalues
        fit%prob_zero=zero_probabilities(mu,pi,model,fit%alpha)
        call zero_loglike_score(y,design,infl,offset_total,model,theta,loglik,score,valid)
        if (.not. valid) then
            fit%message='Nonfinite likelihood at fitted coefficients'
            fit%converged=.false.
            return
        end if
        fit%llf=loglik
        fit%df_resid=n-m
        fit%aic=-2.0_dp*loglik+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*loglik+log(real(n,dp))*real(m,dp)
        ! Retain the actual fitting matrices for synthetic-response bootstrap
        ! with any covariance estimator, not only one-way clustering.
        fit%bootstrap_y=y
        fit%bootstrap_x=design
        fit%bootstrap_gate=infl
        fit%bootstrap_offset=offset_total
        fit%status=0
        fit%message='OK'
    end subroutine fit_zero_inflated
    pure elemental real(dp) function softplus(t) result(v)
        real(dp), intent(in) :: t !! real argument
        v=max(t,0.0_dp)+log(1.0_dp+exp(-abs(t)))
    end function softplus
    pure elemental real(dp) function logistic(t) result(v)
        real(dp), intent(in) :: t !! log-odds
        if (t>=0.0_dp) then
            v=1.0_dp/(1.0_dp+exp(-t))
        else
            v=exp(t)/(1.0_dp+exp(t))
        end if
    end function logistic
    pure function logistic_array(eta) result(pi)
        real(dp), intent(in) :: eta(:) !! log-odds vector
        real(dp) :: pi(size(eta))      !! probability vector
        pi=logistic(eta)
    end function logistic_array
    pure elemental real(dp) function logaddexp(a,b) result(s)
        real(dp), intent(in) :: a !! first log weight
        real(dp), intent(in) :: b !! second log weight
        s=max(a,b)+log(1.0_dp+exp(-abs(a-b)))
    end function logaddexp
    function zero_probabilities(mu,pi,model,alpha) result(prob)
        real(dp), intent(in) :: mu(:)             !! main-component count mean
        real(dp), intent(in) :: pi(:)             !! structural-zero probabilities
        character(len=*), intent(in) :: model    !! zip or zinb2
        real(dp), intent(in) :: alpha            !! NB2 dispersion, zero for Poisson
        real(dp) :: prob(size(mu))               !! unconditional zero probabilities
        integer :: i
        if (model=='zip') then
            prob=pi+(1.0_dp-pi)*exp(-mu)
        else
            do i=1,size(mu)
                if (mu(i)<=0.0_dp) then
                    prob(i)=1.0_dp
                else
                    prob(i)=pi(i)+(1.0_dp-pi(i))*exp(-softplus(log(alpha)+log(mu(i)))/alpha)
                end if
            end do
        end if
    end function zero_probabilities
    subroutine zero_loglike_score(y,x,z,off,model,theta,ll,score,valid,score_obs,ll_obs)
        !! Analytic scores use posterior structural-zero probability at observed zeros.
        !! Internal parameter order: [inflation gamma, count beta, log(alpha) if ZINB].
        real(dp), intent(in) :: y(:)               !! counts, n
        real(dp), intent(in) :: x(:,:)             !! count predictors (n,k)
        real(dp), intent(in) :: z(:,:)             !! inflation predictors (n,q)
        real(dp), intent(in) :: off(:)             !! count log-mean offsets, n
        character(len=*), intent(in) :: model     !! zip or zinb2
        real(dp), intent(in) :: theta(:)           !! optimization parameter vector
        real(dp), intent(out) :: ll                !! log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! score in internal coordinates
        logical, intent(out) :: valid              !! true for finite, admissible values
        real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! per-observation scores, internal scale
        real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! individual log likelihood contributions
        real(dp) :: previous_score(size(theta)),previous_ll
        real(dp), allocatable :: eta(:),logits(:)
        real(dp) :: mu,pi,aa,r,logmain,logp0,logpi,log1mpi,logmix, &
            posterior_main,posterior_struct,base_score,alpha_score,recip
        integer :: n,k,q,i,j,iy
        n=size(y)
        k=size(x,2)
        q=size(z,2)
        allocate(score(size(theta)))
        if (present(score_obs)) allocate(score_obs(n,size(theta)))
        if (present(ll_obs)) allocate(ll_obs(n))
        score=0.0_dp
        ll=0.0_dp
        valid=.false.
        logits=matmul(z,theta(1:q))
        eta=matmul(x,theta(q+1:q+k))+off
        if (.not. all(ieee_is_finite(logits)) .or. .not. all(ieee_is_finite(eta))) return
        if (any(abs(eta)>30.0_dp) .or. any(abs(logits)>38.0_dp)) return
        aa=0.0_dp
        r=0.0_dp
        if (model=='zinb2') then
            if (theta(q+k+1)<-12.0_dp .or. theta(q+k+1)>5.0_dp) return
            aa=exp(theta(q+k+1))
            r=1.0_dp/aa
        end if
        do i=1,n
            if (present(score_obs)) previous_score=score
            if (present(ll_obs)) previous_ll=ll
            mu=exp(eta(i))
            pi=logistic(logits(i))
            logpi=-softplus(-logits(i))
            log1mpi=-softplus(logits(i))
            iy=int(y(i))
            if (model=='zip') then
                logp0=-mu
                base_score=y(i)-mu
                alpha_score=0.0_dp
            else
                logp0=-r*log(1.0_dp+aa*mu)
                base_score=(y(i)-mu)/(1.0_dp+aa*mu)
                recip=0.0_dp
                do j=0,iy-1
                    recip=recip+1.0_dp/(r+real(j,dp))
                end do
                alpha_score=r*(log(1.0_dp+aa*mu)-recip+(y(i)-mu)/(r+mu))
            end if
            if (iy==0) then
                logmix=logaddexp(logpi,log1mpi+logp0)
                ll=ll+logmix
                posterior_struct=exp(logpi-logmix)
                posterior_main=exp(log1mpi+logp0-logmix)
                score(1:q)=score(1:q)+(posterior_struct-pi)*z(i,:)
                score(q+1:q+k)=score(q+1:q+k)+posterior_main*base_score*x(i,:)
                if (model=='zinb2') score(q+k+1)=score(q+k+1)+posterior_main*alpha_score
            else
                if (model=='zip') then
                    logmain=y(i)*eta(i)-mu-log_gamma(y(i)+1.0_dp)
                else
                    logmain=log_gamma(y(i)+r)-log_gamma(r)-log_gamma(y(i)+1.0_dp) &
                        +y(i)*(log(aa)+eta(i))-(y(i)+r)*log(1.0_dp+aa*mu)
                end if
                ll=ll+log1mpi+logmain
                score(1:q)=score(1:q)-pi*z(i,:)
                score(q+1:q+k)=score(q+1:q+k)+base_score*x(i,:)
                if (model=='zinb2') score(q+k+1)=score(q+k+1)+alpha_score
            end if
            if (present(score_obs)) score_obs(i,:)=score-previous_score
            if (present(ll_obs)) ll_obs(i)=ll-previous_ll
        end do
        valid=ieee_is_finite(ll) .and. all(ieee_is_finite(score))
    end subroutine zero_loglike_score
    subroutine optimize_zero(y,x,z,off,model,theta,maxit,tolerance,iterations,gradnorm,success)
        !! Unpenalized damped BFGS with backtracking Armijo steps.
        real(dp), intent(in) :: y(:)           !! counts
        real(dp), intent(in) :: x(:,:)         !! count predictors
        real(dp), intent(in) :: z(:,:)         !! inflation predictors
        real(dp), intent(in) :: off(:)         !! linear predictor offsets
        character(len=*), intent(in) :: model !! zip or zinb2
        real(dp), intent(inout) :: theta(:)    !! initial -> final internal parameters
        integer, intent(in) :: maxit          !! maximum number of updates
        real(dp), intent(in) :: tolerance     !! score infinity norm target
        integer, intent(out) :: iterations    !! accepted updates
        real(dp), intent(out) :: gradnorm     !! final infinity norm of score
        logical, intent(out) :: success      !! converged
        real(dp), allocatable :: hinv(:,:),unit(:,:),tmp(:,:),direction(:),g(:),gnew(:), &
            trial(:),score(:),new_score(:),stepvec(:),delta(:)
        real(dp) :: ll,newll,step,derivative,ys,rho
        integer :: m,j,it,trial_index
        logical :: valid,trial_valid,accepted
        m=size(theta)
        allocate(hinv(m,m),unit(m,m))
        unit=0.0_dp
        do j=1,m
            unit(j,j)=1.0_dp
        end do
        hinv=unit
        success=.false.
        iterations=0
        call zero_loglike_score(y,x,z,off,model,theta,ll,score,valid)
        if (.not. valid) then
            gradnorm=huge(1.0_dp)
            return
        end if
        g=-score
        do it=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tolerance) then
                success=.true.
                return
            end if
            direction=-matmul(hinv,g)
            derivative=dot_product(g,direction)
            if (derivative>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                hinv=unit
                direction=-g
                derivative=-dot_product(g,g)
            end if
            step=1.0_dp
            accepted=.false.
            do trial_index=1,55
                trial=theta+step*direction
                call zero_loglike_score(y,x,z,off,model,trial,newll,new_score,trial_valid)
                if (trial_valid) then
                    if (-newll<=-ll+1.0e-4_dp*step*derivative) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=0.5_dp*step
            end do
            if (.not. accepted) then
                if (gradnorm<=1.0e-5_dp) success=.true.
                return
            end if
            gnew=-new_score
            stepvec=trial-theta
            delta=gnew-g
            ys=dot_product(delta,stepvec)
            if (ys>1.0e-13_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=unit-rho*spread(stepvec,2,m)*spread(delta,1,m)
                hinv=matmul(tmp,matmul(hinv,transpose(tmp)))+rho*spread(stepvec,2,m)*spread(stepvec,1,m)
            else
                hinv=unit
            end if
            theta=trial
            ll=newll
            g=gnew
            iterations=it
            if (maxval(abs(stepvec))<=2.0e-11_dp*(1.0_dp+maxval(abs(theta))) .and. &
                maxval(abs(g))<=1.0e-5_dp) then
                success=.true.
                gradnorm=maxval(abs(g))
                return
            end if
        end do
        gradnorm=maxval(abs(g))
        if (gradnorm<=tolerance) success=.true.
    end subroutine optimize_zero
    subroutine zero_covariance(y,x,z,off,model,theta,cov,status)
        !! Invert central-difference observed information in internal coordinates.
        real(dp), intent(in) :: y(:)           !! count vector
        real(dp), intent(in) :: x(:,:)         !! count predictors
        real(dp), intent(in) :: z(:,:)         !! inflation predictors
        real(dp), intent(in) :: off(:)         !! count offsets
        character(len=*), intent(in) :: model !! zip or zinb2
        real(dp), intent(in) :: theta(:)       !! fitted coefficients in internal coordinates
        real(dp), intent(out) :: cov(:,:)      !! inverse observed Hessian
        integer, intent(out) :: status        !! nonzero on failed Hessian inversion
        real(dp), allocatable :: plus(:),minus(:),sp(:),sm(:),hessian(:,:), &
            lower(:,:),e(:),intermediate(:),solution(:)
        real(dp) :: h,logp,logm
        integer :: m,i,j
        logical :: validp,validm
        m=size(theta)
        allocate(plus(m),minus(m),hessian(m,m),lower(m,m),e(m),intermediate(m),solution(m))
        status=-1
        do j=1,m
            h=1.0e-5_dp*max(1.0_dp,abs(theta(j)))
            plus=theta
            minus=theta
            plus(j)=plus(j)+h
            minus(j)=minus(j)-h
            call zero_loglike_score(y,x,z,off,model,plus,logp,sp,validp)
            call zero_loglike_score(y,x,z,off,model,minus,logm,sm,validm)
            if (.not. validp .or. .not. validm) return
            hessian(:,j)=-(sp-sm)/(2.0_dp*h)
        end do
        hessian=0.5_dp*(hessian+transpose(hessian))
        call cholesky_lower(hessian,lower,status)
        if (status/=linalg_status_success) return
        cov=0.0_dp
        do j=1,m
            e=0.0_dp
            e(j)=1.0_dp
            call solve_lower(lower,e,intermediate,status)
            if (status/=linalg_status_success) return
            solution=0.0_dp
            do i=m,1,-1
                solution(i)=intermediate(i)
                if (i<m) solution(i)=solution(i)-dot_product(lower(i+1:m,i),solution(i+1:m))
                solution(i)=solution(i)/lower(i,i)
            end do
            cov(:,j)=solution
        end do
        cov=0.5_dp*(cov+transpose(cov))
    end subroutine zero_covariance
    subroutine predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        class(zero_inflated_results), intent(in) :: self !! successful fit
        real(dp), intent(in) :: new_exog(:,:)         !! count predictors (nnew,k) or slopes when intercept added
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation predictors (nnew,q)
        real(dp), optional, intent(in) :: offset(:)   !! new count offsets, length nnew
        real(dp), optional, intent(in) :: exposure(:) !! new positive exposure, length nnew
        real(dp), allocatable, intent(out) :: mu(:)   !! underlying mean
        real(dp), allocatable, intent(out) :: pi(:)   !! structural-zero probability
        real(dp), allocatable :: eta(:),logits(:)
        integer :: n,k,q
        if (self%status/=0) error stop 'zero-inflated prediction: model was not successfully fitted'
        n=size(new_exog,1)
        k=self%n_exog
        q=self%n_infl
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            eta=self%params(q+1)+matmul(new_exog,self%params(q+2:q+k))
        else if (size(new_exog,2)==k) then
            eta=matmul(new_exog,self%params(q+1:q+k))
        else
            error stop 'zero-inflated prediction: incorrect count design columns'
        end if
        if (present(new_exog_infl)) then
            if (size(new_exog_infl,1)/=n .or. size(new_exog_infl,2)/=q) &
                error stop 'zero-inflated prediction: incorrect inflation design shape'
            logits=matmul(new_exog_infl,self%params(1:q))
        else if (self%default_inflation) then
            allocate(logits(n))
            logits=self%params(1)
        else
            error stop 'zero-inflated prediction: new_exog_infl required for nondefault inflation design'
        end if
        if (present(offset)) then
            if (size(offset)/=n) error stop 'zero-inflated prediction: offset length mismatch'
            if (.not. all(ieee_is_finite(offset))) error stop 'zero-inflated prediction: nonfinite offset'
            eta=eta+offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) error stop 'zero-inflated prediction: exposure length mismatch'
            if (.not. all(ieee_is_finite(exposure))) error stop 'zero-inflated prediction: nonfinite exposure'
            if (any(exposure<=0.0_dp)) error stop 'zero-inflated prediction: exposure must be positive'
            eta=eta+log(exposure)
        end if
        if (.not. all(ieee_is_finite(eta)) .or. .not. all(ieee_is_finite(logits))) &
            error stop 'zero-inflated prediction: nonfinite predictors'
        mu=exp(eta)
        pi=logistic_array(logits)
    end subroutine predict_components
    function zero_inflated_predict(self,new_exog,new_exog_infl,offset,exposure) result(pred)
        !! Predict unconditional response mean, not the underlying count-component mean.
        class(zero_inflated_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)         !! count design, nnew rows
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design if not default constant
        real(dp), optional, intent(in) :: offset(:)   !! linear count offset
        real(dp), optional, intent(in) :: exposure(:) !! positive exposures
        real(dp), allocatable :: pred(:)             !! expected overall counts
        real(dp), allocatable :: mu(:),pi(:)
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        pred=(1.0_dp-pi)*mu
    end function zero_inflated_predict
    function zero_inflated_predict_main(self,new_exog,new_exog_infl,offset,exposure) result(pred)
        !! Underlying Poisson/NB2 mean, ignoring structural-zero mixture.
        class(zero_inflated_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)         !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)   !! count log offset
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure
        real(dp), allocatable :: pred(:)             !! count component mean
        real(dp), allocatable :: pi(:)
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,pred,pi)
    end function zero_inflated_predict_main
    function zero_inflated_predict_inflation(self,new_exog,new_exog_infl,offset,exposure) result(pred)
        !! Predict Pr(structural zero); not the same as unconditional Pr(Y=0).
        class(zero_inflated_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)         !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)   !! unused for pi, checked for consistency
        real(dp), optional, intent(in) :: exposure(:) !! unused for pi, checked for consistency
        real(dp), allocatable :: pred(:)             !! structural-zero probabilities
        real(dp), allocatable :: mu(:)
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pred)
    end function zero_inflated_predict_inflation
    function zero_inflated_predict_prob_zero(self,new_exog,new_exog_infl,offset,exposure) result(pred)
        !! Predict total P(Y=0), including zeros from the underlying count law.
        class(zero_inflated_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)         !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)   !! count offset
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure
        real(dp), allocatable :: pred(:)             !! unconditional zero probabilities
        real(dp), allocatable :: mu(:),pi(:)
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        pred=zero_probabilities(mu,pi,self%model,self%alpha)
    end function zero_inflated_predict_prob_zero
    function zero_inflated_variance(self,new_exog,new_exog_infl,offset,exposure) result(pred_var)
        !! Var(Y)=(1-pi)*(mu+(alpha+pi)*mu**2), with alpha=0 for ZIP.
        class(zero_inflated_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)         !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)   !! count offset
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure
        real(dp), allocatable :: pred_var(:)         !! unconditional variance
        real(dp), allocatable :: mu(:),pi(:)
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        pred_var=(1.0_dp-pi)*(mu+(self%alpha+pi)*mu**2)
    end function zero_inflated_variance
    pure elemental real(dp) function zi_base_logpmf(count,mu,model,alpha) result(logp)
        !! Log of the underlying Poisson/NB2 probability, without structural zeros.
        integer, intent(in) :: count             !! nonnegative integer count
        real(dp), intent(in) :: mu              !! count-component conditional mean
        character(len=*), intent(in) :: model   !! 'zip' or 'zinb2'
        real(dp), intent(in) :: alpha           !! NB2 dispersion, positive for zinb2
        real(dp) :: r,lmu,lscale
        logp=ieee_value(0.0_dp,ieee_negative_inf)
        if (count<0) return
        if (mu<=0.0_dp) then
            if (count==0) logp=0.0_dp
            return
        end if
        if (model=='zip') then
            logp=-mu-log_gamma(real(count,dp)+1.0_dp)
            if (count>0) logp=logp+real(count,dp)*log(mu)
        else
            r=1.0_dp/alpha
            lmu=log(mu)
            lscale=softplus(log(alpha)+lmu)  ! log(1+alpha*mu), no product overflow
            logp=log_gamma(real(count,dp)+r)-log_gamma(r) &
                -log_gamma(real(count,dp)+1.0_dp)-r*lscale
            if (count>0) logp=logp+real(count,dp)*(log(alpha)+lmu-lscale)
        end if
    end function zi_base_logpmf
    pure elemental real(dp) function zi_logpmf_single(count,mu,pi,model,alpha) result(logp)
        !! Stable log unconditional probability for one count.
        integer, intent(in) :: count           !! integer count, negative gives -infinity
        real(dp), intent(in) :: mu            !! count-component mean
        real(dp), intent(in) :: pi            !! structural-zero probability
        character(len=*), intent(in) :: model !! zip or zinb2
        real(dp), intent(in) :: alpha         !! NB2 dispersion (zero for ZIP)
        real(dp) :: base
        base=zi_base_logpmf(count,mu,model,alpha)
        if (count<0) then
            logp=ieee_value(0.0_dp,ieee_negative_inf)
        else if (count==0) then
            if (pi<=0.0_dp) then
                logp=base
            else if (pi>=1.0_dp) then
                logp=0.0_dp
            else
                logp=logaddexp(log(pi),log(1.0_dp-pi)+base)
            end if
        else if (pi>=1.0_dp) then
            logp=ieee_value(0.0_dp,ieee_negative_inf)
        else
            logp=log(1.0_dp-pi)+base
        end if
    end function zi_logpmf_single
    pure elemental real(dp) function zi_cdf_single(count,mu,pi,model,alpha) result(p)
        !! Inclusive mixture CDF using regularized gamma or beta functions.
        integer, intent(in) :: count           !! inclusive upper count; negative -> 0
        real(dp), intent(in) :: mu            !! conditional count-component mean
        real(dp), intent(in) :: pi            !! probability of structural zero
        character(len=*), intent(in) :: model !! zip or zinb2
        real(dp), intent(in) :: alpha         !! NB2 dispersion
        real(dp) :: maincdf,beta_p
        p=0.0_dp
        if (count<0) return
        if (mu<=0.0_dp) then
            p=1.0_dp
            return
        end if
        if (model=='zip') then
            ! Q(k+1,mu) = Pr(Poisson(mu) <= k).
            maincdf=gammaincc(real(count,dp)+1.0_dp,mu)
        else
            ! I_p(r,k+1) = Pr(NB(r,p) <= k), p = 1/(1+alpha*mu).
            beta_p=exp(-softplus(log(alpha)+log(mu)))
            maincdf=betainc(1.0_dp/alpha,real(count,dp)+1.0_dp,beta_p)
        end if
        p=max(0.0_dp,min(1.0_dp,pi+(1.0_dp-pi)*maincdf))
    end function zi_cdf_single
    function zero_inflated_predict_prob(self,new_exog,max_count,new_exog_infl,offset,exposure) result(p)
        !! Probability table: p(i,j+1)=Pr(Y_i=j), j=0,...,max_count.
        class(zero_inflated_results), intent(in) :: self  !! fitted ZIP/ZINB
        real(dp), intent(in) :: new_exog(:,:)             !! count design (nnew,k)
        integer, intent(in) :: max_count                 !! highest count to predict; >=0
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! required if nondefault inflation design
        real(dp), optional, intent(in) :: offset(:)      !! new count offset
        real(dp), optional, intent(in) :: exposure(:)    !! positive new count exposure
        real(dp), allocatable :: p(:,:)                 !! (nnew,max_count+1) probabilities
        real(dp), allocatable :: mu(:),pi(:)
        integer :: j,i
        if (max_count<0 .or. max_count==huge(0)) error stop 'predict_prob: max_count out of range'
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        allocate(p(size(mu),max_count+1))
        do j=0,max_count
            do i=1,size(mu)
                p(i,j+1)=exp(zi_logpmf_single(j,mu(i),pi(i),self%model,self%alpha))
            end do
        end do
    end function zero_inflated_predict_prob
    function zero_inflated_logpmf(self,counts,new_exog,new_exog_infl,offset,exposure) result(logp)
        !! Per-observation log probability, counts(i) matched to design row i.
        class(zero_inflated_results), intent(in) :: self  !! fitted model
        integer, intent(in) :: counts(:)                 !! counts per row (nnew), negative -> -infinity
        real(dp), intent(in) :: new_exog(:,:)            !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)     !! linear offset
        real(dp), optional, intent(in) :: exposure(:)   !! positive exposure
        real(dp), allocatable :: logp(:)                !! unconditional log probabilities
        real(dp), allocatable :: mu(:),pi(:)
        integer :: i
        if (size(counts)/=size(new_exog,1)) error stop 'logpmf: count size does not match design rows'
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        allocate(logp(size(counts)))
        do i=1,size(counts)
            logp(i)=zi_logpmf_single(counts(i),mu(i),pi(i),self%model,self%alpha)
        end do
    end function zero_inflated_logpmf
    function zero_inflated_pmf(self,counts,new_exog,new_exog_infl,offset,exposure) result(p)
        !! Unconditional probability for each observed/queried integer count.
        class(zero_inflated_results), intent(in) :: self !! fitted model
        integer, intent(in) :: counts(:)                !! count per row
        real(dp), intent(in) :: new_exog(:,:)           !! count design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)    !! offset
        real(dp), optional, intent(in) :: exposure(:)  !! exposure
        real(dp), allocatable :: p(:)                  !! probabilities
        p=exp(self%logpmf(counts,new_exog,new_exog_infl,offset,exposure))
    end function zero_inflated_pmf
    function zero_inflated_cdf(self,counts,new_exog,new_exog_infl,offset,exposure) result(p)
        !! Unconditional inclusive CDF Pr(Y_i <= counts(i)).
        class(zero_inflated_results), intent(in) :: self !! fitted model
        integer, intent(in) :: counts(:)                !! inclusive upper counts; negative -> zero
        real(dp), intent(in) :: new_exog(:,:)           !! count design (nnew,k)
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design
        real(dp), optional, intent(in) :: offset(:)    !! linear offset
        real(dp), optional, intent(in) :: exposure(:)  !! positive exposure
        real(dp), allocatable :: p(:)                  !! CDF values
        real(dp), allocatable :: mu(:),pi(:)
        integer :: i
        if (size(counts)/=size(new_exog,1)) error stop 'cdf: count size does not match design rows'
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        allocate(p(size(counts)))
        do i=1,size(counts)
            p(i)=zi_cdf_single(counts(i),mu(i),pi(i),self%model,self%alpha)
        end do
    end function zero_inflated_cdf
    function zero_inflated_diagnose(self,y,uniforms,new_exog,new_exog_infl,offset,exposure) result(d)
        !! Predictive diagnostics; no significance test of zero inflation is implied.
        !! Supply 0<uniforms(i)<1 to obtain reproducible Dunn-Smyth quantile residuals.
        class(zero_inflated_results), intent(in) :: self  !! fitted model
        real(dp), intent(in) :: y(:)                    !! observed nonnegative integer-valued counts
        real(dp), optional, intent(in) :: uniforms(:)   !! fixed independent U(0,1) jitter per observation
        real(dp), optional, intent(in) :: new_exog(:,:) !! predictors; absent -> stored training predictions
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design on new data
        real(dp), optional, intent(in) :: offset(:)     !! new count offset
        real(dp), optional, intent(in) :: exposure(:)   !! new positive exposure
        type(zero_inflated_diagnostics) :: d            !! per-row and aggregate diagnostics
        real(dp), allocatable :: mu(:),pi(:),mean(:),v(:)
        real(dp) :: pv,low,up,pit,zero_var
        integer :: n,i,k
        n=size(y)
        d%nobs=n
        if (self%status/=0) then
            d%message='Model was not successfully fitted'
            return
        end if
        if (n<1 .or. .not. all(ieee_is_finite(y))) then
            d%message='Need finite nonempty observed counts'
            return
        end if
        if (any(y<0.0_dp) .or. any(y/=anint(y)) .or. any(y>real(huge(0)/2,dp))) then
            d%message='Observed responses must be nonnegative integer-valued counts'
            return
        end if
        if (present(uniforms)) then
            if (size(uniforms)/=n) then
                d%message='Uniforms must have one value per observation'
                return
            end if
            if (.not. all(ieee_is_finite(uniforms))) then
                d%message='Uniforms must be finite and strictly between zero and one'
                return
            end if
            if (any(uniforms<=0.0_dp) .or. any(uniforms>=1.0_dp)) then
                d%message='Uniforms must be strictly between zero and one'
                return
            end if
        end if
        if (present(new_exog)) then
            if (size(new_exog,1)/=n) then
                d%message='Number of rows in new_exog does not match y'
                return
            end if
            call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        else
            if (present(new_exog_infl) .or. present(offset) .or. present(exposure)) then
                d%message='new_exog required if supplying inflation design, offset, or exposure'
                return
            end if
            if (.not. allocated(self%main_mean) .or. .not. allocated(self%inflation_prob)) then
                d%message='No stored in-sample predictions'
                return
            end if
            if (size(self%main_mean)/=n) then
                d%message='Response length differs from training sample; supply new_exog'
                return
            end if
            mu=self%main_mean
            pi=self%inflation_prob
        end if
        allocate(d%pearson_resid(n),d%logpmf(n),d%prob_zero(n), &
            d%pit_lower(n),d%pit_upper(n))
        if (present(uniforms)) allocate(d%quantile_resid(n))
        mean=(1.0_dp-pi)*mu
        v=(1.0_dp-pi)*(mu+(self%alpha+pi)*mu**2)
        if (.not. all(ieee_is_finite(v)) .or. any(v<=0.0_dp)) then
            d%message='Nonpositive or nonfinite conditional variance'
            return
        end if
        d%pearson_resid=(y-mean)/sqrt(v)
        d%prob_zero=zero_probabilities(mu,pi,self%model,self%alpha)
        do i=1,n
            k=int(y(i))
            d%logpmf(i)=zi_logpmf_single(k,mu(i),pi(i),self%model,self%alpha)
            low=zi_cdf_single(k-1,mu(i),pi(i),self%model,self%alpha)
            pv=exp(d%logpmf(i))
            up=zi_cdf_single(k,mu(i),pi(i),self%model,self%alpha)
            d%pit_lower(i)=low
            d%pit_upper(i)=up
            if (present(uniforms)) then
                pit=low+uniforms(i)*pv
                ! Floating-point CDF endpoints can round to 0 or 1 in extreme tails.
                pit=max(tiny(1.0_dp),min(1.0_dp-epsilon(1.0_dp)/2.0_dp,pit))
                d%quantile_resid(i)=normal_ppf(pit)
            end if
        end do
        if (.not. all(ieee_is_finite(d%logpmf))) then
            d%message='Nonfinite observed log probabilities'
            return
        end if
        if (present(uniforms)) then
            if (.not. all(ieee_is_finite(d%quantile_resid))) then
                d%message='Nonfinite randomized quantile residuals'
                return
            end if
        end if
        d%pearson_chi2=sum(d%pearson_resid**2)
        d%mean_log_score=sum(d%logpmf)/real(n,dp)
        d%observed_zero_rate=real(count(y==0.0_dp),dp)/real(n,dp)
        d%expected_zero_rate=sum(d%prob_zero)/real(n,dp)
        zero_var=sum(d%prob_zero*(1.0_dp-d%prob_zero))
        if (zero_var>0.0_dp) then
            d%zero_count_z=(real(count(y==0.0_dp),dp)-sum(d%prob_zero))/sqrt(zero_var)
        end if
        d%status=0
        d%message='OK'
    end function zero_inflated_diagnose
    function zero_inflated_joint_marginal_effects(self,new_exog,new_exog_infl,count_columns,gate_columns, &
        offset,exposure,confidence_level) result(eff)
        !! Total effect of changing the SAME covariate in count and gate designs.
        !! count_columns(j) and gate_columns(j) identify matched 1-based columns;
        !! neither intercepts nor offset/exposure are changed automatically.
        class(zero_inflated_results), intent(in) :: self       !! successful fitted count model
        real(dp), intent(in) :: new_exog(:,:)       !! count prediction design
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! gate design (default fitted convention)
        integer, intent(in) :: count_columns(:)     !! 1-based count columns of shared covariates
        integer, intent(in) :: gate_columns(:)      !! 1-based gate columns of same covariates
        real(dp), optional, intent(in) :: offset(:)  !! count log-offset; held fixed for effects
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure; held fixed for effects
        real(dp), optional, intent(in) :: confidence_level !! two-sided Wald CI level (default 0.95)
        type(count_marginal_effects) :: eff           !! partial and combined effects and inference
        eff=zero_inflated_marginal_effects(self,new_exog,new_exog_infl,offset,exposure,confidence_level, &
            count_columns,gate_columns)
    end function zero_inflated_joint_marginal_effects
    function zero_inflated_marginal_effects(self,new_exog,new_exog_infl,offset,exposure,confidence_level, &
        joint_count_columns,joint_gate_columns) result(eff)
        !! Partial effects, pointwise/average delta-method SEs, and two-sided Wald CIs.
        !! Confidence calculations include all count, gate and dispersion parameters.
        class(zero_inflated_results), intent(in) :: self             !! successful fitted count model
        real(dp), intent(in) :: new_exog(:,:)          !! count prediction design (n,k)
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! zero/inflation prediction design
        real(dp), optional, intent(in) :: offset(:)    !! new prediction log-offset
        real(dp), optional, intent(in) :: exposure(:)  !! new positive exposure
        real(dp), optional, intent(in) :: confidence_level !! interval coverage, default 0.95
        integer, optional, intent(in) :: joint_count_columns(:) !! count design columns shared with gate
        integer, optional, intent(in) :: joint_gate_columns(:) !! corresponding gate design columns
        type(count_marginal_effects) :: eff,plus,minus
        type(zero_inflated_results) :: pert
        real(dp), allocatable :: jc(:,:,:),jg(:,:,:)
        real(dp) :: h,pj
        integer :: n,k,q,m,j
        eff=zero_inflated_marginal_point(self,new_exog,new_exog_infl,offset,exposure)
        n=size(eff%mean)
        k=size(eff%ame_count)
        q=size(eff%ame_gate)
        m=size(self%params)
        allocate(jc(n,k,m),jg(n,q,m))
        do j=1,m
            pj=self%params(j)
            h=1.0e-5_dp*max(1.0_dp,abs(pj))
            ! Reported dispersion parameters are positive, not their internal logs.
            if (self%model=='zinb2' .and. j==m) h=min(h,0.4_dp*pj)
            pert=self
            pert%params(j)=pj+h
            if (self%model=='zinb2' .and. j==m) pert%alpha=pert%params(j)
            plus=zero_inflated_marginal_point(pert,new_exog,new_exog_infl,offset,exposure)
            pert%params(j)=pj-h
            if (self%model=='zinb2' .and. j==m) pert%alpha=pert%params(j)
            minus=zero_inflated_marginal_point(pert,new_exog,new_exog_infl,offset,exposure)
            jc(:,:,j)=(plus%dmean_dx_count-minus%dmean_dx_count)/(2.0_dp*h)
            jg(:,:,j)=(plus%dmean_dx_gate-minus%dmean_dx_gate)/(2.0_dp*h)
        end do
        call add_count_marginal_inference(eff,self%cov_params,jc,jg,confidence_level, &
            joint_count_columns,joint_gate_columns,df_inference=self%df_inference)
    end function zero_inflated_marginal_effects
    function zero_inflated_marginal_point(self,new_exog,new_exog_infl,offset,exposure) result(eff)
        !! Partial derivatives of unconditional E[Y]=(1-pi)*mu with respect to each design.
        !! For an added intercept use its full design coordinate, not a combined covariate effect.
        class(zero_inflated_results), intent(in) :: self !! successfully fitted ZIP/ZINB model
        real(dp), intent(in) :: new_exog(:,:)           !! count design n by k (or slopes if auto intercept)
        real(dp), optional, intent(in) :: new_exog_infl(:,:) !! inflation design n by q
        real(dp), optional, intent(in) :: offset(:)    !! new count offset
        real(dp), optional, intent(in) :: exposure(:)  !! positive exposure
        type(count_marginal_effects) :: eff             !! pointwise and average partial effects
        real(dp), allocatable :: mu(:),pi(:)
        integer :: i,k,q,n
        call predict_components(self,new_exog,new_exog_infl,offset,exposure,mu,pi)
        n=size(mu)
        if (n==0) error stop 'marginal_effects: at least one row required'
        k=self%n_exog
        q=self%n_infl
        allocate(eff%dmean_dx_count(n,k),eff%dmean_dx_gate(n,q))
        eff%mean=(1.0_dp-pi)*mu
        eff%dmean_deta_count=eff%mean
        eff%dmean_deta_gate=-mu*pi*(1.0_dp-pi)
        do i=1,k
            eff%dmean_dx_count(:,i)=eff%dmean_deta_count*self%params(q+i)
        end do
        do i=1,q
            eff%dmean_dx_gate(:,i)=eff%dmean_deta_gate*self%params(i)
        end do
        eff%ame_count=sum(eff%dmean_dx_count,dim=1)/real(n,dp)
        eff%ame_gate=sum(eff%dmean_dx_gate,dim=1)/real(n,dp)
    end function zero_inflated_marginal_point
    function zero_inflated_wild_bootstrap(self,n_reps,seed,confidence_level,simultaneous,null_value) result(boot)
        !! Fast one-way cluster score-multiplier inference for fitted coefficients.
        !! Does not refit under the null; unsuitable as a substitute for a restricted bootstrap.
        class(zero_inflated_results), intent(in) :: self             !! fitted count model
        integer, optional, intent(in) :: n_reps       !! default 999
        integer, optional, intent(in) :: seed         !! deterministic local RNG seed
        real(dp), optional, intent(in) :: confidence_level !! two-sided coverage
        logical, optional, intent(in) :: simultaneous !! max-|t*| joint bands
        real(dp), optional, intent(in) :: null_value(:) !! coefficient null vector, default zero
        type(count_wild_bootstrap_results) :: boot    !! bootstrap p-values/CI results
        real(dp), allocatable :: identity(:,:)
        integer :: i,p
        if (self%cov_type/='cluster' .or. self%status/=0) then
            boot%message='wild_bootstrap requires successful cov_type=cluster (one-way) fit'
            return
        end if
        if (.not. allocated(self%cluster_ids) .or. .not. allocated(self%score_obs)) then
            boot%message='wild_bootstrap: stored observation scores or groups unavailable'
            return
        end if
        p=size(self%params)
        allocate(identity(p,p))
        identity=0.0_dp
        do i=1,p
            identity(i,i)=1.0_dp
        end do
        boot=count_wild_cluster_bootstrap(self%params,identity,self%cov_params_nonrobust, &
            self%score_obs,self%cluster_ids,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
            cluster_correction=self%cluster_correction,simultaneous=simultaneous,null_value=null_value)
    end function zero_inflated_wild_bootstrap

    function zero_inflated_restricted_wild_bootstrap(self,parameter_index,null_value, &
        n_reps,seed,confidence_level,max_iter,tol,statistic, &
        checkpoint_file,resume_checkpoint,checkpoint_every) result(boot)
        !! Null-constrained one-way wild-gradient bootstrap with NONLINEAR MLE refitting.
        !! The fast wild_bootstrap() method remains unchanged; this method is distinct.
        class(zero_inflated_results), intent(in) :: self !! successful one-way cluster fit
        integer, intent(in) :: parameter_index  !! 1-based position in self%params
        real(dp), optional, intent(in) :: null_value !! tested value on reported scale, default zero
        integer, optional, intent(in) :: n_reps !! bootstrap refits, default 199
        integer, optional, intent(in) :: seed   !! deterministic Park-Miller RNG seed
        real(dp), optional, intent(in) :: confidence_level !! empirical critical quantile
        integer, optional, intent(in) :: max_iter !! per-refit BFGS step cap
        real(dp), optional, intent(in) :: tol !! per-refit free-score tolerance
        character(len=*), optional, intent(in) :: statistic !! score (default) or coefficient
        character(len=*), optional, intent(in) :: checkpoint_file !! durable two-slot checkpoint base path
        logical, optional, intent(in) :: resume_checkpoint !! resume already recorded cluster refits
        integer, optional, intent(in) :: checkpoint_every !! save after this many attempted refits
        type(count_restricted_wild_results) :: boot !! result with null-specific p value
        real(dp), allocatable :: initial(:),cache_context(:)
        real(dp) :: target
        logical :: log_dispersion
        integer :: p
        if (self%status/=0 .or. self%cov_type/='cluster') then
            boot%message='restricted_wild_bootstrap requires a successful one-way cluster fit'
            return
        end if
        if (.not. allocated(self%bootstrap_y)) then
            boot%message='restricted_wild_bootstrap: original fitted data unavailable'
            return
        end if
        p=size(self%params)
        if (parameter_index<1 .or. parameter_index>p) then
            boot%message='restricted_wild_bootstrap: parameter_index outside fitted vector'
            return
        end if
        target=0.0_dp
        if (present(null_value)) target=null_value
        if (.not. ieee_is_finite(target)) then
            boot%message='restricted_wild_bootstrap: nonfinite null_value'
            return
        end if
        log_dispersion=self%model=='zinb2' .and. parameter_index==p
        if (log_dispersion) then
            if (target<=0.0_dp) then
                boot%message='restricted_wild_bootstrap: NB2 alpha null must be positive'
                return
            end if
            target=log(target)
        end if
        initial=self%params
        if (self%model=='zinb2') initial(p)=log(self%alpha)
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
            boot=count_restricted_wild_refit(initial,parameter_index,target,log_dispersion, &
                self%cluster_ids,likelihood,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,statistic=statistic,observed_se=self%bse(parameter_index), &
                checkpoint_file=checkpoint_file,resume_checkpoint=resume_checkpoint, &
                checkpoint_every=checkpoint_every,checkpoint_context=cache_context, &
                checkpoint_y=self%bootstrap_y)
        else
            boot=count_restricted_wild_refit(initial,parameter_index,target,log_dispersion, &
                self%cluster_ids,likelihood,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,statistic=statistic,observed_se=self%bse(parameter_index))
        end if
        if (allocated(boot%restricted_params)) then
            if (self%model=='zinb2' .and. parameter_index/=p) &
                boot%restricted_params(p)=exp(boot%restricted_params(p))
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:) !! internal coefficients
            real(dp), intent(out) :: ll       !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! sample analytic score
            logical, intent(out) :: valid     !! finite likelihood and score
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p analytic scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! observation log likelihoods
            call zero_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function zero_inflated_restricted_wild_bootstrap
    function zero_inflated_restricted_wild_confidence_set(self,parameter_index,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,boundary_tol,max_refinements, &
        checkpoint_file,resume_checkpoint,checkpoint_every) result(ci)
        !! Grid-invert the restricted one-way wild-weighted null test.
        !! Boundary brackets indicate grid resolution, NOT exact confidence limits.
        class(zero_inflated_results), intent(in) :: self  !! successful one-way clustered fit
        integer, intent(in) :: parameter_index           !! index in params (1 based)
        real(dp), intent(in) :: null_grid(:)             !! sorted tested parameter values (reported scale)
        integer, optional, intent(in) :: n_reps          !! draws per null; defaults to 199
        integer, optional, intent(in) :: seed            !! shared seed for each null
        real(dp), optional, intent(in) :: confidence_level !! desired level; defaults to 0.95
        integer, optional, intent(in) :: max_iter        !! nonlinear refit iteration cap
        real(dp), optional, intent(in) :: tol            !! gradient tolerance
        character(len=*), optional, intent(in) :: statistic !! score, coefficient, or studentized
        real(dp), optional, intent(in) :: boundary_tol !! target refined boundary width, reported units
        integer, optional, intent(in) :: max_refinements !! max adaptive bisection rounds
        character(len=*), optional, intent(in) :: checkpoint_file !! per-null durable caches for full grid
        logical, optional, intent(in) :: resume_checkpoint !! rebuild inversion from saved null draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between checkpoint writes
        type(count_bootstrap_confidence_set) :: ci      !! grid acceptance and boundaries
        real(dp), allocatable :: initial(:),cache_context(:)
        integer :: p
        logical :: log_dispersion
        if (self%status/=0 .or. self%cov_type/='cluster') then
            ci%message='restricted_wild_confidence_set requires successful one-way cluster fit'
            return
        end if
        if (.not. allocated(self%bootstrap_y)) then
            ci%message='restricted_wild_confidence_set: original fitted data unavailable'
            return
        end if
        p=size(self%params)
        if (parameter_index<1 .or. parameter_index>p) then
            ci%message='restricted_wild_confidence_set: parameter index out of range'
            return
        end if
        log_dispersion=self%model=='zinb2' .and. parameter_index==p
        initial=self%params
        if (self%model=='zinb2') initial(p)=log(self%alpha)
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
            ci=count_invert_restricted_wild(initial,parameter_index,log_dispersion, &
                self%cluster_ids,likelihood,null_grid,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,statistic=statistic,observed_se=self%bse(parameter_index), &
                boundary_tol=boundary_tol,max_refinements=max_refinements, &
                checkpoint_file=checkpoint_file,resume_checkpoint=resume_checkpoint, &
                checkpoint_every=checkpoint_every,checkpoint_context=cache_context,checkpoint_y=self%bootstrap_y)
        else
            ci=count_invert_restricted_wild(initial,parameter_index,log_dispersion, &
                self%cluster_ids,likelihood,null_grid,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,statistic=statistic,observed_se=self%bse(parameter_index), &
                boundary_tol=boundary_tol,max_refinements=max_refinements)
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:) !! internal coefficients
            real(dp), intent(out) :: ll       !! sample log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! analytic sample score
            logical, intent(out) :: valid     !! finite objective and score
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! individual scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! log likelihood per row
            call zero_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function zero_inflated_restricted_wild_confidence_set

    function zero_inflated_parametric_lr_bootstrap(self,parameter_index,null_value, &
        n_reps,seed,confidence_level,max_iter,tol,checkpoint_file,resume_checkpoint,checkpoint_every) result(boot)
        !! Null parametric LR bootstrap with independently simulated ZIP/ZINB counts.
        !! No clustering is assumed: synthetic responses are independent by row.
        class(zero_inflated_results), intent(in) :: self !! successful fitted model
        integer, intent(in) :: parameter_index         !! tested parameter position, 1-based
        real(dp), optional, intent(in) :: null_value  !! null on reported scale; default zero
        integer, optional, intent(in) :: n_reps        !! synthetic samples, default 199
        integer, optional, intent(in) :: seed          !! deterministic Park-Miller RNG seed
        real(dp), optional, intent(in) :: confidence_level !! LR null quantile level
        integer, optional, intent(in) :: max_iter      !! constrained and full BFGS cap
        real(dp), optional, intent(in) :: tol           !! score gradient convergence tolerance
        character(len=*), optional, intent(in) :: checkpoint_file !! durable checkpoint base path
        logical, optional, intent(in) :: resume_checkpoint !! resume a matching saved run
        integer, optional, intent(in) :: checkpoint_every !! draws between durable checkpoint writes
        type(count_parametric_lr_results) :: boot     !! simulated likelihood-ratio null inference
        real(dp), allocatable :: initial(:),cache_context(:)
        real(dp) :: target
        logical :: log_dispersion
        integer :: p
        if (self%status/=0 .or. .not. allocated(self%bootstrap_y)) then
            boot%message='parametric_lr_bootstrap requires a successful fit with stored data'
            return
        end if
        p=size(self%params)
        if (parameter_index<1 .or. parameter_index>p) then
            boot%message='parametric_lr_bootstrap: parameter index out of range'
            return
        end if
        target=0.0_dp
        if (present(null_value)) target=null_value
        if (.not. ieee_is_finite(target)) then
            boot%message='parametric_lr_bootstrap: null must be finite'
            return
        end if
        log_dispersion=self%model=='zinb2' .and. parameter_index==p
        if (log_dispersion) then
            if (target<=0.0_dp) then
                boot%message='parametric_lr_bootstrap: dispersion null must be positive'
                return
            end if
            target=log(target)
        end if
        initial=self%params
        if (self%model=='zinb2') initial(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            boot%message='Checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
        end if
        if (present(checkpoint_file)) then
            boot=count_parametric_lr_refit(initial,parameter_index,target,log_dispersion,self%bootstrap_y, &
                likelihood,simulate,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,checkpoint_file=checkpoint_file, &
                resume_checkpoint=resume_checkpoint,checkpoint_every=checkpoint_every, &
                checkpoint_context=cache_context)
        else
            boot=count_parametric_lr_refit(initial,parameter_index,target,log_dispersion,self%bootstrap_y, &
                likelihood,simulate,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol)
        end if
        if (allocated(boot%restricted_params)) then
            if (self%model=='zinb2' .and. parameter_index/=p) &
                boot%restricted_params(p)=exp(boot%restricted_params(p))
        end if
    contains
        subroutine likelihood(y,theta,ll,score,valid)
            real(dp), intent(in) :: y(:)               !! original or generated response
            real(dp), intent(in) :: theta(:)           !! trial internal parameters
            real(dp), intent(out) :: ll                !! joint log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! analytic total score
            logical, intent(out) :: valid              !! finite objective and gradient
            call zero_loglike_score(y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid)
        end subroutine likelihood
        subroutine simulate(theta,rng,y,valid)
            real(dp), intent(in) :: theta(:)           !! null parameters, internal scale
            integer, intent(inout) :: rng              !! deterministic evolving PRNG state
            real(dp), allocatable, intent(out) :: y(:) !! synthetic count observations
            logical, intent(out) :: valid              !! true if simulation succeeded
            call count_simulate_model(theta,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,.false.,rng,y,valid)
        end subroutine simulate
    end function zero_inflated_parametric_lr_bootstrap

    function zero_inflated_parametric_lr_confidence_set(self,parameter_index,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,boundary_tol,max_refinements, &
        adaptive_reps,max_reps,batch_reps,mc_sequence,mc_error_rate,mc_control, &
        certification_aware,max_total_reps,checkpoint_file,resume_checkpoint) result(ci)
        !! Invert synthetic-response LR tests, adaptively refining acceptance boundaries.
        class(zero_inflated_results), intent(in) :: self  !! existing successful fit
        integer, intent(in) :: parameter_index         !! 1-based reported parameter index
        real(dp), intent(in) :: null_grid(:)           !! nulls on reported parameter scale
        integer, optional, intent(in) :: n_reps        !! simulations at each null point
        integer, optional, intent(in) :: seed          !! reproducible null-specific streams when simultaneous
        real(dp), optional, intent(in) :: confidence_level !! nominal confidence level
        integer, optional, intent(in) :: max_iter      !! constrained/unconstrained optimizer cap
        real(dp), optional, intent(in) :: tol          !! convergence tolerance
        real(dp), optional, intent(in) :: boundary_tol !! requested boundary resolution
        integer, optional, intent(in) :: max_refinements !! maximum adaptive midpoint rounds
        logical, optional, intent(in) :: adaptive_reps !! enable sequential simulated-data allocation
        integer, optional, intent(in) :: max_reps       !! attempted simulations cap per tested null
        integer, optional, intent(in) :: batch_reps     !! incremental simulated counts per check
        character(len=*), optional, intent(in) :: mc_sequence !! beta_mixture (default) or hoeffding
        real(dp), optional, intent(in) :: mc_error_rate !! pointwise or familywise risk, default 0.05
        character(len=*), optional, intent(in) :: mc_control !! pointwise (default) or simultaneous
        logical, optional, intent(in) :: certification_aware !! refine only certified boundaries
        integer, optional, intent(in) :: max_total_reps !! global attempted-simulation cap across nulls
        character(len=*), optional, intent(in) :: checkpoint_file !! two-slot full adaptive confidence-set state
        logical, optional, intent(in) :: resume_checkpoint !! resume a saved grid and its per-null RNG streams
        type(count_bootstrap_confidence_set) :: ci    !! grid results, brackets, MC uncertainty
        real(dp), allocatable :: initial(:),cache_context(:)
        logical :: log_dispersion
        integer :: p
        ci%test_method='parametric_lr'
        if (self%status/=0 .or. .not. allocated(self%bootstrap_y)) then
            ci%message='parametric_lr_confidence_set requires successful stored fit'
            return
        end if
        p=size(self%params)
        if (parameter_index<1 .or. parameter_index>p) then
            ci%message='parametric_lr_confidence_set: parameter index out of range'
            return
        end if
        log_dispersion=self%model=='zinb2' .and. parameter_index==p
        initial=self%params
        if (self%model=='zinb2') initial(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. present(resume_checkpoint)) then
            ci%message='CI checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
            ci=count_invert_parametric_lr(initial,parameter_index,log_dispersion,self%bootstrap_y, &
                likelihood,simulate,null_grid,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
                max_iter=max_iter,tol=tol,boundary_tol=boundary_tol,max_refinements=max_refinements, &
                adaptive_reps=adaptive_reps,max_reps=max_reps,batch_reps=batch_reps, &
                mc_sequence=mc_sequence,mc_error_rate=mc_error_rate,mc_control=mc_control, &
                certification_aware=certification_aware,max_total_reps=max_total_reps, &
                checkpoint_file=checkpoint_file,resume_checkpoint=resume_checkpoint, &
                checkpoint_context=cache_context)
        else
        ci=count_invert_parametric_lr(initial,parameter_index,log_dispersion,self%bootstrap_y, &
            likelihood,simulate,null_grid,n_reps=n_reps,seed=seed,confidence_level=confidence_level, &
            max_iter=max_iter,tol=tol,boundary_tol=boundary_tol,max_refinements=max_refinements, &
            adaptive_reps=adaptive_reps,max_reps=max_reps,batch_reps=batch_reps, &
            mc_sequence=mc_sequence,mc_error_rate=mc_error_rate,mc_control=mc_control, &
            certification_aware=certification_aware,max_total_reps=max_total_reps)
        end if
    contains
        subroutine likelihood(y,theta,ll,score,valid)
            real(dp), intent(in) :: y(:)                 !! observed or synthetic response
            real(dp), intent(in) :: theta(:)             !! internal model coefficients
            real(dp), intent(out) :: ll                  !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! analytic score vector
            logical, intent(out) :: valid                !! finite objective and gradient
            call zero_loglike_score(y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid)
        end subroutine likelihood
        subroutine simulate(theta,rng,y,valid)
            real(dp), intent(in) :: theta(:)             !! null model parameters
            integer, intent(inout) :: rng                !! local deterministic RNG
            real(dp), allocatable, intent(out) :: y(:)   !! simulated integer count responses
            logical, intent(out) :: valid                !! success flag
            call count_simulate_model(theta,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,.false.,rng,y,valid)
        end subroutine simulate
    end function zero_inflated_parametric_lr_confidence_set
    function zero_inflated_joint_wald_test(self,restriction,target) result(test)
        !! Wald H0: R*params=target on the PUBLIC reported parameter scale.
        class(zero_inflated_results), intent(in) :: self !! fitted ZIP/ZINB2 model
        real(dp), intent(in) :: restriction(:,:) !! q by p contrasts
        real(dp), intent(in) :: target(:) !! q null vector
        type(count_joint_wald_results) :: test !! Wald statistic and chi-square/approximate F reference
        if (self%status/=0) then
            test%message='Joint Wald test requires a successful model fit'
            return
        end if
        test=count_joint_wald_test(self%params,self%cov_params,restriction,target,self%df_inference)
    end function zero_inflated_joint_wald_test

    function zero_inflated_joint_restricted_wild_bootstrap(self,restriction,target, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every) result(test)
        !! Refit R*beta=r under one-way cluster wild weights.  Restrictions
        !! involving alpha are not linear on the optimizer's log-alpha scale.
        class(zero_inflated_results), intent(in) :: self !! fitted one-way clustered model
        real(dp), intent(in) :: restriction(:,:)     !! q by p reported-scale coefficients
        real(dp), intent(in) :: target(:)            !! q null values
        integer, optional, intent(in) :: n_reps      !! bootstrap refits, default 199
        integer, optional, intent(in) :: seed        !! deterministic Park-Miller seed
        real(dp), optional, intent(in) :: confidence_level !! region coverage, default .95
        integer, optional, intent(in) :: max_iter    !! nonlinear refit cap
        character(len=*), optional, intent(in) :: statistic !! fixed (default) or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! durable two-slot cache prefix
        logical, optional, intent(in) :: resume_checkpoint !! reuse earlier attempted draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between saves
        real(dp), optional, intent(in) :: tol        !! projected-score tolerance
        type(count_joint_wild_results) :: test      !! null-inverted Wald inference
        real(dp), allocatable :: start(:),cache_context(:)
        integer :: p
        if (self%status/=0 .or. self%cov_type/='cluster') then
            test%message='Joint wild bootstrap requires a successful one-way cluster fit'
            return
        end if
        if (.not.allocated(self%bootstrap_y) .or. .not.allocated(self%cluster_ids)) then
            test%message='Joint wild bootstrap: stored count responses or clusters missing'
            return
        end if
        p=size(self%params)
        if (size(restriction,2)/=p) then
            test%message='Joint wild bootstrap: wrong number of restriction columns'
            return
        end if
        if (self%model=='zinb2') then
            if (any(abs(restriction(:,p))>1.0e-14_dp)) then
                test%message='Joint wild bootstrap: restrictions on NB2 alpha are not supported'
                return
            end if
        end if
        start=self%params
        if (self%model=='zinb2') start(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            test%message='Joint bootstrap checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
            test=count_joint_wild_refit(start,self%cov_params,restriction,target,self%cluster_ids,likelihood, &
                n_reps=n_reps,seed=seed,confidence_level=confidence_level,max_iter=max_iter,tol=tol, &
                statistic=statistic,checkpoint_file=checkpoint_file,resume_checkpoint=resume_checkpoint, &
                checkpoint_every=checkpoint_every,checkpoint_context=cache_context,checkpoint_y=self%bootstrap_y)
        else
        test=count_joint_wild_refit(start,self%cov_params,restriction,target,self%cluster_ids,likelihood, &
            n_reps=n_reps,seed=seed,confidence_level=confidence_level,max_iter=max_iter,tol=tol, &
            statistic=statistic)
        end if
        if (allocated(test%restricted_params)) then
            if (self%model=='zinb2') test%restricted_params(p)=exp(test%restricted_params(p))
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:)               !! internal count coefficients
            real(dp), intent(out) :: ll                     !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:)  !! analytic total score
            logical, intent(out) :: valid                   !! admissible parameter vector
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:)      !! n log likelihoods
            call zero_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function zero_inflated_joint_restricted_wild_bootstrap

    function zero_inflated_joint_wild_confidence_region(self,restriction,targets, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every,adaptive_reps,max_reps,batch_reps, &
        mc_control,mc_error_rate,edges,max_refinements,boundary_tol,max_total_reps) result(region)
        !! Test each COLUMN of targets; accepted candidates approximate a region.
        class(zero_inflated_results), intent(in) :: self   !! fitted one-way cluster model
        real(dp), intent(in) :: restriction(:,:)           !! q by p contrast matrix
        real(dp), intent(in) :: targets(:,:)                !! q by m nulls
        integer, optional, intent(in) :: n_reps            !! draws for each null
        integer, optional, intent(in) :: seed              !! RNG seed, common across nulls
        real(dp), optional, intent(in) :: confidence_level !! nominal region level
        integer, optional, intent(in) :: max_iter          !! refit iteration cap
        character(len=*), optional, intent(in) :: statistic !! fixed (default) or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! durable two-slot cache prefix
        logical, optional, intent(in) :: resume_checkpoint !! reuse earlier attempted draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between saves
        real(dp), optional, intent(in) :: tol              !! convergence tolerance
        logical, optional, intent(in) :: adaptive_reps !! enable adaptive batched draws
        integer, optional, intent(in) :: max_reps !! per-null attempted-draw ceiling
        integer, optional, intent(in) :: batch_reps !! additional attempts in each batch
        character(len=*), optional, intent(in) :: mc_control !! simultaneous or pointwise CS
        real(dp), optional, intent(in) :: mc_error_rate !! global MC error budget
        integer, optional, intent(in) :: edges(:,:) !! (2,E), initial candidate adjacency
        integer, optional, intent(in) :: max_refinements !! certified-edge midpoint cap
        real(dp), optional, intent(in) :: boundary_tol !! minimum edge length to bisect
        integer, optional, intent(in) :: max_total_reps !! all-null global attempted-draw cap
        type(count_joint_region_results) :: region       !! candidate-wise membership
        real(dp), allocatable :: start(:),cache_context(:)
        integer :: p
        if (self%status/=0 .or. self%cov_type/='cluster') then
            region%message='Joint wild confidence region requires successful one-way cluster fit'
            return
        end if
        p=size(self%params)
        if (size(restriction,2)/=p) then
            region%message='Joint confidence region: wrong number of contrast columns'
            return
        end if
        if (self%model=='zinb2') then
            if (any(abs(restriction(:,p))>1.0e-14_dp)) then
                region%message='Joint confidence region: NB2 dispersion restriction not supported'
                return
            end if
        end if
        start=self%params
        if (self%model=='zinb2') start(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            region%message='Joint region checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(2,1,self%model=='zinb2'),dp), &
                real(size(self%bootstrap_x,1),dp),real(size(self%bootstrap_x,2),dp), &
                real(size(self%bootstrap_gate,2),dp), &
                reshape(self%bootstrap_x,[size(self%bootstrap_x)]), &
                reshape(self%bootstrap_gate,[size(self%bootstrap_gate)]),self%bootstrap_offset]
            region=count_joint_invert_wild(start,self%cov_params,restriction,targets,self%cluster_ids,likelihood, &
                n_reps=n_reps,seed=seed,confidence_level=confidence_level,max_iter=max_iter,tol=tol, &
                statistic=statistic,checkpoint_file=checkpoint_file,resume_checkpoint=resume_checkpoint, &
                checkpoint_every=checkpoint_every,checkpoint_context=cache_context,checkpoint_y=self%bootstrap_y, &
                adaptive_reps=adaptive_reps,max_reps=max_reps,batch_reps=batch_reps, &
                mc_control=mc_control,mc_error_rate=mc_error_rate,edges=edges, &
                max_refinements=max_refinements,boundary_tol=boundary_tol,max_total_reps=max_total_reps)
        else
        region=count_joint_invert_wild(start,self%cov_params,restriction,targets,self%cluster_ids,likelihood, &
            n_reps=n_reps,seed=seed,confidence_level=confidence_level,max_iter=max_iter,tol=tol, &
            statistic=statistic,adaptive_reps=adaptive_reps,max_reps=max_reps, &
            batch_reps=batch_reps,mc_control=mc_control,mc_error_rate=mc_error_rate, &
            edges=edges,max_refinements=max_refinements,boundary_tol=boundary_tol, &
            max_total_reps=max_total_reps)
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:)              !! internal model parameters
            real(dp), intent(out) :: ll                    !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! total analytic likelihood score
            logical, intent(out) :: valid                  !! finite model evaluation
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! per-row scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:)      !! per-row likelihood
            call zero_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function zero_inflated_joint_wild_confidence_region
end module statsmodels_zero_inflated
