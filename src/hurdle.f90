! SPDX-License-Identifier: MIT
! Independent Fortran hurdle Poisson and hurdle NB-P regression.
! Censored-Poisson or censored-NB-P zero model, truncated Poisson/NB-P main model.
module statsmodels_hurdle
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_negative_inf, ieee_quiet_nan
    use statsmodels_count_restricted, only: count_joint_wald_results, count_joint_wild_results, &
        count_joint_region_results, count_joint_wald_test, count_joint_wild_refit, count_joint_invert_wild, &
        count_restricted_wild_results, count_restricted_wild_refit, &
        count_bootstrap_confidence_set, count_invert_restricted_wild, &
        count_parametric_lr_results, count_parametric_lr_refit, count_simulate_model, count_invert_parametric_lr
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    use statsmodels_regression, only: ols, add_constant, regression_results
    use statsmodels_truncated_negbin, only: ordinary_nb_terms, ordinary_poisson_start
    use statsmodels_count_margins, only: count_marginal_effects, add_count_marginal_inference, &
        count_sandwich_covariance, count_cluster_covariance, count_cluster2_covariance, &
        count_unique_groups, count_unique_pairs, &
        count_wild_bootstrap_results, count_wild_cluster_bootstrap
    use statsmodels_zero_inflated, only: zero_inflated_diagnostics
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success, symmetric_eigen_jacobi
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_incomplete_beta, only: betainc
    use scifort_normal, only: normal_ppf
    use scifort_student_t, only: t_sf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    public :: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results
    public :: hurdle_negative_binomial_p_fit
    public :: hurdle_fit_regularized, hurdle_regularized_results, hurdle_l1_diagnostics
    interface hurdle_negative_binomial_p_fit
        module procedure hurdle_negative_binomial_fit
    end interface
    type :: hurdle_results
        !! Parameter order: [zero gamma, optional zero-NB-P alpha, count beta, optional count-NB-P alpha].
        !! Both dispersion parameters use original scale in params and covariance.
        real(dp), allocatable :: params(:)            !! combined coefficients
        real(dp), allocatable :: bse(:)               !! observed-information standard errors
        real(dp), allocatable :: cov_params(:,:)      !! selected covariance: nonrobust, HC0, HC1 or cluster
        real(dp), allocatable :: cov_params_nonrobust(:,:) !! inverse observed Hessian on reported parameter scale
        real(dp), allocatable :: score_obs(:,:)         !! per-observation likelihood scores on reported scale; robust fits only
        character(len=10) :: cov_type='nonrobust'       !! selected covariance estimator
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
        real(dp), allocatable :: zvalues(:)           !! standardized coefficients (t when clustered)
        real(dp), allocatable :: pvalues(:)           !! two-sided normal or clustered t p-values
        real(dp), allocatable :: fittedvalues(:)      !! unconditional E[Y]
        real(dp), allocatable :: resid_response(:)    !! y - E[Y]
        real(dp), allocatable :: zero_mean(:)         !! uncensored zero-model mean lambda
        real(dp), allocatable :: main_mean(:)         !! untruncated count-model mean mu
        real(dp), allocatable :: prob_zero(:)         !! hurdle P(Y=0), Poisson or NB-P censored gate
        real(dp) :: alpha=0.0_dp                     !! count NB-P dispersion, 0 for Poisson
        real(dp) :: alpha_zero=0.0_dp                !! zero-process NB-P dispersion, 0 for Poisson
        integer :: p=0                              !! count power, 0 for Poisson
        integer :: pzero=0                          !! zero power, 0 for Poisson
        character(len=8) :: zero_dist='poisson'    !! zero submodel: poisson or negbin
        real(dp) :: llf=0.0_dp                       !! maximized joint log likelihood
        real(dp) :: aic=0.0_dp                       !! -2*llf + 2*k
        real(dp) :: bic=0.0_dp                       !! -2*llf + log(n)*k
        real(dp) :: gradient_inf_norm=0.0_dp         !! optimization-score infinity norm
        integer :: nobs=0                            !! observations
        integer :: df_resid=0                        !! nobs minus ALL fitted parameters
        integer :: n_exog=0                          !! count design columns
        integer :: n_zero=0                          !! hurdle design columns
        integer :: iterations=0                      !! BFGS steps
        integer :: status=1                          !! 0 denotes completed fit and covariance
        logical :: converged=.false.                 !! maximizer and information both successful
        logical :: inserted_intercept=.false.        !! count intercept added automatically
        logical :: default_zero_design=.true.        !! zero design uses count design by default
        character(len=8) :: model=''                 !! 'hpoisson', 'hnb1' or 'hnb2'
        character(len=160) :: message='Not fitted'     !! diagnostic status
    contains
        procedure :: predict => hurdle_predict
        procedure :: variance => hurdle_variance
        procedure :: predict_main => hurdle_predict_main
        procedure :: predict_zero_mean => hurdle_predict_zero_mean
        procedure :: predict_prob_zero => hurdle_predict_prob_zero
        procedure :: predict_prob => hurdle_predict_prob
        procedure :: logpmf => hurdle_logpmf
        procedure :: pmf => hurdle_pmf
        procedure :: cdf => hurdle_cdf
        procedure :: diagnose => hurdle_diagnose
        procedure :: marginal_effects => hurdle_marginal_effects
        procedure :: joint_marginal_effects => hurdle_joint_marginal_effects
        procedure :: wild_bootstrap => hurdle_wild_bootstrap
        procedure :: joint_wald_test => hurdle_joint_wald_test
        procedure :: joint_restricted_wild_bootstrap => hurdle_joint_restricted_wild_bootstrap
        procedure :: joint_wild_confidence_region => hurdle_joint_wild_confidence_region
        procedure :: restricted_wild_bootstrap => hurdle_restricted_wild_bootstrap
        procedure :: restricted_wild_confidence_set => hurdle_restricted_wild_confidence_set
        procedure :: parametric_lr_bootstrap => hurdle_parametric_lr_bootstrap
        procedure :: parametric_lr_confidence_set => hurdle_parametric_lr_confidence_set
    end type hurdle_results
    type :: hurdle_l1_diagnostics
        real(dp), allocatable :: alpha(:),score(:)
        integer, allocatable :: selected(:)
        logical, allocatable :: trimmed(:)
        real(dp) :: penalty=0.0_dp,objective=0.0_dp,kkt_inf_norm=huge(1.0_dp)
        logical :: covariance_valid=.false.
    end type hurdle_l1_diagnostics
    type, extends(hurdle_results) :: hurdle_regularized_results
        type(hurdle_l1_diagnostics) :: regularization
    end type hurdle_regularized_results
contains
    function hurdle_fit_regularized(y,x,alpha,alpha_vector,dist,zero_dist,p,pzero, &
            exog_zero,add_intercept,offset,exposure,start_params,max_iter,tol) result(fit)
        !! Sum-likelihood L1 penalty, ordered as zero coefficients, optional
        !! zero dispersion, main coefficients, optional main dispersion.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: alpha
        real(dp), optional, intent(in) :: alpha_vector(:)
        character(len=*), optional, intent(in) :: dist
        character(len=*), optional, intent(in) :: zero_dist
        integer, optional, intent(in) :: p
        integer, optional, intent(in) :: pzero
        real(dp), optional, intent(in) :: exog_zero(:,:)
        logical, optional, intent(in) :: add_intercept
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), optional, intent(in) :: start_params(:)
        integer, optional, intent(in) :: max_iter
        real(dp), optional, intent(in) :: tol
        type(hurdle_regularized_results) :: fit
        character(len=8) :: model
        real(dp) :: tolerance
        model='hpoisson'
        if (present(dist)) then
            select case (trim(dist))
            case ('poisson')
            case ('negbin')
                model='hnb2'
            case default
                fit%message='dist must be poisson or negbin'
                return
            end select
        end if
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        call fit_hurdle(y,x,model,fit%hurdle_results,exog_zero,add_intercept,max_iter,tolerance, &
            offset,exposure,zero_dist,p=p,pzero=pzero,regularization=fit%regularization, &
            alpha_l1=alpha,alpha_vector=alpha_vector,start_params=start_params)
    end function hurdle_fit_regularized
    function hurdle_poisson_fit(y,x,exog_zero,add_intercept,max_iter,tol,offset,exposure,zero_dist,cov_type, &
            groups,cluster_correction,groups2,pzero) result(fit)
        !! Censored Poisson (default) or NB-P zero component; zero-truncated Poisson count.
        real(dp), intent(in) :: y(:)                     !! integer-valued nonnegative counts
        real(dp), intent(in) :: x(:,:)                   !! count predictors (n,k)
        real(dp), optional, intent(in) :: exog_zero(:,:) !! zero predictors (n,q), default count X
        logical, optional, intent(in) :: add_intercept  !! add constant to count X, default false
        integer, optional, intent(in) :: max_iter       !! maximum BFGS iterations
        real(dp), optional, intent(in) :: tol           !! score convergence threshold
        real(dp), optional, intent(in) :: offset(:)     !! log-mean offset for both submodels
        real(dp), optional, intent(in) :: exposure(:)   !! positive exposure for both submodels
        character(len=*), optional, intent(in) :: zero_dist !! poisson (default) or negbin NB-P
        character(len=*), optional, intent(in) :: cov_type !! nonrobust (default), HC0, HC1 or cluster
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        integer, optional, intent(in) :: pzero !! NB variance power (1 or 2)
        type(hurdle_results) :: fit                      !! fitted results
        call fit_hurdle(y,x,'hpoisson',fit,exog_zero,add_intercept,max_iter,tol,offset,exposure,zero_dist,cov_type, &
            groups,cluster_correction,groups2,pzero=pzero)
    end function hurdle_poisson_fit
    function hurdle_negative_binomial_fit(y,x,exog_zero,add_intercept,max_iter,tol,offset,exposure,zero_dist,cov_type, &
            groups,cluster_correction,groups2,p,pzero) result(fit)
        !! Censored Poisson (default) or NB-P zero component; zero-truncated NB-P count.
        real(dp), intent(in) :: y(:)                     !! nonnegative integer-valued response
        real(dp), intent(in) :: x(:,:)                   !! count design matrix
        real(dp), optional, intent(in) :: exog_zero(:,:) !! hurdle design matrix, default count X
        logical, optional, intent(in) :: add_intercept  !! add constant to count X if absent
        integer, optional, intent(in) :: max_iter       !! maximum BFGS iterations
        real(dp), optional, intent(in) :: tol           !! score convergence threshold
        real(dp), optional, intent(in) :: offset(:)     !! offset in both predictors
        real(dp), optional, intent(in) :: exposure(:)   !! exposure in both predictors
        character(len=*), optional, intent(in) :: zero_dist !! poisson (default) or negbin NB-P
        character(len=*), optional, intent(in) :: cov_type !! nonrobust (default), HC0, HC1 or cluster
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        integer, optional, intent(in) :: p !! NB variance power (1 or 2)
        integer, optional, intent(in) :: pzero !! NB variance power (1 or 2)
        type(hurdle_results) :: fit                      !! fitted results
        call fit_hurdle(y,x,'hnb2',fit,exog_zero,add_intercept,max_iter,tol,offset,exposure,zero_dist,cov_type, &
            groups,cluster_correction,groups2,p=p,pzero=pzero)
    end function hurdle_negative_binomial_fit
    subroutine fit_hurdle(y,x,model,fit,exog_zero,add_intercept,max_iter,tol,offset,exposure,zero_dist,cov_type, &
            groups,cluster_correction,groups2,p,pzero,regularization,alpha_l1,alpha_vector,start_params)
        real(dp), intent(in) :: y(:)                     !! counts, n
        real(dp), intent(in) :: x(:,:)                   !! count predictors
        character(len=*), intent(in) :: model           !! 'hpoisson', 'hnb1' or 'hnb2'
        type(hurdle_results), intent(out) :: fit         !! status and fit estimates
        real(dp), optional, intent(in) :: exog_zero(:,:) !! zero predictors, n by q
        logical, optional, intent(in) :: add_intercept  !! auto count intercept
        integer, optional, intent(in) :: max_iter       !! maximum optimizer iterations
        real(dp), optional, intent(in) :: tol           !! score tolerance
        real(dp), optional, intent(in) :: offset(:)     !! common log-offset
        real(dp), optional, intent(in) :: exposure(:)   !! common exposure
        character(len=*), optional, intent(in) :: zero_dist !! poisson (default) or negbin NB-P
        character(len=*), optional, intent(in) :: cov_type !! selected covariance estimator
        integer, optional, intent(in) :: groups(:) !! (n) cluster IDs; required only for cov_type=cluster
        logical, optional, intent(in) :: cluster_correction !! finite-cluster CR1 (default true), false CR0
        integer, optional, intent(in) :: groups2(:) !! (n) second cluster IDs, cov_type=cluster2 only
        integer, optional, intent(in) :: p !! NB variance power (1 or 2)
        integer, optional, intent(in) :: pzero !! NB variance power (1 or 2)
        type(hurdle_l1_diagnostics), optional, intent(out) :: regularization
        real(dp), optional, intent(in) :: alpha_l1
        real(dp), optional, intent(in) :: alpha_vector(:)
        real(dp), optional, intent(in) :: start_params(:)
        real(dp), allocatable :: design(:,:),z(:,:),off(:),theta(:),cov(:,:),mu(:),lambda(:),score(:),scores_i(:,:)
        real(dp) :: pi0,tolerance,average,var_y,alpha_start,scale,ll
        integer :: n,k,q,m,i,j,info,maxit,np,nzextra,ibeta,izalpha
        logical :: add_it,success,valid,zero_nb
        character(len=10) :: covariance_choice
        type(regression_results) :: reg
        n=size(y)
        fit%nobs=n
        fit%model=model
        if (model/='hpoisson') then
            fit%p=2
            if (present(p)) fit%p=p
            if (fit%p/=1 .and. fit%p/=2) then
                fit%message='p must be 1 or 2'
                return
            end if
            if (fit%p==1) fit%model='hnb1'
        end if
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
        if (present(zero_dist)) then
            select case (trim(zero_dist))
            case ('poisson')
                fit%zero_dist='poisson'
            case ('negbin','nb1','nb2')
                fit%zero_dist='negbin'
                fit%pzero=2
                if (trim(zero_dist)=='nb1') fit%pzero=1
            case default
                fit%message='zero_dist must be poisson or negbin'
                return
            end select
        end if
        zero_nb=fit%zero_dist=='negbin'
        if (present(pzero)) then
            if (pzero/=1 .and. pzero/=2) then
                fit%message='pzero must be 1 or 2'
                return
            end if
            if (zero_nb) then
                if (present(zero_dist)) then
                    if ((trim(zero_dist)=='nb1' .and. pzero/=1) .or. &
                        (trim(zero_dist)=='nb2' .and. pzero/=2)) then
                        fit%message='pzero conflicts with zero_dist'
                        return
                    end if
                end if
                fit%pzero=pzero
            end if
        end if
        nzextra=0
        if (zero_nb) nzextra=1
        if (n<8 .or. size(x,1)/=n .or. size(x,2)<1) then
            fit%message='Need y(n), X(n,k), n>=8 and k>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            fit%message='Nonfinite counts or count predictors'
            return
        end if
        if (any(y<0.0_dp) .or. any(y/=anint(y)) .or. any(y>real(huge(0)/2,dp))) then
            fit%message='Counts must be nonnegative finite integers'
            return
        end if
        np=count(y>0.0_dp)
        if (np==0 .or. np==n) then
            fit%message='Hurdle MLE requires both zero and positive counts'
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
        if (present(exog_zero)) then
            if (size(exog_zero,1)/=n .or. size(exog_zero,2)<1) then
                fit%message='exog_zero must have shape (n,q)'
                return
            end if
            if (.not. all(ieee_is_finite(exog_zero))) then
                fit%message='Nonfinite zero-model predictor'
                return
            end if
            z=exog_zero
            fit%default_zero_design=.false.
        else
            z=design
            fit%default_zero_design=.true.
        end if
        q=size(z,2)
        m=q+nzextra+k
        if (model/='hpoisson') m=m+1
        ibeta=q+nzextra+1
        izalpha=q+1
        fit%n_zero=q
        fit%n_exog=k
        if (n<=m .or. np<=k) then
            fit%message='Insufficient observations/positive counts for fitted parameters'
            return
        end if
        reg=ols(y,z)
        if (reg%status/=0 .or. reg%rank/=q) then
            fit%message='Hurdle design is rank-deficient'
            return
        end if
        if (fit%pzero==1) then
            ! For NB1, log(-log(P0))=Z*gamma+offset+log(log(1+alpha)/alpha).
            ! A constant in span(Z) makes the intercept/dispersion exactly confounded.
            reg=ols([(1.0_dp,i=1,n)],z)
            if (reg%status/=0) then
                fit%message='Could not check NB1 zero-model identification'
                return
            end if
            if (maxval(abs(reg%resid))<1.0e-10_dp) then
                fit%message='NB1 zero dispersion not identified: constant in zero design span'
                return
            end if
        end if
        reg=ols(pack(y,y>0.0_dp),positive_design(design,y))
        if (reg%status/=0 .or. reg%rank/=k) then
            fit%message='Positive-count design is rank-deficient'
            return
        end if
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                fit%message='Offset must have length n'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                fit%message='Nonfinite offset'
                return
            end if
            off=offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) then
                fit%message='Exposure must have length n'
                return
            end if
            if (.not. all(ieee_is_finite(exposure))) then
                fit%message='Nonfinite exposure'
                return
            end if
            if (any(exposure<=0.0_dp)) then
                fit%message='Exposure must be positive'
                return
            end if
            off=off+log(exposure)
        end if
        ! With an intercept-only gate and a constant offset, binary zero/nonzero
        ! outcomes cannot separately identify lambda and NB-P dispersion.
        if (zero_nb .and. q==1) then
            if (maxval(abs(z(:,1)-z(1,1)))<1.0e-12_dp*max(1.0_dp,abs(z(1,1))) .and. &
                maxval(abs(off-off(1)))<1.0e-12_dp*max(1.0_dp,abs(off(1)))) then
                fit%message='NB-P zero dispersion not identified with constant zero-model mean'
                return
            end if
        end if
        maxit=600
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            fit%message='max_iter and tol must be positive'
            return
        end if
        allocate(theta(m),cov(m,m))
        theta=0.0_dp
        call ordinary_poisson_start(int(y),design,off,theta(ibeta:ibeta+k-1))
        if (zero_nb) theta(izalpha)=log(0.7_dp)
        pi0=real(n-np,dp)/real(n,dp)
        do j=1,q
            scale=sum(z(:,j))/real(n,dp)
            if (abs(scale)>1.0e-12_dp .and. maxval(abs(z(:,j)-scale))<1.0e-12_dp*abs(scale)) then
                theta(j)=log(-log(pi0))/scale
                exit
            end if
        end do
        if (model/='hpoisson') then
            average=sum(pack(y,y>0.0_dp))/real(np,dp)
            var_y=sum((pack(y,y>0.0_dp)-average)**2)/real(np,dp)
            alpha_start=max(0.20_dp,min(2.0_dp,(var_y-average)/max(1.0_dp,average**fit%p)))
            theta(m)=log(alpha_start)
        end if
        if (present(regularization)) then
            call fit_hurdle_l1(y,design,z,off,theta,fit,regularization,maxit,tolerance, &
                alpha_l1,alpha_vector,start_params)
            return
        end if
        call optimize_hurdle(y,design,z,off,fit%model,fit%pzero,theta,maxit,tolerance, &
            fit%iterations,fit%gradient_inf_norm,success)
        if (maxit>=30 .and. fit%gradient_inf_norm>tolerance) &
            call polish_hurdle(y,design,z,off,fit%model,fit%pzero,theta,tolerance,fit%gradient_inf_norm,success)
        if (.not. success) then
            fit%message='Hurdle maximum-likelihood optimizer did not converge'
            return
        end if
        fit%converged=.true.
        call hurdle_covariance(y,design,z,off,fit%model,fit%pzero,theta,cov,info)
        if (info/=linalg_status_success) then
            fit%message='Hurdle observed-information Hessian not positive definite'
            fit%converged=.false.
            return
        end if
        fit%params=theta
        if (zero_nb) then
            fit%alpha_zero=exp(theta(izalpha))
            fit%params(izalpha)=fit%alpha_zero
            cov(izalpha,:)=cov(izalpha,:)*fit%alpha_zero
            cov(:,izalpha)=cov(:,izalpha)*fit%alpha_zero
        end if
        if (model/='hpoisson') then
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
                fit%message='Nonpositive coefficient variance'
                fit%converged=.false.
                return
            end if
        end do
        fit%cov_params_nonrobust=cov
        fit%cov_params=cov
        if (covariance_choice/='nonrobust') then
            call hurdle_loglike_score(y,design,z,off,fit%model,fit%pzero,theta,ll,score,valid,scores_i)
            if (.not. valid .or. .not. all(ieee_is_finite(scores_i))) then
                fit%message='Nonfinite individual hurdle likelihood scores'
                fit%converged=.false.
                return
            end if
            if (zero_nb) scores_i(:,izalpha)=scores_i(:,izalpha)/fit%alpha_zero
            if (model/='hpoisson') scores_i(:,m)=scores_i(:,m)/fit%alpha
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
        mu=exp(matmul(design,theta(ibeta:ibeta+k-1))+off)
        lambda=exp(matmul(z,theta(1:q))+off)
        fit%zero_mean=lambda
        fit%main_mean=mu
        fit%prob_zero=exp(base_logp0(lambda,fit%alpha_zero,fit%pzero))
        fit%fittedvalues=hurdle_mean_vector(lambda,mu,fit%alpha,fit%alpha_zero,fit%p,fit%pzero)
        fit%resid_response=y-fit%fittedvalues
        call hurdle_loglike_score(y,design,z,off,fit%model,fit%pzero,theta,ll,score,valid)
        if (.not. valid) then
            fit%message='Nonfinite likelihood at fitted parameters'
            fit%converged=.false.
            return
        end if
        fit%llf=ll
        fit%df_resid=n-m
        fit%aic=-2.0_dp*ll+2.0_dp*real(m,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(m,dp)
        ! Keep fitted designs so simulation-based inference works for every
        ! covariance choice, not only one-way clustered estimates.
        fit%bootstrap_y=y
        fit%bootstrap_x=design
        fit%bootstrap_gate=z
        fit%bootstrap_offset=off
        fit%status=0
        fit%message='OK'
    end subroutine fit_hurdle
    subroutine fit_hurdle_l1(y,x,z,off,theta,fit,reg,maxit,tolerance,alpha_l1,alpha_vector,start_params)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: off(:)
        real(dp), intent(inout) :: theta(:)
        type(hurdle_results), intent(inout) :: fit
        type(hurdle_l1_diagnostics), intent(out) :: reg
        integer, intent(in) :: maxit
        real(dp), intent(in) :: tolerance
        real(dp), optional, intent(in) :: alpha_l1
        real(dp), optional, intent(in) :: alpha_vector(:)
        real(dp), optional, intent(in) :: start_params(:)
        type(conditional_enet_result) :: sol,gate_start,retry
        real(dp) :: a(size(theta)),l1(size(theta)),jac(size(theta)),raw(size(theta)),nan,ll,dn,err
        real(dp) :: alternative(size(theta)),c
        real(dp), allocatable :: score(:),info(:,:),cov(:,:),l(:,:),e(:),v(:),w(:),mu(:),lambda(:)
        logical :: extra(size(theta)),active(size(theta)),ok
        integer :: m,k,q,i,j,h,r,stat,ibeta
        m=size(theta)
        k=size(x,2)
        q=size(z,2)
        dn=real(size(y),dp)
        ibeta=q+1+merge(1,0,fit%pzero>0)
        extra=.false.
        if (fit%pzero>0) extra(q+1)=.true.
        if (fit%p>0) extra(m)=.true.
        a=0.0_dp
        if (present(alpha_l1).and.present(alpha_vector)) then
            fit%message='Specify alpha or alpha_vector, not both'
            return
        end if
        if (present(alpha_l1)) then
            if (.not.ieee_is_finite(alpha_l1).or.alpha_l1<0.0_dp) then
                fit%message='alpha must be finite and nonnegative'
                return
            end if
            where (.not.extra) a=alpha_l1
        end if
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=m) then
                fit%message='alpha_vector must match the combined parameter vector'
                return
            end if
            a=alpha_vector
        end if
        if (.not.all(ieee_is_finite(a)).or.any(a<0.0_dp)) then
            fit%message='Penalties must be finite and nonnegative'
            return
        end if
        if (present(start_params)) then
            if (size(start_params)/=m) then
                fit%message='start_params length mismatch'
                return
            end if
            if (.not.all(ieee_is_finite(start_params)).or.any(start_params<=0.0_dp.and.extra)) then
                fit%message='Starts must be finite with strictly positive NB dispersion'
                return
            end if
            theta=start_params
            where (extra) theta=log(max(theta,tiny(1.0_dp)))
        end if
        reg%alpha=a
        ! A constant NB2 gate predictor provides almost no dispersion
        ! identification. Seed it from a censored-Poisson regression so
        ! the subsequent NB2 optimization begins with varying means.
        if (fit%pzero==2.and..not.present(start_params)) then
            gate_start=fit_conditional_enet(evaluate_gate,q,size(y),alpha_vector=a(1:q)/dn, &
                start_params=theta(1:q),max_iter=maxit,tol=max(1.0e-9_dp,tolerance))
            if (allocated(gate_start%params)) theta(1:q)=gate_start%params
        end if
        ! The shared solver divides the likelihood by n.  Convert the upstream
        ! SUM-likelihood penalty accordingly.  NB dispersion stays positive in
        ! log coordinates; its penalty is a smooth a*exp(theta) term instead.
        l1=a/dn
        where (extra) l1=0.0_dp
        sol=fit_conditional_enet(evaluate,m,size(y),alpha_vector=l1,start_params=theta, &
            max_iter=maxit,tol=max(1.0e-12_dp,0.01_dp*tolerance))
        fit%iterations=sol%iterations
        if (fit%pzero==2.and..not.present(start_params)) then
            if (.not.kkt_pass(sol)) then
                ! Retry from a dispersion-aware, steeper gate start. Only
                ! accept a retry that satisfies the raw KKT conditions.
                alternative=theta
                alternative(1:q)=1.5_dp*theta(1:q)
                alternative(q+1)=log(1.5_dp)
                do j=1,q
                    c=z(1,j)
                    if (abs(c)>1.0e-12_dp.and.maxval(abs(z(:,j)-c))<1.0e-12_dp*abs(c)) then
                        alternative(j)=alternative(j)+0.35_dp/c
                        exit
                    end if
                end do
                retry=fit_conditional_enet(evaluate,m,size(y),alpha_vector=l1,start_params=alternative, &
                    max_iter=maxit,tol=max(1.0e-12_dp,0.01_dp*tolerance))
                fit%iterations=fit%iterations+retry%iterations
                if (kkt_pass(retry)) sol=retry
            end if
        end if
        if (.not.allocated(sol%params)) then
            fit%status=2
            fit%message=sol%message
            return
        end if
        theta=sol%params
        call hurdle_loglike_score(y,x,z,off,fit%model,fit%pzero,theta,ll,score,ok,information=info)
        if (.not.ok) then
            fit%status=2
            fit%message='Invalid likelihood at penalized estimate'
            return
        end if
        raw=theta
        where (extra) raw=exp(min(theta,5.0_dp))
        jac=1.0_dp
        where (extra) jac=raw
        ! Convert observed information to raw dispersion coordinates. At a
        ! penalized optimum the raw likelihood score is generally nonzero.
        do j=1,m
            if (extra(j)) info(j,j)=info(j,j)+score(j)
        end do
        do j=1,m
            info(:,j)=info(:,j)/(jac*jac(j))
        end do
        score=score/jac
        reg%score=score
        err=0.0_dp
        do j=1,m
            if (raw(j)==0.0_dp) then
                err=max(err,max(0.0_dp,abs(score(j))-a(j)))
            else
                err=max(err,abs(score(j)-sign(a(j),raw(j))))
            end if
        end do
        reg%kkt_inf_norm=err/dn
        reg%penalty=sum(a*abs(raw))
        reg%objective=-ll+reg%penalty
        active=(raw/=0.0_dp).or.(a==0.0_dp)
        reg%selected=pack([(j,j=1,m)],active)
        reg%trimmed=.not.active
        fit%params=raw
        fit%llf=ll
        fit%gradient_inf_norm=maxval(abs(score))
        ! An interior NB optimum is required; do not treat a vanishing log-
        ! dispersion gradient at the numerical boundary as convergence.
        fit%converged=reg%kkt_inf_norm<=tolerance.and.sol%status/=3
        if (.not.fit%converged) then
            fit%status=2
            fit%message='Penalized optimizer did not satisfy raw-parameter KKT conditions'
            return
        end if
        r=size(reg%selected)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(fit%cov_params(m,m),fit%bse(m),fit%zvalues(m),fit%pvalues(m))
        fit%cov_params=nan
        fit%bse=nan
        fit%zvalues=nan
        fit%pvalues=nan
        ! Observed information restricted to retained coefficients, not a
        ! post-selection unpenalized regression. Trimmed entries remain NaN.
        reg%covariance_valid=r==0
        if (r>0) then
            allocate(cov(r,r),l(r,r),e(r),v(r),w(r))
            cov=info(reg%selected,reg%selected)
            cov=0.5_dp*(cov+transpose(cov))
            call cholesky_lower(cov,l,stat)
            if (stat==linalg_status_success) then
                do j=1,r
                    e=0.0_dp
                    e(j)=1.0_dp
                    call solve_lower(l,e,v,stat)
                    if (stat/=linalg_status_success) exit
                    do i=r,1,-1
                        w(i)=(v(i)-dot_product(l(i+1:r,i),w(i+1:r)))/l(i,i)
                    end do
                    cov(:,j)=w
                end do
                if (stat==linalg_status_success.and.all(ieee_is_finite(cov))) then
                    reg%covariance_valid=all([(cov(i,i)>0.0_dp,i=1,r)])
                    if (reg%covariance_valid) then
                        fit%cov_params(reg%selected,reg%selected)=0.5_dp*(cov+transpose(cov))
                        do h=1,r
                            j=reg%selected(h)
                            fit%bse(j)=sqrt(cov(h,h))
                            fit%zvalues(j)=raw(j)/fit%bse(j)
                            fit%pvalues(j)=erfc(abs(fit%zvalues(j))/sqrt2)
                        end do
                    end if
                end if
            end if
        end if
        fit%cov_params_nonrobust=fit%cov_params
        if (fit%pzero>0) fit%alpha_zero=raw(q+1)
        if (fit%p>0) fit%alpha=raw(m)
        mu=exp(matmul(x,raw(ibeta:ibeta+k-1))+off)
        lambda=exp(matmul(z,raw(1:q))+off)
        fit%zero_mean=lambda
        fit%main_mean=mu
        fit%prob_zero=exp(base_logp0(lambda,fit%alpha_zero,fit%pzero))
        fit%fittedvalues=hurdle_mean_vector(lambda,mu,fit%alpha,fit%alpha_zero,fit%p,fit%pzero)
        fit%resid_response=y-fit%fittedvalues
        fit%df_resid=size(y)-r
        fit%aic=-2.0_dp*ll+2.0_dp*real(r,dp)
        fit%bic=-2.0_dp*ll+log(dn)*real(r,dp)
        ! Do not populate the ordinary-MLE bootstrap fields. Its refitting
        ! and inference procedures do not account for the L1 selection.
        fit%status=0
        fit%message='OK (penalized fit)'
        if (.not.reg%covariance_valid) fit%message='Penalized fit converged; selected information singular'
    contains
        logical function kkt_pass(candidate) result(pass)
            type(conditional_enet_result), intent(in) :: candidate
            real(dp), allocatable :: g(:)
            real(dp) :: val,e,b(m),jaco(m)
            logical :: valid
            integer :: j
            pass=.false.
            if (.not.allocated(candidate%params)) return
            call hurdle_loglike_score(y,x,z,off,fit%model,fit%pzero,candidate%params,val,g,valid)
            if (.not.valid) return
            b=candidate%params
            where (extra) b=exp(min(b,5.0_dp))
            jaco=1.0_dp
            where (extra) jaco=b
            g=g/jaco
            e=0.0_dp
            do j=1,m
                if (b(j)==0.0_dp) then
                    e=max(e,max(0.0_dp,abs(g(j))-a(j)))
                else
                    e=max(e,abs(g(j)-sign(a(j),b(j))))
                end if
            end do
            pass=e/dn<=tolerance
        end function kkt_pass
        subroutine evaluate_gate(b,val,s,curv,valid)
            real(dp), intent(in) :: b(:)
            real(dp), intent(out) :: val
            real(dp), intent(out) :: s(:)
            real(dp), intent(out) :: curv(:,:)
            logical, intent(out) :: valid
            real(dp) :: eta(size(y)),lambda,d,r,gi,hi
            integer :: i,j
            eta=matmul(z,b)+off
            valid=.false.
            if (.not.all(ieee_is_finite(eta)).or.any(abs(eta)>26.0_dp)) return
            val=0.0_dp
            s=0.0_dp
            curv=0.0_dp
            do i=1,size(y)
                lambda=exp(eta(i))
                if (y(i)==0.0_dp) then
                    val=val-lambda
                    gi=-lambda
                    hi=lambda
                else
                    d=-expm1_small(-lambda)
                    r=exp(-lambda)/d
                    val=val+log_one_minus_exp_neg(lambda)
                    gi=lambda*r
                    hi=gi*(lambda/d-1.0_dp)
                end if
                s=s+gi*z(i,:)
                do j=1,q
                    curv(:,j)=curv(:,j)+hi*z(i,j)*z(i,:)
                end do
            end do
            valid=ieee_is_finite(val).and.all(ieee_is_finite(s)).and.all(ieee_is_finite(curv))
        end subroutine evaluate_gate
        subroutine evaluate(b,val,s,curv,valid)
            real(dp), intent(in) :: b(:)
            real(dp), intent(out) :: val
            real(dp), intent(out) :: s(:)
            real(dp), intent(out) :: curv(:,:)
            logical, intent(out) :: valid
            real(dp), allocatable :: g(:),hess(:,:)
            real(dp) :: ev(m),vec(m,m),shift,scale,pen
            integer :: j,istat
            call hurdle_loglike_score(y,x,z,off,fit%model,fit%pzero,b,val,g,valid,information=hess)
            if (.not.valid) return
            s=g
            curv=hess
            do j=1,m
                if (.not.extra(j)) cycle
                pen=a(j)*exp(b(j))
                val=val-pen
                s(j)=s(j)-pen
                curv(j,j)=curv(j,j)+pen
            end do
            valid=ieee_is_finite(val).and.all(ieee_is_finite(s)).and.all(ieee_is_finite(curv))
            if (.not.valid) return
            ! NB likelihood need not be convex in the working coordinates.
            ! Use a positive-definite quadratic model, keeping the actual
            ! penalized likelihood and score for line search and KKT checks.
            if (any(extra)) then
                call symmetric_eigen_jacobi(curv,ev,vec,istat)
                scale=max(1.0_dp,maxval(abs(curv)))
                if (istat==linalg_status_success) then
                    shift=max(0.0_dp,1.0e-6_dp*scale-minval(ev))
                    do j=1,m
                        curv(j,j)=curv(j,j)+shift
                    end do
                else
                    scale=max(scale,maxval(sum(abs(curv),dim=1)))
                    curv=0.0_dp
                    do j=1,m
                        curv(j,j)=scale
                    end do
                end if
            end if
        end subroutine evaluate
    end subroutine fit_hurdle_l1
    function positive_design(x,y) result(pos)
        !! Extract rows used by the zero-truncated count likelihood.
        real(dp), intent(in) :: x(:,:)  !! full count design
        real(dp), intent(in) :: y(:)    !! observed counts
        real(dp), allocatable :: pos(:,:) !! positive-only design
        integer :: j
        allocate(pos(count(y>0.0_dp),size(x,2)))
        do j=1,size(x,2)
            pos(:,j)=pack(x(:,j),y>0.0_dp)
        end do
    end function positive_design
    pure elemental real(dp) function expm1_small(x) result(v)
        !! exp(x)-1, with relative accuracy for small |x| (Fortran 2008).
        real(dp), intent(in) :: x !! real argument
        if (abs(x)<1.0e-4_dp) then
            v=x*(1.0_dp+x*(0.5_dp+x*(1.0_dp/6.0_dp+x*(1.0_dp/24.0_dp+x/120.0_dp))))
        else
            v=exp(x)-1.0_dp
        end if
    end function expm1_small
    pure elemental real(dp) function log1p_small(x) result(v)
        !! log(1+x) accurately for small |x|.
        real(dp), intent(in) :: x !! x > -1
        if (abs(x)<1.0e-4_dp) then
            v=x*(1.0_dp+x*(-0.5_dp+x*(1.0_dp/3.0_dp+x*(-0.25_dp+x/5.0_dp))))
        else
            v=log(1.0_dp+x)
        end if
    end function log1p_small
    pure elemental real(dp) function log_one_minus_exp_neg(v) result(out)
        !! log(1-exp(-v)) for positive v, without loss of precision near zero.
        real(dp), intent(in) :: v !! v > 0
        if (v<=log(2.0_dp)) then
            out=log(-expm1_small(-v))
        else
            out=log1p_small(-exp(-v))
        end if
    end function log_one_minus_exp_neg
    pure elemental real(dp) function base_logp0(mu,alpha,p) result(out)
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: alpha
        integer, intent(in) :: p
        if (alpha==0.0_dp) then
            out=-mu
        else if (p==1) then
            out=-mu*(log1p_small(alpha)/alpha)
        else
            out=-log1p_small(alpha*mu)/alpha
        end if
    end function base_logp0
    pure elemental real(dp) function base_logpmf(count,mu,alpha,p) result(out)
        integer, intent(in) :: count
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: alpha
        integer, intent(in) :: p
        real(dp) :: se,sg,h11,h12,h22
        out=ieee_value(0.0_dp,ieee_negative_inf)
        if (count<0) return
        call base_terms(count,mu,alpha,p,out,se,sg,h11,h12,h22)
    end function base_logpmf
    pure subroutine base_terms(y,mu,alpha,p,ll,se,sg,h11,h12,h22)
        integer, intent(in) :: y
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: alpha
        integer, intent(in) :: p
        real(dp), intent(out) :: ll
        real(dp), intent(out) :: se
        real(dp), intent(out) :: sg
        real(dp), intent(out) :: h11
        real(dp), intent(out) :: h12
        real(dp), intent(out) :: h22
        real(dp) :: r,haa
        if (alpha==0.0_dp) then
            ll=real(y,dp)*log(mu)-mu-log_gamma(real(y,dp)+1.0_dp)
            se=real(y,dp)-mu; sg=0.0_dp; h11=-mu; h12=0.0_dp; h22=0.0_dp
        else
            r=mu**(2-p)/alpha
            call ordinary_nb_terms(y,mu,r,2-p,ll,se,sg,h11,h12,h22,haa)
        end if
    end subroutine base_terms
    pure elemental real(dp) function zero_eta_score(mu,alpha,p) result(out)
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: alpha
        integer, intent(in) :: p
        if (p==1) then
            out=base_logp0(mu,alpha,p)
        else
            out=-mu/(1.0_dp+alpha*mu)
        end if
    end function zero_eta_score
    pure elemental real(dp) function nonzero_probability(lambda,alpha_zero,pzero) result(out)
        real(dp), intent(in) :: lambda
        real(dp), intent(in) :: alpha_zero
        integer, intent(in) :: pzero
        out=-expm1_small(base_logp0(lambda,alpha_zero,pzero))
    end function nonzero_probability
    pure elemental real(dp) function truncated_mean(mu,alpha,p) result(out)
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: alpha
        integer, intent(in) :: p
        out=mu/(-expm1_small(base_logp0(mu,alpha,p)))
    end function truncated_mean
    pure function hurdle_mean_vector(lambda,mu,alpha,alpha_zero,p,pzero) result(out)
        real(dp), intent(in) :: lambda(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: alpha
        real(dp), intent(in) :: alpha_zero
        integer, intent(in) :: p
        integer, intent(in) :: pzero
        real(dp) :: out(size(mu))
        out=nonzero_probability(lambda,alpha_zero,pzero)*truncated_mean(mu,alpha,p)
    end function hurdle_mean_vector
    subroutine hurdle_loglike_score(y,x,z,off,model,zero_power,theta,ll,score,valid,score_obs,ll_obs,information)
        !! Joint log likelihood, analytic score and observed information in internal coordinates.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: off(:)
        character(len=*), intent(in) :: model
        integer, intent(in) :: zero_power
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: ll
        real(dp), allocatable, intent(out) :: score(:)
        logical, intent(out) :: valid
        real(dp), allocatable, optional, intent(out) :: score_obs(:,:)
        real(dp), allocatable, optional, intent(out) :: ll_obs(:)
        real(dp), allocatable, optional, intent(out) :: information(:,:)
        real(dp), allocatable :: etac(:),etaz(:)
        real(dp) :: row(size(theta)),mu,lambda,alpha,az,li,li0,sz,gz,hz11,hz12,hz22, &
            sc,gc,hc11,hc12,hc22,se0,sg0,h011,h012,h022,qoverd,d,w,lli
        integer :: n,k,q,i,j,iy,ibeta,icount,nextra,p
        logical :: zero_nb,count_nb
        n=size(y); k=size(x,2); q=size(z,2)
        zero_nb=zero_power>0; count_nb=model/='hpoisson'
        p=0
        if (count_nb) p=merge(1,2,model=='hnb1')
        nextra=merge(1,0,zero_nb); ibeta=q+nextra+1; icount=ibeta+k
        allocate(score(size(theta))); score=0.0_dp; ll=0.0_dp; valid=.false.
        if (present(score_obs)) allocate(score_obs(n,size(theta)))
        if (present(ll_obs)) allocate(ll_obs(n))
        if (present(information)) then
            allocate(information(size(theta),size(theta))); information=0.0_dp
        end if
        etac=matmul(x,theta(ibeta:ibeta+k-1))+off
        etaz=matmul(z,theta(1:q))+off
        if (.not. all(ieee_is_finite(etac)) .or. .not. all(ieee_is_finite(etaz))) return
        if (any(abs(etac)>26.0_dp) .or. any(abs(etaz)>26.0_dp)) return
        az=0.0_dp; alpha=0.0_dp
        if (zero_nb) then
            if (theta(q+1)<-12.0_dp .or. theta(q+1)>5.0_dp) return
            az=exp(theta(q+1))
        end if
        if (count_nb) then
            if (theta(icount)<-12.0_dp .or. theta(icount)>5.0_dp) return
            alpha=exp(theta(icount))
        end if
        do i=1,n
            row=0.0_dp; iy=int(y(i)); lambda=exp(etaz(i))
            call base_terms(0,lambda,az,zero_power,li0,sz,gz,hz11,hz12,hz22)
            lli=li0
            if (iy>0) then
                d=-expm1_small(li0); qoverd=exp(li0)/d; w=qoverd/d
                lli=log_one_minus_exp_neg(-li0)
                hz11=-qoverd*hz11-w*sz*sz
                hz12=-qoverd*hz12-w*sz*gz
                hz22=-qoverd*hz22-w*gz*gz
                sz=-qoverd*sz; gz=-qoverd*gz
            end if
            row(1:q)=sz*z(i,:)
            if (zero_nb) row(q+1)=gz
            if (present(information)) then
                do j=1,q
                    information(1:q,j)=information(1:q,j)-hz11*z(i,j)*z(i,:)
                end do
                if (zero_nb) then
                    information(1:q,q+1)=information(1:q,q+1)-hz12*z(i,:)
                    information(q+1,q+1)=information(q+1,q+1)-hz22
                end if
            end if
            if (iy>0) then
                mu=exp(etac(i))
                call base_terms(iy,mu,alpha,p,li,sc,gc,hc11,hc12,hc22)
                call base_terms(0,mu,alpha,p,li0,se0,sg0,h011,h012,h022)
                d=-expm1_small(li0); qoverd=exp(li0)/d; w=qoverd/d
                lli=lli+li-log_one_minus_exp_neg(-li0)
                row(ibeta:ibeta+k-1)=(sc+qoverd*se0)*x(i,:)
                if (count_nb) row(icount)=gc+qoverd*sg0
                if (present(information)) then
                    hc11=hc11+qoverd*h011+w*se0*se0
                    hc12=hc12+qoverd*h012+w*se0*sg0
                    hc22=hc22+qoverd*h022+w*sg0*sg0
                    do j=1,k
                        information(ibeta:ibeta+k-1,ibeta+j-1)= &
                            information(ibeta:ibeta+k-1,ibeta+j-1)-hc11*x(i,j)*x(i,:)
                    end do
                    if (count_nb) then
                        information(ibeta:ibeta+k-1,icount)=information(ibeta:ibeta+k-1,icount)-hc12*x(i,:)
                        information(icount,icount)=information(icount,icount)-hc22
                    end if
                end if
            end if
            ll=ll+lli; score=score+row
            if (present(score_obs)) score_obs(i,:)=row
            if (present(ll_obs)) ll_obs(i)=lli
        end do
        if (present(information)) then
            if (zero_nb) information(q+1,1:q)=information(1:q,q+1)
            if (count_nb) information(icount,ibeta:ibeta+k-1)=information(ibeta:ibeta+k-1,icount)
            if (.not.all(ieee_is_finite(information))) return
        end if
        valid=ieee_is_finite(ll) .and. all(ieee_is_finite(score))
    end subroutine hurdle_loglike_score
    subroutine optimize_hurdle(y,x,z,off,model,zero_power,theta,maxit,tol,iterations,gradnorm,success)
        !! Damped BFGS minimization of negative hurdle log likelihood.
        real(dp), intent(in) :: y(:)             !! counts
        real(dp), intent(in) :: x(:,:)           !! count design
        real(dp), intent(in) :: z(:,:)           !! hurdle design
        real(dp), intent(in) :: off(:)           !! offset vector
        character(len=*), intent(in) :: model   !! hurdle variant
        integer, intent(in) :: zero_power          !! NB-P zero-process likelihood option
        real(dp), intent(inout) :: theta(:)      !! starting/final internal parameters
        integer, intent(in) :: maxit            !! optimizer step limit
        real(dp), intent(in) :: tol              !! infinity-norm gradient tolerance
        integer, intent(out) :: iterations      !! accepted iterations
        real(dp), intent(out) :: gradnorm        !! score infinity norm
        logical, intent(out) :: success         !! converged flag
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
        call hurdle_loglike_score(y,x,z,off,model,zero_power,theta,ll,score,valid)
        if (.not. valid) then
            gradnorm=huge(1.0_dp)
            return
        end if
        g=-score
        do it=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tol) then
                success=.true.
                return
            end if
            ! Let the analytical Newton refinement finish near a stationary point.
            if (maxit>=30 .and. gradnorm<=1.0e-3_dp) return
            direction=-matmul(hinv,g)
            derivative=dot_product(g,direction)
            if (derivative>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                hinv=unit
                direction=-g
                derivative=-dot_product(g,g)
            end if
            step=1.0_dp
            accepted=.false.
            do trial_index=1,60
                trial=theta+step*direction
                call hurdle_loglike_score(y,x,z,off,model,zero_power,trial,newll,new_score,trial_valid)
                if (trial_valid) then
                    if (-newll<=-ll+1.0e-4_dp*step*derivative) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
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
        if (gradnorm<=tol) success=.true.
    end subroutine optimize_hurdle
    subroutine polish_hurdle(y,x,z,off,model,zero_power,theta,tol,gradnorm,success)
        !! Newton polishing with the analytical Hessian and monotone line search.
        !! This resolves tiny BFGS steps while avoiding false nonconvergence.
        real(dp), intent(in) :: y(:)             !! observed counts
        real(dp), intent(in) :: x(:,:)           !! count design
        real(dp), intent(in) :: z(:,:)           !! zero design
        real(dp), intent(in) :: off(:)           !! offsets
        character(len=*), intent(in) :: model   !! hurdle variant
        integer, intent(in) :: zero_power          !! NB-P zero-process likelihood option
        real(dp), intent(inout) :: theta(:)      !! updated internal coefficients
        real(dp), intent(in) :: tol              !! score tolerance
        real(dp), intent(out) :: gradnorm        !! score infinity norm
        logical, intent(out) :: success         !! true if polished estimate converged
        real(dp), allocatable :: cov(:,:),score(:),trial(:),stepvec(:),other_score(:)
        real(dp) :: ll,newll,step
        logical :: valid,valid_trial
        integer :: it,j,info
        allocate(cov(size(theta),size(theta)))
        success=.false.
        do it=1,10
            call hurdle_loglike_score(y,x,z,off,model,zero_power,theta,ll,score,valid)
            if (.not. valid) return
            gradnorm=maxval(abs(score))
            if (gradnorm<=tol) then
                success=.true.
                return
            end if
            call hurdle_covariance(y,x,z,off,model,zero_power,theta,cov,info)
            if (info/=linalg_status_success) return
            stepvec=matmul(cov,score)
            step=1.0_dp
            do j=1,30
                trial=theta+step*stepvec
                call hurdle_loglike_score(y,x,z,off,model,zero_power,trial,newll,other_score,valid_trial)
                if (valid_trial) then
                    if (newll>=ll-1.0e-10_dp) exit
                end if
                step=0.5_dp*step
            end do
            if (j>30) return
            theta=trial
        end do
        call hurdle_loglike_score(y,x,z,off,model,zero_power,theta,ll,score,valid)
        if (valid) gradnorm=maxval(abs(score))
        success=valid .and. gradnorm<=tol
    end subroutine polish_hurdle
    subroutine hurdle_covariance(y,x,z,off,model,zero_power,theta,cov,status)
        !! Analytical observed Hessian, symmetric Cholesky inversion.
        real(dp), intent(in) :: y(:)             !! observed counts
        real(dp), intent(in) :: x(:,:)           !! count design
        real(dp), intent(in) :: z(:,:)           !! hurdle design
        real(dp), intent(in) :: off(:)           !! offsets
        character(len=*), intent(in) :: model   !! hurdle variant
        integer, intent(in) :: zero_power          !! NB-P zero-process likelihood option
        real(dp), intent(in) :: theta(:)         !! fitted internal parameters
        real(dp), intent(out) :: cov(:,:)        !! inverse Hessian
        integer, intent(out) :: status           !! 0 on success
        real(dp), allocatable :: score(:),hessian(:,:), &
            lower(:,:),e(:),intermediate(:),solution(:)
        real(dp) :: ll
        integer :: m,i,j
        logical :: valid
        m=size(theta)
        allocate(lower(m,m),e(m),intermediate(m),solution(m))
        status=-1
        call hurdle_loglike_score(y,x,z,off,model,zero_power,theta,ll,score,valid,information=hessian)
        if (.not.valid) return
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
    end subroutine hurdle_covariance
    subroutine hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        !! Retrieve underlying untruncated mean and censored-Poisson zero mean.
        class(hurdle_results), intent(in) :: self       !! successful hurdle model
        real(dp), intent(in) :: new_exog(:,:)           !! count design (nnew,k) or slopes if auto-constant
        real(dp), optional, intent(in) :: new_exog_zero(:,:) !! zero design, required if different in fit
        real(dp), optional, intent(in) :: offset(:)     !! common new offset
        real(dp), optional, intent(in) :: exposure(:)   !! common positive exposure
        real(dp), allocatable, intent(out) :: mu(:)      !! count base means
        real(dp), allocatable, intent(out) :: lambda(:)  !! zero-process Poisson means
        real(dp), allocatable :: etac(:),etaz(:),off(:)
        integer :: n,k,q,ibeta
        if (self%status/=0) error stop 'hurdle prediction: model not successfully fitted'
        n=size(new_exog,1)
        k=self%n_exog
        q=self%n_zero
        ibeta=q+1
        if (self%zero_dist=='negbin') ibeta=ibeta+1
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            etac=self%params(ibeta)+matmul(new_exog,self%params(ibeta+1:ibeta+k-1))
        else if (size(new_exog,2)==k) then
            etac=matmul(new_exog,self%params(ibeta:ibeta+k-1))
        else
            error stop 'hurdle prediction: incorrect count predictor columns'
        end if
        if (present(new_exog_zero)) then
            if (size(new_exog_zero,1)/=n .or. size(new_exog_zero,2)/=q) &
                error stop 'hurdle prediction: incorrect zero design shape'
            etaz=matmul(new_exog_zero,self%params(1:q))
        else if (self%default_zero_design) then
            if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
                etaz=self%params(1)+matmul(new_exog,self%params(2:q))
            else
                etaz=matmul(new_exog,self%params(1:q))
            end if
        else
            error stop 'hurdle prediction: new_exog_zero required for separate zero design'
        end if
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) error stop 'hurdle prediction: offset shape mismatch'
            if (.not. all(ieee_is_finite(offset))) error stop 'hurdle prediction: nonfinite offset'
            off=offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=n) error stop 'hurdle prediction: exposure shape mismatch'
            if (.not. all(ieee_is_finite(exposure))) error stop 'hurdle prediction: nonfinite exposure'
            if (any(exposure<=0.0_dp)) error stop 'hurdle prediction: exposure must be positive'
            off=off+log(exposure)
        end if
        etac=etac+off
        etaz=etaz+off
        if (.not. all(ieee_is_finite(etac)) .or. .not. all(ieee_is_finite(etaz)) .or. &
            any(abs(etac)>26.0_dp) .or. any(abs(etaz)>26.0_dp)) &
            error stop 'hurdle prediction: nonfinite or out-of-range linear predictor'
        mu=exp(etac)
        lambda=exp(etaz)
    end subroutine hurdle_components
    pure integer function count_power(self) result(p)
        !! Preserve legacy result objects initialized by setting model and alpha.
        class(hurdle_results), intent(in) :: self
        p=0
        if (self%model=='hnb1') p=1
        if (self%model=='hnb2') p=2
    end function count_power
    pure integer function gate_power(self) result(p)
        !! Older NB2 result objects may not have an explicit zero-power field.
        class(hurdle_results), intent(in) :: self
        p=0
        if (self%zero_dist=='negbin') then
            p=2
            if (self%pzero==1) p=1
        end if
    end function gate_power
    function hurdle_predict(self,new_exog,new_exog_zero,offset,exposure) result(pred)
        !! Unconditional expected count E[Y].
        class(hurdle_results), intent(in) :: self        !! fitted model
        real(dp), intent(in) :: new_exog(:,:)           !! count design
        real(dp), optional, intent(in) :: new_exog_zero(:,:) !! optional zero design
        real(dp), optional, intent(in) :: offset(:)     !! offset
        real(dp), optional, intent(in) :: exposure(:)   !! exposure
        real(dp), allocatable :: pred(:),mu(:),lambda(:)
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        pred=hurdle_mean_vector(lambda,mu,self%alpha,self%alpha_zero,count_power(self),gate_power(self))
    end function hurdle_predict
    function hurdle_predict_main(self,new_exog,new_exog_zero,offset,exposure) result(pred)
        !! Base count-model mu, NOT zero-truncated conditional mean.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: pred(:),lambda(:)
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,pred,lambda)
    end function hurdle_predict_main
    function hurdle_predict_zero_mean(self,new_exog,new_exog_zero,offset,exposure) result(pred)
        !! Censored zero-model underlying Poisson mean lambda.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: pred(:),mu(:)
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,pred)
    end function hurdle_predict_zero_mean
    function hurdle_predict_prob_zero(self,new_exog,new_exog_zero,offset,exposure) result(pred)
        !! Overall P(Y=0) = base P0(lambda,alpha_zero), not count-model P0(mu).
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: pred(:),mu(:),lambda(:)
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        pred=exp(base_logp0(lambda,self%alpha_zero,gate_power(self)))
    end function hurdle_predict_prob_zero
    function hurdle_variance(self,new_exog,new_exog_zero,offset,exposure) result(pred)
        !! Var[Y] from the unconditional second moment of truncated Poisson/NB-P.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: pred(:),mu(:),lambda(:),p(:),mean(:),d(:)
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        p=nonzero_probability(lambda,self%alpha_zero,gate_power(self))
        d=-expm1_small(base_logp0(mu,self%alpha,count_power(self)))
        mean=p*mu/d
        pred=p*(mu+mu**2+self%alpha*mu**count_power(self))/d-mean**2
        pred=max(0.0_dp,pred)
    end function hurdle_variance
    pure elemental real(dp) function hurdle_logpmf_one(count,mu,lambda,alpha,alpha_zero,p,pzero) result(out)
        !! Hurdle PMF: P0=base P0(lambda,alpha_zero); positive counts truncated at 0.
        integer, intent(in) :: count      !! negative values return -infinity
        real(dp), intent(in) :: mu        !! main base mean
        real(dp), intent(in) :: lambda    !! censored zero-model mean
        real(dp), intent(in) :: alpha_zero !! zero-process NB-P alpha or 0
        real(dp), intent(in) :: alpha     !! main NB-P alpha or 0
        integer, intent(in) :: p
        integer, intent(in) :: pzero
        out=ieee_value(0.0_dp,ieee_negative_inf)
        if (count<0) return
        if (count==0) then
            out=base_logp0(lambda,alpha_zero,pzero)
        else
            out=log_one_minus_exp_neg(-base_logp0(lambda,alpha_zero,pzero))+base_logpmf(count,mu,alpha,p) &
                -log_one_minus_exp_neg(-base_logp0(mu,alpha,p))
        end if
    end function hurdle_logpmf_one
    pure elemental real(dp) function hurdle_cdf_one(count,mu,lambda,alpha,alpha_zero,p,pzero) result(out)
        !! Inclusive unconditional count CDF, with zero-truncated main distribution.
        integer, intent(in) :: count      !! inclusive upper bound
        real(dp), intent(in) :: mu        !! count main mean
        real(dp), intent(in) :: lambda    !! zero model underlying mean
        real(dp), intent(in) :: alpha     !! main NB-P dispersion or zero
        real(dp), intent(in) :: alpha_zero !! zero-process NB-P dispersion or zero
        integer, intent(in) :: p
        integer, intent(in) :: pzero
        real(dp) :: fbase,p0,positive_cdf,beta_p,r
        out=0.0_dp
        if (count<0) return
        p0=exp(base_logp0(lambda,alpha_zero,pzero))
        if (count==0) then
            out=p0
            return
        end if
        if (alpha==0.0_dp) then
            fbase=gammaincc(real(count,dp)+1.0_dp,mu)
        else
            r=mu**(2-p)/alpha
            beta_p=1.0_dp/(1.0_dp+mu/r)
            fbase=betainc(r,real(count,dp)+1.0_dp,beta_p)
        end if
        positive_cdf=(fbase-exp(base_logp0(mu,alpha,p)))/ &
            (-expm1_small(base_logp0(mu,alpha,p)))
        out=max(0.0_dp,min(1.0_dp,p0+(1.0_dp-p0)*positive_cdf))
    end function hurdle_cdf_one
    function hurdle_logpmf(self,counts,new_exog,new_exog_zero,offset,exposure) result(logp)
        !! Log predicted unconditional probability at matched row counts.
        class(hurdle_results), intent(in) :: self
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: logp(:),mu(:),lambda(:)
        integer :: i
        if (size(counts)/=size(new_exog,1)) error stop 'hurdle logpmf: count shape mismatch'
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        allocate(logp(size(counts)))
        do i=1,size(counts)
            logp(i)=hurdle_logpmf_one(counts(i),mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self))
        end do
    end function hurdle_logpmf
    function hurdle_pmf(self,counts,new_exog,new_exog_zero,offset,exposure) result(p)
        !! Unconditional mass at matched row counts.
        class(hurdle_results), intent(in) :: self
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: p(:)
        p=exp(self%logpmf(counts,new_exog,new_exog_zero,offset,exposure))
    end function hurdle_pmf
    function hurdle_cdf(self,counts,new_exog,new_exog_zero,offset,exposure) result(p)
        !! Unconditional CDF Pr(Y <= count), including the zero hurdle mass.
        class(hurdle_results), intent(in) :: self
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: p(:),mu(:),lambda(:)
        integer :: i
        if (size(counts)/=size(new_exog,1)) error stop 'hurdle cdf: count shape mismatch'
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        allocate(p(size(counts)))
        do i=1,size(counts)
            p(i)=hurdle_cdf_one(counts(i),mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self))
        end do
    end function hurdle_cdf
    function hurdle_predict_prob(self,new_exog,max_count,new_exog_zero,offset,exposure) result(p)
        !! p(i,j+1)=Pr(Y_i=j), j=0,...,max_count.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        integer, intent(in) :: max_count
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        real(dp), allocatable :: p(:,:),mu(:),lambda(:)
        integer :: i,j
        if (max_count<0 .or. max_count==huge(0)) error stop 'hurdle predict_prob: invalid max_count'
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        allocate(p(size(mu),max_count+1))
        do j=0,max_count
            do i=1,size(mu)
                p(i,j+1)=exp(hurdle_logpmf_one(j,mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self)))
            end do
        end do
    end function hurdle_predict_prob
    function hurdle_joint_marginal_effects(self,new_exog,new_exog_zero,count_columns,gate_columns, &
        offset,exposure,confidence_level) result(eff)
        !! Total effect of changing the SAME covariate in count and gate designs.
        !! count_columns(j) and gate_columns(j) identify matched 1-based columns;
        !! neither intercepts nor offset/exposure are changed automatically.
        class(hurdle_results), intent(in) :: self       !! successful fitted count model
        real(dp), intent(in) :: new_exog(:,:)       !! count prediction design
        real(dp), optional, intent(in) :: new_exog_zero(:,:) !! gate design (default fitted convention)
        integer, intent(in) :: count_columns(:)     !! 1-based count columns of shared covariates
        integer, intent(in) :: gate_columns(:)      !! 1-based gate columns of same covariates
        real(dp), optional, intent(in) :: offset(:)  !! count log-offset; held fixed for effects
        real(dp), optional, intent(in) :: exposure(:) !! positive exposure; held fixed for effects
        real(dp), optional, intent(in) :: confidence_level !! two-sided Wald CI level (default 0.95)
        type(count_marginal_effects) :: eff           !! partial and combined effects and inference
        eff=hurdle_marginal_effects(self,new_exog,new_exog_zero,offset,exposure,confidence_level, &
            count_columns,gate_columns)
    end function hurdle_joint_marginal_effects
    function hurdle_marginal_effects(self,new_exog,new_exog_zero,offset,exposure,confidence_level, &
        joint_count_columns,joint_gate_columns) result(eff)
        !! Partial effects, pointwise/average delta-method SEs, and two-sided Wald CIs.
        !! Confidence calculations include all count, gate and dispersion parameters.
        class(hurdle_results), intent(in) :: self             !! successful fitted count model
        real(dp), intent(in) :: new_exog(:,:)          !! count prediction design (n,k)
        real(dp), optional, intent(in) :: new_exog_zero(:,:) !! zero/inflation prediction design
        real(dp), optional, intent(in) :: offset(:)    !! new prediction log-offset
        real(dp), optional, intent(in) :: exposure(:)  !! new positive exposure
        real(dp), optional, intent(in) :: confidence_level !! interval coverage, default 0.95
        integer, optional, intent(in) :: joint_count_columns(:) !! count design columns shared with gate
        integer, optional, intent(in) :: joint_gate_columns(:) !! corresponding gate design columns
        type(count_marginal_effects) :: eff,plus,minus
        type(hurdle_results) :: pert
        real(dp), allocatable :: jc(:,:,:),jg(:,:,:)
        real(dp) :: h,pj
        integer :: n,k,q,m,j,s,a,b
        eff=hurdle_marginal_point(self,new_exog,new_exog_zero,offset,exposure)
        n=size(eff%mean)
        k=size(eff%ame_count)
        q=size(eff%ame_gate)
        ! The reduced-Hessian covariance does not provide selection-adjusted
        ! delta-method inference. Never multiply trimmed NaN covariance
        ! entries and mistake the result for a zero standard error.
        select type (self)
        class is (hurdle_regularized_results)
            if (present(joint_count_columns).neqv.present(joint_gate_columns)) &
                error stop 'joint marginal effects: both column maps are required'
            if (present(joint_count_columns)) then
                s=size(joint_count_columns)
                if (s<1.or.size(joint_gate_columns)/=s) &
                    error stop 'joint marginal effects: nonempty equal-size maps required'
                if (any(joint_count_columns<1).or.any(joint_count_columns>k).or. &
                    any(joint_gate_columns<1).or.any(joint_gate_columns>q)) &
                    error stop 'joint marginal effects: column index outside design'
                do a=1,s
                    do b=a+1,s
                        if (joint_count_columns(a)==joint_count_columns(b).or. &
                            joint_gate_columns(a)==joint_gate_columns(b)) &
                            error stop 'joint marginal effects: repeated mapping column'
                    end do
                end do
                eff%joint_count_columns=joint_count_columns
                eff%joint_gate_columns=joint_gate_columns
                eff%dmean_dx_joint_count=eff%dmean_dx_count(:,joint_count_columns)
                eff%dmean_dx_joint_gate=eff%dmean_dx_gate(:,joint_gate_columns)
                eff%dmean_dx_joint=eff%dmean_dx_joint_count+eff%dmean_dx_joint_gate
                eff%ame_joint=sum(eff%dmean_dx_joint,dim=1)/real(n,dp)
            end if
            return
        end select
        m=size(self%params)
        allocate(jc(n,k,m),jg(n,q,m))
        do j=1,m
            pj=self%params(j)
            h=1.0e-5_dp*max(1.0_dp,abs(pj))
            ! Reported dispersion parameters are positive, not their internal logs.
            if (count_power(self)>0 .and. j==m) h=min(h,0.4_dp*pj)
            if (self%zero_dist=='negbin' .and. j==self%n_zero+1) h=min(h,0.4_dp*pj)
            pert=self
            pert%params(j)=pj+h
            if (count_power(self)>0 .and. j==m) pert%alpha=pert%params(j)
            if (self%zero_dist=='negbin' .and. j==self%n_zero+1) pert%alpha_zero=pert%params(j)
            plus=hurdle_marginal_point(pert,new_exog,new_exog_zero,offset,exposure)
            pert%params(j)=pj-h
            if (count_power(self)>0 .and. j==m) pert%alpha=pert%params(j)
            if (self%zero_dist=='negbin' .and. j==self%n_zero+1) pert%alpha_zero=pert%params(j)
            minus=hurdle_marginal_point(pert,new_exog,new_exog_zero,offset,exposure)
            jc(:,:,j)=(plus%dmean_dx_count-minus%dmean_dx_count)/(2.0_dp*h)
            jg(:,:,j)=(plus%dmean_dx_gate-minus%dmean_dx_gate)/(2.0_dp*h)
        end do
        call add_count_marginal_inference(eff,self%cov_params,jc,jg,confidence_level, &
            joint_count_columns,joint_gate_columns,df_inference=self%df_inference)
    end function hurdle_marginal_effects
    function hurdle_marginal_point(self,new_exog,new_exog_zero,offset,exposure) result(eff)
        !! Derivatives of E[Y]=(1-P0(lambda,alpha_zero))*mu/(1-P0(mu,alpha)).
        !! Count and hurdle designs are independent; combine effects manually if shared.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: new_exog(:,:)
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        type(count_marginal_effects) :: eff
        real(dp), allocatable :: mu(:),lambda(:),q(:),d(:),p(:),tmean(:)
        integer :: n,k,nz,j,ibeta
        call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        n=size(mu)
        if (n==0) error stop 'hurdle marginal_effects: at least one row required'
        k=self%n_exog
        nz=self%n_zero
        ibeta=nz+1
        if (self%zero_dist=='negbin') ibeta=ibeta+1
        allocate(eff%dmean_dx_count(n,k),eff%dmean_dx_gate(n,nz))
        q=exp(base_logp0(mu,self%alpha,count_power(self)))
        d=-expm1_small(base_logp0(mu,self%alpha,count_power(self)))
        p=nonzero_probability(lambda,self%alpha_zero,gate_power(self))
        tmean=mu/d
        eff%mean=p*tmean
        eff%dmean_deta_count=eff%mean*(1.0_dp+q*zero_eta_score(mu,self%alpha,count_power(self))/d)
        eff%dmean_deta_gate=-zero_eta_score(lambda,self%alpha_zero,gate_power(self))* &
            exp(base_logp0(lambda,self%alpha_zero,gate_power(self)))*tmean
        do j=1,k
            eff%dmean_dx_count(:,j)=eff%dmean_deta_count*self%params(ibeta+j-1)
        end do
        do j=1,nz
            eff%dmean_dx_gate(:,j)=eff%dmean_deta_gate*self%params(j)
        end do
        eff%ame_count=sum(eff%dmean_dx_count,dim=1)/real(n,dp)
        eff%ame_gate=sum(eff%dmean_dx_gate,dim=1)/real(n,dp)
    end function hurdle_marginal_point
    function hurdle_diagnose(self,y,uniforms,new_exog,new_exog_zero,offset,exposure) result(out)
        !! Descriptive residuals, PIT bands, and zero calibration for hurdle predictions.
        class(hurdle_results), intent(in) :: self
        real(dp), intent(in) :: y(:)
        real(dp), optional, intent(in) :: uniforms(:)  !! strict 0<U<1 jitter for RQR
        real(dp), optional, intent(in) :: new_exog(:,:) !! optional prediction design
        real(dp), optional, intent(in) :: new_exog_zero(:,:)
        real(dp), optional, intent(in) :: offset(:)
        real(dp), optional, intent(in) :: exposure(:)
        type(zero_inflated_diagnostics) :: out
        real(dp), allocatable :: mu(:),lambda(:),mean(:),v(:),p(:),d(:)
        real(dp) :: low,pit,zero_var
        integer :: n,i,k
        n=size(y)
        out%nobs=n
        if (self%status/=0) then
            out%message='Model not successfully fitted'
            return
        end if
        if (n<1 .or. .not. all(ieee_is_finite(y))) then
            out%message='Need a nonempty finite count vector'
            return
        end if
        if (any(y<0.0_dp) .or. any(y/=anint(y)) .or. any(y>real(huge(0)/2,dp))) then
            out%message='Counts must be nonnegative finite integers'
            return
        end if
        if (present(uniforms)) then
            if (size(uniforms)/=n) then
                out%message='Uniform vector size mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(uniforms))) then
                out%message='Nonfinite PIT uniforms'
                return
            end if
            if (any(uniforms<=0.0_dp) .or. any(uniforms>=1.0_dp)) then
                out%message='PIT uniforms must be strictly between 0 and 1'
                return
            end if
        end if
        if (present(new_exog)) then
            if (size(new_exog,1)/=n) then
                out%message='Prediction rows must match observed counts'
                return
            end if
            call hurdle_components(self,new_exog,new_exog_zero,offset,exposure,mu,lambda)
        else
            if (present(new_exog_zero) .or. present(offset) .or. present(exposure)) then
                out%message='new_exog required for zero design, offset or exposure'
                return
            end if
            if (n/=self%nobs) then
                out%message='Prediction rows differ from fitted data; supply new_exog'
                return
            end if
            mu=self%main_mean
            lambda=self%zero_mean
        end if
        allocate(out%pearson_resid(n),out%logpmf(n),out%prob_zero(n),out%pit_lower(n),out%pit_upper(n))
        if (present(uniforms)) allocate(out%quantile_resid(n))
        p=nonzero_probability(lambda,self%alpha_zero,gate_power(self))
        d=-expm1_small(base_logp0(mu,self%alpha,count_power(self)))
        mean=p*mu/d
        v=p*(mu+mu**2+self%alpha*mu**count_power(self))/d-mean**2
        if (any(v<=0.0_dp) .or. .not. all(ieee_is_finite(v))) then
            out%message='Invalid fitted variances'
            return
        end if
        out%pearson_resid=(y-mean)/sqrt(v)
        out%prob_zero=exp(base_logp0(lambda,self%alpha_zero,gate_power(self)))
        do i=1,n
            k=int(y(i))
            out%logpmf(i)=hurdle_logpmf_one(k,mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self))
            low=hurdle_cdf_one(k-1,mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self))
            out%pit_lower(i)=low
            out%pit_upper(i)=hurdle_cdf_one(k,mu(i),lambda(i),self%alpha,self%alpha_zero,count_power(self),gate_power(self))
            if (present(uniforms)) then
                pit=low+uniforms(i)*exp(out%logpmf(i))
                pit=max(tiny(1.0_dp),min(1.0_dp-epsilon(1.0_dp)/2.0_dp,pit))
                out%quantile_resid(i)=normal_ppf(pit)
            end if
        end do
        if (.not. all(ieee_is_finite(out%logpmf))) then
            out%message='Nonfinite predicted log probabilities'
            return
        end if
        if (present(uniforms)) then
            if (.not. all(ieee_is_finite(out%quantile_resid))) then
                out%message='Nonfinite randomized quantile residuals'
                return
            end if
        end if
        out%pearson_chi2=sum(out%pearson_resid**2)
        out%mean_log_score=sum(out%logpmf)/real(n,dp)
        out%observed_zero_rate=real(count(y==0.0_dp),dp)/real(n,dp)
        out%expected_zero_rate=sum(out%prob_zero)/real(n,dp)
        zero_var=sum(out%prob_zero*(1.0_dp-out%prob_zero))
        if (zero_var>0.0_dp) &
            out%zero_count_z=(real(count(y==0.0_dp),dp)-sum(out%prob_zero))/sqrt(zero_var)
        out%status=0
        out%message='OK'
    end function hurdle_diagnose
    function hurdle_wild_bootstrap(self,n_reps,seed,confidence_level,simultaneous,null_value) result(boot)
        !! Fast one-way cluster score-multiplier inference for fitted coefficients.
        !! Does not refit under the null; unsuitable as a substitute for a restricted bootstrap.
        class(hurdle_results), intent(in) :: self             !! fitted count model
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
    end function hurdle_wild_bootstrap

    function hurdle_restricted_wild_bootstrap(self,parameter_index,null_value, &
        n_reps,seed,confidence_level,max_iter,tol,statistic, &
        checkpoint_file,resume_checkpoint,checkpoint_every) result(boot)
        !! Null-constrained one-way wild-gradient bootstrap with NONLINEAR MLE refitting.
        class(hurdle_results), intent(in) :: self !! successful one-way cluster fit
        integer, intent(in) :: parameter_index !! 1-based position in self%params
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
        logical :: log_dispersion,zero_nb
        integer :: p,q
        if (self%status/=0 .or. self%cov_type/='cluster') then
            boot%message='restricted_wild_bootstrap requires a successful one-way cluster fit'
            return
        end if
        if (.not. allocated(self%bootstrap_y)) then
            boot%message='restricted_wild_bootstrap: original fitted data unavailable'
            return
        end if
        p=size(self%params)
        q=self%n_zero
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
        zero_nb=self%zero_dist=='negbin'
        log_dispersion=(zero_nb .and. parameter_index==q+1) .or. &
            (count_power(self)>0 .and. parameter_index==p)
        if (log_dispersion) then
            if (target<=0.0_dp) then
                boot%message='restricted_wild_bootstrap: NB-P alpha null must be positive'
                return
            end if
            target=log(target)
        end if
        initial=self%params
        if (zero_nb) initial(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) initial(p)=log(self%alpha)
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(20,0,count_power(self)==1)+merge(40,0, &
                gate_power(self)==1),dp), &
                real(merge(1,0,zero_nb),dp),real(size(self%bootstrap_x,1),dp), &
                real(size(self%bootstrap_x,2),dp),real(size(self%bootstrap_gate,2),dp), &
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
            if (zero_nb .and. parameter_index/=q+1) &
                boot%restricted_params(q+1)=exp(boot%restricted_params(q+1))
            if (count_power(self)>0 .and. parameter_index/=p) &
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
            call hurdle_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function hurdle_restricted_wild_bootstrap
    function hurdle_restricted_wild_confidence_set(self,parameter_index,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,boundary_tol,max_refinements, &
        checkpoint_file,resume_checkpoint,checkpoint_every) result(ci)
        !! Grid-invert restricted wild weighted likelihood refit tests.
        class(hurdle_results), intent(in) :: self     !! successful one-way clustered fit
        integer, intent(in) :: parameter_index      !! index of parameter in params (1 based)
        real(dp), intent(in) :: null_grid(:)        !! sorted null hypotheses on reported scale
        integer, optional, intent(in) :: n_reps     !! draws per null
        integer, optional, intent(in) :: seed       !! common seed at each grid point
        real(dp), optional, intent(in) :: confidence_level !! requested coverage
        integer, optional, intent(in) :: max_iter   !! nonlinear optimizer cap
        real(dp), optional, intent(in) :: tol       !! free-score tolerance
        character(len=*), optional, intent(in) :: statistic !! score, coefficient, studentized
        real(dp), optional, intent(in) :: boundary_tol !! target refined boundary width, reported units
        integer, optional, intent(in) :: max_refinements !! max adaptive bisection rounds
        character(len=*), optional, intent(in) :: checkpoint_file !! per-null durable caches for full grid
        logical, optional, intent(in) :: resume_checkpoint !! rebuild inversion from saved null draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between checkpoint writes
        type(count_bootstrap_confidence_set) :: ci !! confidence-set approximation
        real(dp), allocatable :: initial(:),cache_context(:)
        logical :: log_dispersion,zero_nb
        integer :: p,q
        if (self%status/=0 .or. self%cov_type/='cluster') then
            ci%message='restricted_wild_confidence_set requires successful one-way cluster fit'
            return
        end if
        if (.not. allocated(self%bootstrap_y)) then
            ci%message='restricted_wild_confidence_set: original fitted data unavailable'
            return
        end if
        p=size(self%params)
        q=self%n_zero
        if (parameter_index<1 .or. parameter_index>p) then
            ci%message='restricted_wild_confidence_set: parameter index out of range'
            return
        end if
        zero_nb=self%zero_dist=='negbin'
        log_dispersion=(zero_nb .and. parameter_index==q+1) .or. &
            (count_power(self)>0 .and. parameter_index==p)
        initial=self%params
        if (zero_nb) initial(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) initial(p)=log(self%alpha)
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(20,0,count_power(self)==1)+merge(40,0, &
                gate_power(self)==1),dp), &
                real(merge(1,0,zero_nb),dp),real(size(self%bootstrap_x,1),dp), &
                real(size(self%bootstrap_x,2),dp),real(size(self%bootstrap_gate,2),dp), &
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
            real(dp), intent(out) :: ll       !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! sample score
            logical, intent(out) :: valid     !! score and log likelihood finite
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! individual scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! individual log likelihood
            call hurdle_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function hurdle_restricted_wild_confidence_set

    function hurdle_parametric_lr_bootstrap(self,parameter_index,null_value, &
        n_reps,seed,confidence_level,max_iter,tol,checkpoint_file,resume_checkpoint,checkpoint_every) result(boot)
        !! Null parametric LR bootstrap with simulated censored-zero / positive counts.
        !! Assumes independent observations conditional on fitted predictors.
        class(hurdle_results), intent(in) :: self !! successful fitted model
        integer, intent(in) :: parameter_index      !! tested parameter position, 1-based
        real(dp), optional, intent(in) :: null_value !! null on reported coefficient scale
        integer, optional, intent(in) :: n_reps       !! synthetic data sets, default 199
        integer, optional, intent(in) :: seed         !! Park-Miller deterministic seed
        real(dp), optional, intent(in) :: confidence_level !! LR percentile level
        integer, optional, intent(in) :: max_iter     !! optimizer iteration cap for each refit
        real(dp), optional, intent(in) :: tol          !! gradient infinity norm tolerance
        character(len=*), optional, intent(in) :: checkpoint_file !! durable checkpoint base path
        logical, optional, intent(in) :: resume_checkpoint !! resume a matching saved run
        integer, optional, intent(in) :: checkpoint_every !! draws between durable checkpoint writes
        type(count_parametric_lr_results) :: boot    !! parametric likelihood-ratio test
        real(dp), allocatable :: initial(:),cache_context(:)
        real(dp) :: target
        logical :: log_dispersion,zero_nb
        integer :: p,q
        if (self%status/=0 .or. .not. allocated(self%bootstrap_y)) then
            boot%message='parametric_lr_bootstrap requires a successful fit with stored data'
            return
        end if
        p=size(self%params)
        q=self%n_zero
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
        zero_nb=self%zero_dist=='negbin'
        log_dispersion=(zero_nb .and. parameter_index==q+1) .or. &
            (count_power(self)>0 .and. parameter_index==p)
        if (log_dispersion) then
            if (target<=0.0_dp) then
                boot%message='parametric_lr_bootstrap: dispersion null must be positive'
                return
            end if
            target=log(target)
        end if
        initial=self%params
        if (zero_nb) initial(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) initial(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            boot%message='Checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(2,0,zero_nb)+merge(20,0, &
                count_power(self)==1)+merge(40,0,gate_power(self)==1),dp), &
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
            if (zero_nb .and. parameter_index/=q+1) &
                boot%restricted_params(q+1)=exp(boot%restricted_params(q+1))
            if (count_power(self)>0 .and. parameter_index/=p) &
                boot%restricted_params(p)=exp(boot%restricted_params(p))
        end if
    contains
        subroutine likelihood(y,theta,ll,score,valid)
            real(dp), intent(in) :: y(:)                !! original or simulated responses
            real(dp), intent(in) :: theta(:)            !! internal parameter vector
            real(dp), intent(out) :: ll                 !! log likelihood for the sample
            real(dp), allocatable, intent(out) :: score(:) !! analytic likelihood score
            logical, intent(out) :: valid               !! objective and score finite
            call hurdle_loglike_score(y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid)
        end subroutine likelihood
        subroutine simulate(theta,rng,y,valid)
            real(dp), intent(in) :: theta(:)            !! null parameters, internal scale
            integer, intent(inout) :: rng               !! deterministic PRNG state
            real(dp), allocatable, intent(out) :: y(:)  !! synthetic counts
            logical, intent(out) :: valid               !! true if count simulation worked
            call count_simulate_model(theta,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,zero_nb,rng,y,valid,pzero=gate_power(self))
        end subroutine simulate
    end function hurdle_parametric_lr_bootstrap

    function hurdle_parametric_lr_confidence_set(self,parameter_index,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,boundary_tol,max_refinements, &
        adaptive_reps,max_reps,batch_reps,mc_sequence,mc_error_rate,mc_control, &
        certification_aware,max_total_reps,checkpoint_file,resume_checkpoint) result(ci)
        !! Invert null-model parametric LR bootstrap on reported-scale coefficient grid.
        class(hurdle_results), intent(in) :: self   !! existing successful hurdle fit
        integer, intent(in) :: parameter_index     !! 1-based reported parameter position
        real(dp), intent(in) :: null_grid(:)       !! null grid, strictly increasing
        integer, optional, intent(in) :: n_reps    !! independent count simulations per grid null
        integer, optional, intent(in) :: seed      !! reproducible null-specific streams when simultaneous
        real(dp), optional, intent(in) :: confidence_level !! requested nominal confidence
        integer, optional, intent(in) :: max_iter  !! optimizations per null and simulated dataset
        real(dp), optional, intent(in) :: tol      !! analytic-score convergence threshold
        real(dp), optional, intent(in) :: boundary_tol !! desired bracket width
        integer, optional, intent(in) :: max_refinements !! max number of adaptive bisection rounds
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
        type(count_bootstrap_confidence_set) :: ci  !! confidence set with MC diagnostics
        real(dp), allocatable :: initial(:),cache_context(:)
        integer :: p,q
        logical :: log_dispersion,zero_nb
        ci%test_method='parametric_lr'
        if (self%status/=0 .or. .not. allocated(self%bootstrap_y)) then
            ci%message='parametric_lr_confidence_set requires successful stored fit'
            return
        end if
        p=size(self%params)
        q=self%n_zero
        if (parameter_index<1 .or. parameter_index>p) then
            ci%message='parametric_lr_confidence_set: parameter index out of range'
            return
        end if
        zero_nb=self%zero_dist=='negbin'
        log_dispersion=(zero_nb .and. parameter_index==q+1) .or. &
            (count_power(self)>0 .and. parameter_index==p)
        initial=self%params
        if (zero_nb) initial(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) initial(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. present(resume_checkpoint)) then
            ci%message='CI checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(2,0,zero_nb)+merge(20,0, &
                count_power(self)==1)+merge(40,0,gate_power(self)==1),dp), &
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
            real(dp), intent(in) :: y(:)                   !! original or generated counts
            real(dp), intent(in) :: theta(:)               !! internal parameter scale
            real(dp), intent(out) :: ll                    !! combined log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! gradient of log likelihood
            logical, intent(out) :: valid                  !! likelihood and gradient finite
            call hurdle_loglike_score(y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid)
        end subroutine likelihood
        subroutine simulate(theta,rng,y,valid)
            real(dp), intent(in) :: theta(:)               !! restricted internal coefficients
            integer, intent(inout) :: rng                  !! isolated local RNG state
            real(dp), allocatable, intent(out) :: y(:)     !! synthetic count response
            logical, intent(out) :: valid                  !! sample generation success
            call count_simulate_model(theta,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,zero_nb,rng,y,valid,pzero=gate_power(self))
        end subroutine simulate
    end function hurdle_parametric_lr_confidence_set
    function hurdle_joint_wald_test(self,restriction,target) result(test)
        !! Joint Wald test on the reported parameter scale, including alpha(s).
        class(hurdle_results), intent(in) :: self    !! successful hurdle fit
        real(dp), intent(in) :: restriction(:,:)     !! q by p contrast matrix
        real(dp), intent(in) :: target(:)            !! q null values
        type(count_joint_wald_results) :: test      !! Wald inference result
        if (self%status/=0) then
            test%message='Joint Wald test requires a successful hurdle fit'
            return
        end if
        select type (self)
        class is (hurdle_regularized_results)
            test%message='Ordinary joint Wald inference is unavailable for L1 hurdle fits'
            return
        end select
        test=count_joint_wald_test(self%params,self%cov_params,restriction,target,self%df_inference)
    end function hurdle_joint_wald_test

    function hurdle_joint_restricted_wild_bootstrap(self,restriction,target, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every) result(test)
        !! Null-constrained, one-way cluster-weighted nonlinear hurdle refits.
        class(hurdle_results), intent(in) :: self    !! fitted one-way cluster model
        real(dp), intent(in) :: restriction(:,:)     !! q by p linear contrasts
        real(dp), intent(in) :: target(:)            !! q null targets
        integer, optional, intent(in) :: n_reps      !! refit attempts, default 199
        integer, optional, intent(in) :: seed        !! deterministic RNG seed
        real(dp), optional, intent(in) :: confidence_level !! nominal region coverage
        integer, optional, intent(in) :: max_iter    !! nonlinear BFGS cap
        character(len=*), optional, intent(in) :: statistic !! fixed (default) or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! durable two-slot cache prefix
        logical, optional, intent(in) :: resume_checkpoint !! reuse earlier attempted draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between saves
        real(dp), optional, intent(in) :: tol        !! projected-score tolerance
        type(count_joint_wild_results) :: test      !! Wald and bootstrap inference
        real(dp), allocatable :: start(:),cache_context(:)
        integer :: p,q
        logical :: zero_nb
        if (self%status/=0 .or. self%cov_type/='cluster') then
            test%message='Joint wild bootstrap requires a successful one-way cluster fit'
            return
        end if
        if (.not.allocated(self%bootstrap_y) .or. .not.allocated(self%cluster_ids)) then
            test%message='Joint wild bootstrap: stored hurdle data or cluster IDs missing'
            return
        end if
        p=size(self%params)
        q=self%n_zero
        if (size(restriction,2)/=p) then
            test%message='Joint wild bootstrap: wrong restriction matrix shape'
            return
        end if
        zero_nb=(self%zero_dist=='negbin')
        if (zero_nb) then
            if (any(abs(restriction(:,q+1))>1.0e-14_dp)) then
                test%message='Joint wild bootstrap: zero-process NB-P alpha restriction not supported'
                return
            end if
        end if
        if (count_power(self)>0) then
            if (any(abs(restriction(:,p))>1.0e-14_dp)) then
                test%message='Joint wild bootstrap: count-process NB-P alpha restriction not supported'
                return
            end if
        end if
        start=self%params
        if (zero_nb) start(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) start(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            test%message='Joint bootstrap checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(20,0,count_power(self)==1)+merge(40,0, &
                gate_power(self)==1),dp), &
                real(merge(1,0,zero_nb),dp),real(size(self%bootstrap_x,1),dp), &
                real(size(self%bootstrap_x,2),dp),real(size(self%bootstrap_gate,2),dp), &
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
            if (zero_nb) test%restricted_params(q+1)=exp(test%restricted_params(q+1))
            if (count_power(self)>0) test%restricted_params(p)=exp(test%restricted_params(p))
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:)                !! internal hurdle parameters
            real(dp), intent(out) :: ll                      !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:)   !! analytic score
            logical, intent(out) :: valid                    !! valid evaluation
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:)      !! n contributions
            call hurdle_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function hurdle_joint_restricted_wild_bootstrap

    function hurdle_joint_wild_confidence_region(self,restriction,targets, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every,adaptive_reps,max_reps,batch_reps, &
        mc_control,mc_error_rate,edges,max_refinements,boundary_tol,max_total_reps) result(region)
        !! Invert joint tests on the caller-supplied columns of null vectors.
        class(hurdle_results), intent(in) :: self     !! successful one-way clustered hurdle fit
        real(dp), intent(in) :: restriction(:,:)      !! q by p matrix
        real(dp), intent(in) :: targets(:,:)           !! q by m null vectors
        integer, optional, intent(in) :: n_reps       !! refits per null
        integer, optional, intent(in) :: seed         !! RNG seed for common random numbers
        real(dp), optional, intent(in) :: confidence_level !! region confidence level
        integer, optional, intent(in) :: max_iter     !! optimizer maximum iterations
        character(len=*), optional, intent(in) :: statistic !! fixed (default) or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! durable two-slot cache prefix
        logical, optional, intent(in) :: resume_checkpoint !! reuse earlier attempted draws
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between saves
        real(dp), optional, intent(in) :: tol         !! optimizer tolerance
        logical, optional, intent(in) :: adaptive_reps !! enable adaptive batched draws
        integer, optional, intent(in) :: max_reps !! per-null attempted-draw ceiling
        integer, optional, intent(in) :: batch_reps !! additional attempts in each batch
        character(len=*), optional, intent(in) :: mc_control !! simultaneous or pointwise CS
        real(dp), optional, intent(in) :: mc_error_rate !! global MC error budget
        integer, optional, intent(in) :: edges(:,:) !! (2,E), initial candidate adjacency
        integer, optional, intent(in) :: max_refinements !! certified-edge midpoint cap
        real(dp), optional, intent(in) :: boundary_tol !! minimum edge length to bisect
        integer, optional, intent(in) :: max_total_reps !! all-null global attempted-draw cap
        type(count_joint_region_results) :: region  !! grid membership
        real(dp), allocatable :: start(:),cache_context(:)
        integer :: p,q
        logical :: zero_nb
        if (self%status/=0 .or. self%cov_type/='cluster') then
            region%message='Joint confidence region requires a successful one-way cluster fit'
            return
        end if
        p=size(self%params)
        q=self%n_zero
        if (size(restriction,2)/=p) then
            region%message='Joint confidence region: wrong restriction columns'
            return
        end if
        zero_nb=(self%zero_dist=='negbin')
        if (zero_nb) then
            if (any(abs(restriction(:,q+1))>1.0e-14_dp)) then
                region%message='Joint confidence region: zero-process NB-P alpha unsupported'
                return
            end if
        end if
        if (count_power(self)>0) then
            if (any(abs(restriction(:,p))>1.0e-14_dp)) then
                region%message='Joint confidence region: count-process NB-P alpha unsupported'
                return
            end if
        end if
        start=self%params
        if (zero_nb) start(q+1)=log(self%alpha_zero)
        if (count_power(self)>0) start(p)=log(self%alpha)
        if (.not.present(checkpoint_file) .and. &
            (present(resume_checkpoint) .or. present(checkpoint_every))) then
            region%message='Joint region checkpoint options require checkpoint_file'
            return
        end if
        if (present(checkpoint_file)) then
            cache_context=[real(merge(4,3,count_power(self)>0)+merge(20,0,count_power(self)==1)+merge(40,0, &
                gate_power(self)==1),dp), &
                real(merge(1,0,zero_nb),dp),real(size(self%bootstrap_x,1),dp), &
                real(size(self%bootstrap_x,2),dp),real(size(self%bootstrap_gate,2),dp), &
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
            real(dp), intent(in) :: theta(:)             !! internal hurdle parameters
            real(dp), intent(out) :: ll                   !! total log likelihood
            real(dp), allocatable, intent(out) :: score(:) !! analytic score
            logical, intent(out) :: valid                 !! admissible fit
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! per-row score
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! per-row log likelihood
            call hurdle_loglike_score(self%bootstrap_y,self%bootstrap_x,self%bootstrap_gate, &
                self%bootstrap_offset,self%model,gate_power(self),theta,ll,score,valid,score_obs,ll_obs)
        end subroutine likelihood
    end function hurdle_joint_wild_confidence_region
end module statsmodels_hurdle
