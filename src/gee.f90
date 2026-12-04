! SPDX-License-Identifier: MIT
! Selected statsmodels.genmod.generalized_estimating_equations.GEE algorithms.
! Marginal Gaussian, Bernoulli-logit, Poisson-log, Gamma-log and inverse-Gaussian-log regression with
! independence/exchangeable working correlation and cluster sandwich SEs.
module statsmodels_gee
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm_prediction, only: glm_prediction_mean
    use scifort_normal, only: normal_isf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: gee_fit, gee_weighted_fit, gee_results, gee_fit_regularized, gee_scad_fit, gee_regularized_results

    public :: gee_nested_fit, gee_nested_results
    public :: gee_unstructured_fit, gee_unstructured_results
    public :: gee_stationary_fit, gee_stationary_results
    ! Shared internals for the separate AR(1) module.
    public :: gee_cov_type_valid, gee_md_begin, gee_md_add, gee_select_covariance

    public :: gee_qic, gee_qic_results
    ! Internal matrix helpers shared with nested-model score tests.
    public :: nested_sort, nested_matrices, unstructured_matrices, stationary_matrices
    public :: gee_linear_solve, unstructured_cholesky
    public :: gee_prepare_precision_weights, gee_weighted_pearson_scale
    public :: gee_log_variance, gee_family_parameters_valid
    public :: gee_working, gee_positive_start, gee_extended_log_family, gee_positive_family
    public :: gee_new_link, gee_link_derivative

    type :: gee_qic_results
        real(dp) :: ql=0.0_dp              !! saturated-normalized quasi-likelihood
        real(dp) :: qic=0.0_dp
        real(dp) :: qicu=0.0_dp
        real(dp) :: trace_penalty=0.0_dp   !! effective trace, before multiplication by two
        real(dp) :: scale=0.0_dp
        integer :: nobs=0
        integer :: df=0
        integer :: n_step=0                !! zero means exact analytical quasi-likelihood
        logical :: scale_supplied=.false. !! caller explicitly supplied common scale
        character(len=16) :: trace_method='statsmodels'
        character(len=16) :: cov_type='external'
        integer :: status=1
        character(len=160) :: message='Not evaluated'
    end type gee_qic_results

    type :: gee_results
        real(dp), allocatable :: params(:)        !! regression coefficients (p)
        real(dp), allocatable :: cov_robust(:,:)   !! cluster-sandwich covariance (p,p)
        real(dp), allocatable :: cov_naive(:,:)    !! model-based covariance (p,p)
        real(dp), allocatable :: cov_robust_bc(:,:) !! Mancl-DeRouen covariance when requested
        logical :: bias_reduced_available=.false.
        integer :: bias_reduced_failed_clusters=0 !! singular leave-one-cluster information
        character(len=16) :: cov_type='robust'   !! covariance used for inference
        real(dp), allocatable :: bse(:)           !! selected covariance standard errors (p)
        real(dp), allocatable :: zvalues(:)       !! robust z statistics (p)
        real(dp), allocatable :: pvalues(:)       !! two-sided normal p values (p)
        real(dp), allocatable :: fittedvalues(:)  !! fitted response means (n)
        logical :: weighted=.false.
        character(len=16) :: weight_mode='none'
        real(dp) :: weight_sum=0.0_dp
        real(dp) :: dep_params=0.0_dp            !! working association parameter
        ! Original-row time values are retained only for distance-based AR(1) covariance.
        real(dp), allocatable :: ar1_time(:)
        logical :: ar1_nogrid=.false.
        real(dp) :: alpha=1.0_dp                 !! Fixed NB2 variance parameter
        real(dp) :: var_power=1.5_dp             !! Tweedie variance exponent
        real(dp) :: scale=1.0_dp                 !! Dispersion estimate
        real(dp) :: score_inf_norm=0.0_dp       !! maximum absolute final score
        integer :: nobs=0                       !! response observations
        integer :: n_groups=0                   !! independent clusters
        integer :: iterations=0                 !! Fisher-scoring iterations
        integer :: status=1                     !! 0 success; 1 bad input; 2 no convergence
        logical :: converged=.false.            !! true at convergence
        character(len=24) :: family='gaussian'  !! gaussian, binomial, poisson, gamma, inverse_gaussian
        character(len=16) :: link=''             !! Empty denotes the historical family default
        character(len=16) :: cov_struct='independence' !! independence or exchangeable
        character(len=160) :: message='Not estimated'
    contains
        procedure :: predict => gee_predict
        procedure :: qic => gee_qic_from_fit
    end type gee_results

    type, extends(gee_results) :: gee_nested_results
        real(dp), allocatable :: raw_components(:)      !! untruncated moment estimates
        real(dp), allocatable :: variance_components(:) !! nonnegative, feasible components
        real(dp), allocatable :: correlations(:)        !! component fractions of Pearson scale
        integer(int64), allocatable :: pair_counts(:)  !! pairs sharing exactly each prefix
        integer, allocatable :: level_group_counts(:)  !! distinct prefixes at each level
        real(dp) :: pearson_scale=0.0_dp
        real(dp) :: residual_variance=0.0_dp
        integer :: initial_iterations=0
        logical :: clipped=.false.                     !! negative component was truncated
        logical :: projected=.false.                   !! residual variance floor was active
        logical :: robust_inference_available=.false.   !! at least two independent groups
    end type gee_nested_results

    type, extends(gee_results) :: gee_unstructured_results
        integer, allocatable :: occasions(:)           !! sorted observed occasion labels
        integer, allocatable :: pair_counts(:,:)       !! joint observation counts, including diagonal
        real(dp), allocatable :: raw_correlation(:,:)  !! pairwise moments before shrinkage
        real(dp), allocatable :: correlation(:,:)      !! positive definite working correlation
        real(dp) :: pearson_scale=0.0_dp
        real(dp) :: shrinkage=0.0_dp                   !! fraction shrunk toward identity
        integer :: ddof_association=0
        integer :: sparse_pairs=0                     !! unordered off-diagonal pairs with count <= ddof
        integer :: zero_variance_occasions=0
        integer :: initial_iterations=0
        logical :: projected=.false.
        logical :: robust_inference_available=.false.
    end type gee_unstructured_results

    type, extends(gee_results) :: gee_stationary_results
        real(dp), allocatable :: raw_correlation(:) !! lag 0:max_lag before shrinkage
        real(dp), allocatable :: correlation(:)     !! working correlation by lag
        integer(int64), allocatable :: pair_counts(:) !! lag 0 counts observations
        integer, allocatable :: lag_group_counts(:) !! clusters contributing to each lag
        integer :: max_lag=1
        integer :: unsupported_lags=0
        integer :: initial_iterations=0
        real(dp) :: pearson_scale=0.0_dp
        real(dp) :: shrinkage=0.0_dp
        logical :: grid=.false.
        logical :: projected=.false.
        logical :: zero_variance=.false.
        logical :: robust_inference_available=.false.
    end type gee_stationary_results

    type, extends(gee_results) :: gee_regularized_results
        !! Additional state for SCAD-penalized generalized estimating equations.
        real(dp) :: penalty_weight=0.0_dp    !! SCAD lambda; penalty is per cluster
        real(dp) :: scad_parameter=3.7_dp    !! SCAD shape, strictly greater than one
        integer :: n_selected=0              !! number of coefficients after thresholding
        real(dp), allocatable :: history(:,:) !! coefficients after each accepted step, (p,it)
        logical, allocatable :: selected(:)   !! final nonzero coefficient indicators (p)
    end type gee_regularized_results

    interface gee_scad_fit
        module procedure gee_fit_regularized
    end interface gee_scad_fit

contains

    function gee_qic_from_fit(self,y,x,scale,cov_type,trace_method,n_step) result(res)
        !! QIC at the original responses and design (in their original order).
        class(gee_results), intent(in) :: self
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: scale
        character(len=*), intent(in), optional :: cov_type
        character(len=*), intent(in), optional :: trace_method
        integer, intent(in), optional :: n_step
        type(gee_qic_results) :: res
        real(dp) :: phi
        character(len=16) :: ct
        call gee_qic_init(res)
        select type(self)
        class is (gee_regularized_results)
            res%message='QIC for penalized GEE requires a different effective degrees of freedom'
            return
        class default
        end select
        if (self%weighted) then
            res%message='Weighted GEE QIC is not implemented'
            return
        end if
        if (self%status/=0 .or. .not. self%converged) then
            res%message='QIC requires a converged GEE fit'
            return
        end if
        if (.not. allocated(self%fittedvalues) .or. .not. allocated(self%params)) then
            res%message='Missing fitted GEE means or coefficients'
            return
        end if
        if (size(y)/=self%nobs .or. size(x,2)/=size(self%params)) then
            res%message='QIC requires the original response and design dimensions'
            return
        end if
        phi=self%scale
        if (present(scale)) phi=scale
        ct=self%cov_type
        if (present(cov_type)) then
            select case (cov_type)
            case ('robust','naive','bias_reduced')
                ct=cov_type
            case default
                res%message='Unknown QIC covariance type'
                return
            end select
        end if
        if (ct/='naive' .and. self%n_groups<2) then
            res%message='Cluster covariance requires at least two independent groups'
            return
        end if
        select case (ct)
        case ('robust')
            if (.not. allocated(self%cov_robust)) then
                res%message='Robust covariance unavailable'
                return
            end if
            res=gee_qic(y,x,self%fittedvalues,self%cov_robust,self%family,phi,trace_method,n_step, &
                alpha=self%alpha,var_power=self%var_power,link=self%link)
        case ('naive')
            if (.not. allocated(self%cov_naive)) then
                res%message='Naive covariance unavailable'
                return
            end if
            res=gee_qic(y,x,self%fittedvalues,self%cov_naive,self%family,phi,trace_method,n_step, &
                alpha=self%alpha,var_power=self%var_power,link=self%link)
        case ('bias_reduced')
            if (.not. allocated(self%cov_robust_bc) .or. .not. self%bias_reduced_available) then
                res%message='Bias-reduced covariance unavailable'
                return
            end if
            res=gee_qic(y,x,self%fittedvalues,self%cov_robust_bc,self%family,phi,trace_method,n_step, &
                alpha=self%alpha,var_power=self%var_power,link=self%link)
        case default
            res%message='Unknown QIC covariance type'
            return
        end select
        res%cov_type=ct
        res%scale_supplied=present(scale)
    end function gee_qic_from_fit

    function gee_qic(y,x,mu,cov_params,family,scale,trace_method,n_step,alpha,var_power,link) result(res)
        !! Saturated-model-normalized quasi-likelihood and Pan-type criteria.
        !! Default trace reproduces statsmodels; independence trace is optional.
        !! n_step requests upstream truncated trapezoidal integration rather than exact QL.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: cov_params(:,:)
        character(len=*), intent(in) :: family
        real(dp), intent(in) :: scale
        character(len=*), intent(in), optional :: trace_method
        integer, intent(in), optional :: n_step
        real(dp), intent(in), optional :: alpha,var_power
        character(len=*), intent(in), optional :: link
        type(gee_qic_results) :: res
        type(gee_results) :: metadata
        real(dp), allocatable :: deriv(:)
        logical :: ok
        real(dp), allocatable :: weights(:), delta(:), u(:), v(:), omega(:,:), xs(:,:), scl(:), cv(:,:)
        real(dp) :: loss,t,dx,fac,val,z,series,term,ql,a,power,lr,rr,aa,bb
        integer :: n,p,i,j,k,steps
        call gee_qic_init(res)
        a=1.0_dp
        power=1.5_dp
        if (present(alpha)) a=alpha
        if (present(var_power)) power=var_power
        res%message='Invalid fixed NB2 alpha or Tweedie variance power'
        if (.not.gee_family_parameters_valid(family,a,power)) return
        metadata%family=family
        if (.not.gee_link_valid(metadata,link)) then
            res%message=metadata%message
            return
        end if
        n=size(y)
        p=size(x,2)
        if (n<1 .or. p<1 .or. size(mu)/=n .or. size(x,1)/=n .or. &
            size(cov_params,1)/=p .or. size(cov_params,2)/=p) then
            res%message='Require y(n), x(n,p), mu(n), cov_params(p,p)'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(mu)) .or. .not. all(ieee_is_finite(cov_params)) .or. &
            .not. ieee_is_finite(scale)) then
            res%message='Nonfinite QIC input or unavailable covariance'
            return
        end if
        if (scale<=0.0_dp) then
            res%message='QIC scale must be strictly positive'
            return
        end if
        if (present(trace_method)) then
            select case (trace_method)
            case ('statsmodels','independence')
                res%trace_method=trace_method
            case default
                res%message='Unknown QIC trace method'
                return
            end select
        end if
        steps=0
        if (present(n_step)) then
            if (n_step<2 .or. n_step>1000000) then
                res%message='QIC n_step must be between 2 and 1000000'
                return
            end if
            steps=n_step
        end if
        allocate(weights(n),delta(n),scl(p),xs(n,p),cv(p,p),omega(p,p))
        delta=mu-y
        loss=0.0_dp
        select case (family)
        case ('gaussian')
            weights=1.0_dp
            loss=0.5_dp*sum(delta*delta)
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp) .or. any(mu<=0.0_dp) .or. any(mu>=1.0_dp)) then
                res%message='Binomial QIC requires binary responses and strictly interior means'
                return
            end if
            weights=mu*(1.0_dp-mu)
            do i=1,n
                if (y(i)==0.0_dp) then
                    loss=loss-gee_qic_log1p(-mu(i))
                else
                    loss=loss-log(mu(i))
                end if
            end do
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y)) .or. any(mu<=0.0_dp)) then
                res%message='Poisson QIC requires nonnegative integer responses and positive means'
                return
            end if
            weights=mu
            do i=1,n
                if (y(i)==0.0_dp) then
                    loss=loss+mu(i)
                else if (abs(delta(i))<=0.125_dp*y(i)) then
                    ! z-log(1+z), evaluated without subtractive cancellation.
                    z=delta(i)/y(i)
                    term=z*z
                    series=0.0_dp
                    do k=2,32
                        series=series+term/real(k,dp)
                        term=-term*z
                    end do
                    loss=loss+y(i)*series
                else
                    loss=loss+(delta(i)-y(i)*(log(mu(i))-log(y(i))))
                end if
            end do
        case ('gamma','inverse_gaussian')
            if (any(y<=0.0_dp).or.any(mu<=0.0_dp)) then
                res%message='Gamma and inverse Gaussian QIC require positive responses and means'
                return
            end if
            if (family=='gamma') then
                weights=1.0_dp
                do i=1,n
                    z=(y(i)-mu(i))/mu(i)
                    if (abs(z)<=0.125_dp) then
                        ! z-log(1+z) without loss of precision near a perfect fit.
                        term=z*z
                        series=0.0_dp
                        do k=2,32
                            series=series+term/real(k,dp)
                            term=-term*z
                        end do
                        loss=loss+series
                    else
                        loss=loss+z+log(mu(i))-log(y(i))
                    end if
                end do
            else
                weights=1.0_dp/mu
                loss=0.5_dp*sum(((y-mu)/mu)**2/y)
            end if
        case ('negative_binomial','tweedie')
            if (any(y<0.0_dp).or.any(mu<=0.0_dp)) then
                res%message='NB2 and Tweedie QIC require nonnegative responses and positive means'
                return
            end if
            weights=mu*mu/gee_log_variance(family,mu,a,power)
            do i=1,n
                if (family=='negative_binomial') then
                    ! Use log1p for the second logarithm, including the mass at zero.
                    if (y(i)>0.0_dp) loss=loss+y(i)*(log(y(i))-log(mu(i)))
                    rr=(y(i)-mu(i))/(1.0_dp/a+mu(i))
                    if (rr<=-1.0_dp) then
                        loss=loss-(y(i)+1.0_dp/a)*(log(1.0_dp+a*y(i))-log(1.0_dp+a*mu(i)))
                    else
                        loss=loss-(y(i)+1.0_dp/a)*gee_qic_log1p(rr)
                    end if
                else if (y(i)==0.0_dp) then
                    loss=loss+mu(i)**(2.0_dp-power)/(2.0_dp-power)
                else
                    ! Half unit deviance in a local series around mu=y; avoids cancellation.
                    lr=log(mu(i))-log(y(i))
                    aa=2.0_dp-power
                    bb=1.0_dp-power
                    if (abs(lr)<0.5_dp) then
                        term=0.5_dp*lr*lr
                        series=term
                        do k=3,32
                            term=term*lr/real(k,dp)
                            series=series+term*(aa**(k-1)-bb**(k-1))
                        end do
                    else
                        series=gee_qic_expm1(aa*lr)/aa-gee_qic_expm1(bb*lr)/bb
                    end if
                    loss=loss+y(i)**aa*series
                end if
            end do
        case default
            res%message='Unsupported QIC family'  
            return
        end select
        ql=-loss/scale
        if (steps>0) then
            ! Same integration path and endpoint exclusion as statsmodels 0.14.6.
            allocate(u(n),v(n))
            dx=(1.0_dp+0.99999_dp)/real(steps-1,dp)
            ql=0.0_dp
            do k=1,steps
                t=0.5_dp*(1.0_dp-0.99999_dp+real(k-1,dp)*dx)
                if (k==steps) t=1.0_dp
                u=y+t*delta
                if (k==steps) u=mu
                select case (family)
                case ('gaussian')
                    v=1.0_dp
                case ('binomial')
                    u=max(epsilon(1.0_dp),min(1.0_dp-epsilon(1.0_dp),u))
                    v=u*(1.0_dp-u)
                case ('poisson')
                    ! For very small positive means, computing u by subtraction at
                    ! the final node can round to zero; the endpoint above avoids this.
                    v=u
                case ('gamma')
                    v=u*u
                case ('inverse_gaussian')
                    v=u*u*u
                case ('negative_binomial','tweedie')
                    v=gee_log_variance(family,u,a,power)
                end select
                if (any(v<=0.0_dp)) then
                    res%message='QIC quadrature variance underflow; use exact quasi-likelihood'
                    return
                end if
                val=-sum((delta*t)*(delta/v))/(2.0_dp*scale)
                fac=1.0_dp
                if (k==1 .or. k==steps) fac=0.5_dp
                ql=ql+fac*val*dx
            end do
        end if
        ! Normalize design columns before computing trace to avoid extreme
        ! cross-products caused solely by coefficient units.
        do j=1,p
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)==0.0_dp) scl(j)=1.0_dp
            xs(:,j)=x(:,j)/scl(j)
        end do
        do j=1,p
            cv(:,j)=cov_params(:,j)*scl*scl(j)
        end do
        ! Statsmodels forms D'D / scale, D = diag(dmu/deta) X.
        ! The independence-information alternative forms D'V^-1 D / scale.
        if (res%trace_method=='statsmodels') then
            if (gee_extended_log_family(family)) then
                weights=mu*mu
            else
                weights=weights*weights
            end if
        end if
        if (gee_new_link(family,metadata%link)) then
            allocate(deriv(n))
            call gee_link_derivative(family,metadata%link,mu,deriv,ok)
            if (.not.ok) then
                res%message='Invalid fitted means for QIC link'
                return
            end if
            weights=deriv**2
            if (res%trace_method=='independence'.and.family=='binomial') weights=weights/(mu*(1.0_dp-mu))
        end if
        omega=matmul(transpose(xs),xs*spread(weights,2,p))/scale
        res%trace_penalty=sum(omega*transpose(cv))
        res%ql=ql
        res%qic=-2.0_dp*ql+2.0_dp*res%trace_penalty
        res%qicu=-2.0_dp*ql+2.0_dp*real(p,dp)
        res%scale=scale
        res%scale_supplied=.true.
        res%nobs=n
        res%df=p
        res%n_step=steps
        if (.not. all(ieee_is_finite([res%ql,res%qic,res%qicu,res%trace_penalty]))) then
            call gee_qic_init(res)
            res%status=2
            res%message='QIC arithmetic overflow or nonfinite result'
            return
        end if
        res%status=0
        res%message='Success'
    end function gee_qic

    subroutine gee_qic_init(res)
        type(gee_qic_results), intent(out) :: res
        real(dp) :: nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%ql=nan
        res%qic=nan
        res%qicu=nan
        res%trace_penalty=nan
    end subroutine gee_qic_init

    pure function gee_qic_log1p(z) result(v)
        real(dp), intent(in) :: z
        real(dp) :: v,term
        integer :: k
        if (abs(z)>0.125_dp) then
            v=log(1.0_dp+z)
        else
            v=0.0_dp
            term=z
            do k=1,32
                v=v+term/real(k,dp)
                term=-term*z
            end do
        end if
    end function gee_qic_log1p

    function gee_fit(y, x, groups, family, cov_struct, offset, max_iter, tol,cov_type,weights, &
        weight_mode,fixed_rho,alpha,var_power,link,start_params) result(res)
        !! GEE with identity, logit or log links and Liang-Zeger cluster-sandwich covariance.
        !! The design matrix x includes an intercept column if desired.
        real(dp), intent(in) :: y(:)            !! response, length n
        real(dp), intent(in) :: x(:,:)          !! predictor matrix (n,p)
        integer, intent(in) :: groups(:)        !! arbitrary integer cluster labels, length n
        character(len=*), intent(in), optional :: family !! gaussian/binomial/poisson/gamma/inverse_gaussian
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable
        real(dp), intent(in), optional :: offset(:) !! fixed linear-predictor offsets, length n
        integer, intent(in), optional :: max_iter !! maximum Fisher-scoring updates, default 100
        real(dp), intent(in), optional :: tol      !! step convergence tolerance, default 1e-9
        character(len=*), intent(in), optional :: cov_type !! robust, naive or bias_reduced
        real(dp), intent(in), optional :: weights(:)
        character(len=*), intent(in), optional :: weight_mode
        real(dp), intent(in), optional :: fixed_rho
        real(dp), intent(in), optional :: alpha,var_power,start_params(:)
        character(len=*), intent(in), optional :: link
        type(gee_results) :: res
        real(dp), allocatable :: off(:), beta(:), mu(:), variance(:), deriv(:), pearson(:)
        real(dp), allocatable :: bread(:,:), score(:), delta(:), invbread(:,:), meat(:,:)
        integer, allocatable :: gindex(:), group_label(:), group_size(:)
        real(dp) :: rho, rho_new, scale, step, tolerance, cross, pairs, rsq, ss, corr_den
        integer :: n, p, i, j, it, g, ng, maxit, maxgroup
        logical :: ok, converged, exchangeable
        if (present(weights)) then
            res=gee_weighted_fit(y,x,groups,weights,family,cov_struct,offset,max_iter,tol,cov_type,weight_mode, &
                fixed_rho,alpha,var_power,link,start_params)
            return
        end if
        if (present(weight_mode).or.present(fixed_rho)) then
            res%message='Weight mode and fixed correlation require weights'
            return
        end if
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (.not. gee_cov_type_valid(res,cov_type)) return
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite responses or predictors'
            return
        end if
        if (present(family)) res%family=family
        if (present(alpha)) res%alpha=alpha
        if (present(var_power)) res%var_power=var_power
        if (.not.gee_family_parameters_valid(res%family,res%alpha,res%var_power)) then
            res%message='Invalid fixed NB2 alpha or Tweedie variance power'
            return
        end if
        if (.not.gee_link_valid(res,link)) return
        if (present(cov_struct)) res%cov_struct=cov_struct
        select case (trim(res%family))
        case ('gaussian')
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp)) then
                res%message='Binomial GEE currently requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y))) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case ('gamma','inverse_gaussian')
            if (any(y<=0.0_dp)) then
                res%message='Gamma and inverse Gaussian GEE require positive responses'
                return
            end if
        case ('negative_binomial','tweedie')
            if (any(y<0.0_dp)) then
                res%message='NB2 and Tweedie GEE require nonnegative responses'
                return
            end if
        case default
            res%message='Unsupported GEE family'
            return
        end select
        select case (trim(res%cov_struct))
        case ('independence')
            exchangeable=.false.
        case ('exchangeable')
            exchangeable=.true.
        case default
            res%message='Unsupported GEE working correlation'
            return
        end select
        allocate(off(n),gindex(n),group_label(n),group_size(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite GEE offsets'
                return
            end if
            off=offset
        end if
        ng=0
        group_size=0
        do i=1,n
            g=0
            do j=1,ng
                if (groups(i)==group_label(j)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                group_label(ng)=groups(i)
                g=ng
            end if
            gindex(i)=g
            group_size(g)=group_size(g)+1
        end do
        res%n_groups=ng
        maxgroup=maxval(group_size(1:ng))
        if (exchangeable .and. maxgroup<=1) then
            res%message='Exchangeable GEE requires repeated observations within clusters'
            return
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<=0 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid GEE optimizer settings'
            return
        end if
        allocate(beta(p),mu(n),variance(n),deriv(n),pearson(n), &
                 bread(p,p),score(p),delta(p),invbread(p,p),meat(p,p))
        beta=0.0_dp
        if (present(start_params)) then
            res%message='Invalid GEE starting coefficients'
            if (size(start_params)/=p.or..not.all(ieee_is_finite(start_params))) return
            beta=start_params
        else if (gee_new_link(res%family,res%link)) then
            call gee_new_link_start(y,x,off,res%family,res%link,beta,ok)
            if (.not.ok) then
                res%message='Unable to initialize GEE link; supply feasible start_params'
                return
            end if
        else if (gee_extended_log_family(res%family)) then
            call gee_positive_start(y,x,off,beta,ok)
            if (.not.ok) then
                res%message='Unable to initialize positive-response GEE'
                return
            end if
        end if
        rho=0.0_dp
        converged=.false.
        do it=1,maxit
            call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok,res%alpha,res%var_power,res%link)
            if (.not. ok) then
                res%message='GEE linear predictor overflow or invalid variance'
                return
            end if
            call gee_matrices(x,variance,deriv,pearson,gindex,ng,group_size,rho,bread,score)
            call gee_linear_solve(bread,score,delta,ok)
            if (.not. ok) then
                res%message='Singular GEE bread matrix'
                return
            end if
            step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
            if (gee_extended_log_family(res%family)) then
                step=min(step,2.0_dp/max(2.0_dp,maxval(abs(matmul(x,delta)))))
            end if
            if (gee_new_link(res%family,res%link)) then
                call gee_damped_update(y,x,off,beta,delta,res%family,res%link,step,ok)
                if (.not.ok) then
                    res%status=2
                    res%message='No feasible GEE scoring step'
                    return
                end if
            end if
            beta=beta+step*delta
            rho_new=rho
            if (exchangeable) then
                call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok,res%alpha,res%var_power,res%link)
                if (.not. ok) then
                    res%message='GEE mean update overflow'
                    return
                end if
                rsq=sum(pearson*pearson)
                scale=rsq/max(1.0_dp,real(n-p,dp))
                cross=0.0_dp
                pairs=0.0_dp
                do g=1,ng
                    ss=sum(pearson,mask=gindex==g)
                    cross=cross+0.5_dp*(ss*ss-sum(pearson*pearson,mask=gindex==g))
                    pairs=pairs+0.5_dp*real(group_size(g)*(group_size(g)-1),dp)
                end do
                if (pairs>real(p,dp) .and. scale>1.0e-14_dp) then
                    corr_den=scale*(pairs-real(p,dp))
                    rho_new=cross/corr_den
                    rho_new=max(-1.0_dp/real(maxgroup-1,dp)+1.0e-6_dp, &
                        min(1.0_dp-1.0e-6_dp,rho_new))
                else
                    rho_new=0.0_dp
                end if
            end if
            res%iterations=it
            if (maxval(abs(delta))*merge(1.0_dp,step,gee_new_link(res%family,res%link))<tolerance .and. &
                abs(rho_new-rho)<max(tolerance,1.0e-9_dp)) then
                rho=rho_new
                converged=.true.
                exit
            end if
            rho=rho_new
        end do
        call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok,res%alpha,res%var_power,res%link)
        if (.not. ok) then
            res%message='GEE final variance invalid'
            return
        end if
        call gee_matrices(x,variance,deriv,pearson,gindex,ng,group_size,rho,bread,score,meat)
        call gee_inverse(bread,invbread,ok)
        if (.not. ok) then
            res%message='GEE information singular at fitted coefficients'
            return
        end if
        res%params=beta
        res%fittedvalues=mu
        res%dep_params=rho
        if (res%family=='gaussian'.or.gee_positive_family(res%family)) then
            res%scale=sum(pearson*pearson)/real(n-p,dp)
        else
            res%scale=1.0_dp
        end if
        res%cov_naive=res%scale*invbread
        res%cov_robust=matmul(matmul(invbread,meat),invbread)
        res%bse=sqrt(max(0.0_dp,[(res%cov_robust(i,i),i=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do i=1,p
            if (res%bse(i)<=0.0_dp) cycle
            res%zvalues(i)=beta(i)/res%bse(i)
            res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
        end do
        res%score_inf_norm=maxval(abs(score))
        res%converged=converged
        if (converged) then
            res%status=0
            res%message='Converged'
        else
            res%status=2
            res%message='GEE iteration limit reached'
        end if
        if (res%cov_type=='bias_reduced') then
            block
                real(dp) :: total(p,p)
                total=bread
                call gee_md_begin(res,p)
                call gee_matrices(x,variance,deriv,pearson,gindex,ng,group_size,rho,bread,score, &
                    md_total=total,md=res)
            end block
        end if
        call gee_select_covariance(res)
    end function gee_fit

    function gee_weighted_fit(y,x,groups,weights,family,cov_struct,offset,max_iter,tol,cov_type, &
        weight_mode,fixed_rho,alpha,var_power,link,start_params) result(res)
        !! Precision weights (default) or right-weighted estimating equations.
        !! Work in normalized weights and scaled design coordinates.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in) :: weights(:)
        character(len=*), intent(in), optional :: family
        character(len=*), intent(in), optional :: cov_struct
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        character(len=*), intent(in), optional :: cov_type
        character(len=*), intent(in), optional :: weight_mode
        real(dp), intent(in), optional :: fixed_rho
        real(dp), intent(in), optional :: alpha,var_power,start_params(:)
        character(len=*), intent(in), optional :: link
        type(gee_results) :: res
        real(dp), allocatable :: xs(:,:),ys(:),off(:),w(:),rootw(:),scl(:),beta(:),delta(:),mu(:),v(:),dmu(:),z(:)
        real(dp), allocatable :: bread(:,:),ib(:,:),score(:),meat(:,:),total(:,:)
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:)
        real(dp) :: rho,rnew,lower,upper,tolerance,step,wmean,pscale,nan
        integer :: n,p,ng,i,j,maxgroup,maxit,it,phase
        logical :: ok,done,exchangeable,right,estimate
        n=size(y)
        p=size(x,2)
        res%nobs=n
        res%weighted=.true.
        res%weight_mode='precision'
        if (.not.gee_cov_type_valid(res,cov_type)) return
        if (present(weight_mode)) then
            select case(weight_mode)
            case('precision','right')
                res%weight_mode=weight_mode
            case default
                res%message='Unknown GEE weight mode'
                return
            end select
        end if
        right=res%weight_mode=='right'
        res%message='Require finite y, x, and strictly positive weights, n>p>=1'
        if (n<3.or.p<1.or.p>=n.or.size(x,1)/=n.or.size(groups)/=n.or.size(weights)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(weights))) return
        if (any(weights<=0.0_dp).or.maxval(weights)>1.0e60_dp.or.minval(weights)<1.0e-60_dp) return
        if (maxval(abs(y))>1.0e60_dp.or.maxval(abs(x))>1.0e60_dp) return
        if (present(family)) res%family=family
        if (present(alpha)) res%alpha=alpha
        if (present(var_power)) res%var_power=var_power
        if (.not.gee_family_parameters_valid(res%family,res%alpha,res%var_power)) then
            res%message='Invalid fixed NB2 alpha or Tweedie variance power'
            return
        end if
        if (.not.gee_link_valid(res,link)) return
        if (present(cov_struct)) res%cov_struct=cov_struct
        res%message='Unsupported family or invalid response'
        select case(res%family)
        case('gaussian')
        case('binomial')
            if (any(y/=0.0_dp.and.y/=1.0_dp)) return
        case('poisson')
            if (any(y<0.0_dp).or.any(y/=anint(y))) return
        case('gamma','inverse_gaussian')
            if (any(y<=0.0_dp)) return
        case('negative_binomial','tweedie')
            if (any(y<0.0_dp)) return
        case default
            return
        end select
        res%message='Weighted GEE supports independence and exchangeable correlation'
        select case(res%cov_struct)
        case('independence')
            exchangeable=.false.
        case('exchangeable')
            exchangeable=.true.
        case default
            return
        end select
        if (right.and.exchangeable.and.res%cov_type/='robust') then
            res%message='Right-weighted exchangeable GEE supports robust covariance only'
            return
        end if
        allocate(labels(n,1),ord(n),tmp(n),first(n+1))
        labels(:,1)=groups
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        ng=1
        first(1)=1
        do i=2,n
            if (groups(ord(i))==groups(ord(i-1))) cycle
            ng=ng+1
            first(ng)=i
        end do
        first(ng+1)=n+1
        maxgroup=maxval(first(2:ng+1)-first(1:ng))
        res%n_groups=ng
        if (exchangeable.and.maxgroup<2) then
            res%message='Exchangeable GEE requires repeated observations'
            return
        end if
        if (res%cov_type/='naive'.and.ng<2) then
            res%message='Cluster-robust covariance requires at least two clusters'
            return
        end if
        estimate=exchangeable.and..not.present(fixed_rho)
        lower=0.0_dp
        upper=0.0_dp
        if (exchangeable) then
            lower=-1.0_dp/real(maxgroup-1,dp)+1.0e-6_dp/real(maxgroup-1,dp)
            upper=1.0_dp-1.0e-6_dp
        end if
        rho=0.0_dp
        if (present(fixed_rho)) then
            if (.not.ieee_is_finite(fixed_rho)) return
            if (fixed_rho<lower.or.fixed_rho>upper) then
                res%message='Fixed GEE correlation is outside positive-definite bounds'
                return
            end if
            rho=fixed_rho
        end if
        tolerance=1.0e-9_dp
        maxit=200
        if (present(tol)) tolerance=tol
        if (present(max_iter)) maxit=max_iter
        res%message='Invalid weighted GEE optimizer settings'
        if (.not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp.or.maxit<1) return
        allocate(xs(n,p),ys(n),off(n),w(n),rootw(n),scl(p),beta(p),delta(p),mu(n),v(n),dmu(n),z(n), &
            bread(p,p),ib(p,p),score(p),meat(p,p),total(p,p))
        ys=y(ord)
        off=0.0_dp
        if (present(offset)) then
            res%message='Invalid weighted GEE offset'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset)).or.maxval(abs(offset))>1.0e60_dp) return
            off=offset(ord)
        end if
        do j=1,p
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)<1.0e-60_dp) then
                res%message='Zero or numerically tiny weighted GEE design column'
                return
            end if
            xs(:,j)=x(ord,j)/scl(j)
        end do
        wmean=sum(weights)/real(n,dp)
        res%weight_sum=sum(weights)
        w=weights(ord)/wmean
        rootw=sqrt(w)
        beta=0.0_dp
        if (present(start_params)) then
            res%message='Invalid weighted GEE starting coefficients'
            if (size(start_params)/=p.or..not.all(ieee_is_finite(start_params))) return
            beta=start_params*scl
        else if (gee_new_link(res%family,res%link)) then
            call gee_new_link_start(ys,xs,off,res%family,res%link,beta,ok,w)
            if (.not.ok) then
                res%message='Unable to initialize weighted GEE link; supply feasible start_params'
                return
            end if
        else if (gee_extended_log_family(res%family)) then
            call gee_positive_start(ys,xs,off,beta,ok,w)
            if (.not.ok) then
                res%message='Unable to initialize weighted positive-response GEE'
                return
            end if
        end if
        res%iterations=0
        ! Start from independent weighted GLM. Then fit requested correlation.
        do phase=1,2
            if (phase==1) then
                rnew=rho
                rho=0.0_dp
            else
                if (estimate) then
                    call gee_weighted_moments(z,w,rootw,first,ng,p,lower,upper,rho,pscale)
                else if (present(fixed_rho)) then
                    rho=fixed_rho
                end if
            end if
            done=.false.
            do it=1,maxit
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power,res%link)
                if (.not.ok) then
                    res%message='Invalid weighted GEE mean or variance'
                    return
                end if
                call gee_weighted_matrices(xs,v,dmu,z,w,rootw,first,ng,rho,right,bread,score)
                call gee_linear_solve(bread,score,delta,ok)
                if (.not.ok) then
                    res%message='Singular weighted GEE sensitivity'
                    return
                end if
                step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
                if (res%family=='gaussian'.and.res%link=='identity') step=1.0_dp
                if (gee_extended_log_family(res%family)) then
                    step=min(step,2.0_dp/max(2.0_dp,maxval(abs(matmul(xs,delta)))))
                end if
                if (gee_new_link(res%family,res%link)) then
                    call gee_damped_update(ys,xs,off,beta,delta,res%family,res%link,step,ok)
                    if (.not.ok) then
                        res%status=2
                        res%message='No feasible weighted GEE scoring step'
                        return
                    end if
                end if
                beta=beta+step*delta
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power,res%link)
                if (.not.ok) then
                    res%message='Invalid weighted GEE mean update'
                    return
                end if
                rnew=rho
                if (phase==2.and.estimate) &
                    call gee_weighted_moments(z,w,rootw,first,ng,p,lower,upper,rnew,pscale)
                done=maxval(abs(delta))*merge(1.0_dp,step,gee_new_link(res%family,res%link)) <= &
                    tolerance*(1.0_dp+maxval(abs(beta))).and.abs(rnew-rho)<=tolerance
                rho=rnew
                res%iterations=res%iterations+1
                if (done) exit
            end do
            if (.not.done) then
                res%status=2
                res%message='Weighted GEE iteration limit reached'
                return
            end if
            if (.not.exchangeable) exit
        end do
        call gee_weighted_matrices(xs,v,dmu,z,w,rootw,first,ng,rho,right,bread,score,meat)
        ! Do not symmetrize the inverse for right-weighted estimating equations.
        do j=1,p
            delta=0.0_dp
            delta(j)=1.0_dp
            call gee_linear_solve(bread,delta,ib(:,j),ok)
            if (.not.ok) then
                res%message='Singular final weighted GEE sensitivity'
                return
            end if
        end do
        res%params=beta/scl
        allocate(res%fittedvalues(n))
        res%fittedvalues(ord)=mu
        res%dep_params=rho
        res%scale=1.0_dp
        if (res%family=='gaussian'.or.gee_positive_family(res%family)) res%scale=gee_weighted_pearson_scale(z,w,p)
        res%cov_naive=res%scale*ib/wmean
        res%cov_robust=matmul(matmul(ib,meat),transpose(ib))
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        do j=1,p
            res%cov_naive(:,j)=res%cov_naive(:,j)/scl/scl(j)
            res%cov_robust(:,j)=res%cov_robust(:,j)/scl/scl(j)
        end do
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        if (right.and.exchangeable) res%cov_naive=nan
        if (ng<2) res%cov_robust=nan
        allocate(res%bse(p),res%zvalues(p),res%pvalues(p))
        res%bse=nan
        res%zvalues=nan
        res%pvalues=nan
        if (ng>1) then
            res%bse=sqrt(max(0.0_dp,[(res%cov_robust(j,j),j=1,p)]))
            do j=1,p
                if (res%bse(j)<=0.0_dp) cycle
                res%zvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end do
        end if
        res%score_inf_norm=maxval(abs(score))
        res%status=0
        res%converged=.true.
        res%message='Converged'
        if (res%cov_type=='bias_reduced') then
            total=bread
            call gee_md_begin(res,p)
            call gee_weighted_matrices(xs,v,dmu,z,w,rootw,first,ng,rho,right,bread,score,md_total=total,md=res)
        end if
        call gee_select_covariance(res,scl)
    end function gee_weighted_fit

    subroutine gee_weighted_moments(z,w,rootw,first,ng,p,lower,upper,rho,scale)
        !! Weighted Pearson variance and geometrically weighted pair moments.
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: rootw(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ng
        integer, intent(in) :: p
        real(dp), intent(in) :: lower
        real(dp), intent(in) :: upper
        real(dp), intent(out) :: rho
        real(dp), intent(out) :: scale
        real(dp) :: cross,pairw,pairs,sw,sz,a
        integer :: g,i,n,m
        n=size(z)
        scale=sum(w*z*z)/sum(w)*real(n,dp)/real(n-p,dp)
        cross=0.0_dp
        pairw=0.0_dp
        pairs=0.0_dp
        do g=1,ng
            sw=0.0_dp
            sz=0.0_dp
            m=first(g+1)-first(g)
            pairs=pairs+0.5_dp*real(m,dp)*real(m-1,dp)
            do i=first(g),first(g+1)-1
                a=rootw(i)*z(i)
                cross=cross+a*sz
                pairw=pairw+rootw(i)*sw
                sw=sw+rootw(i)
                sz=sz+a
            end do
        end do
        rho=0.0_dp
        if (pairs<=real(p,dp).or.pairw<=0.0_dp.or.scale<=1.0e-14_dp) return
        rho=max(lower,min(upper,cross/pairw/scale/(1.0_dp-real(p,dp)/pairs)))
    end subroutine gee_weighted_moments

    subroutine gee_weighted_matrices(x,v,dmu,z,w,rootw,first,ng,rho,right,bread,score,meat,md_total,md)
        !! Apply exchangeable inverse in O(n*p**2) time, no dense cluster matrices.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: dmu(:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: rootw(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ng
        real(dp), intent(in) :: rho
        logical, intent(in) :: right
        real(dp), intent(out) :: bread(:,:)
        real(dp), intent(out) :: score(:)
        real(dp), intent(out), optional :: meat(:,:)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2)),d(size(x,2)),left(size(x,2)),rr(size(x,2))
        real(dp) :: ml(size(x,2)),mr(size(x,2)),sg(size(x,2)),dl(size(x,2))
        real(dp) :: mz,r,den,fac,t
        integer :: g,i,j,m,p
        p=size(x,2)
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        fac=1.0_dp/(1.0_dp-rho)
        do g=1,ng
            m=first(g+1)-first(g)
            den=1.0_dp+real(m-1,dp)*rho
            bg=0.0_dp
            sg=0.0_dp
            ml=0.0_dp
            mr=0.0_dp
            mz=0.0_dp
            do i=first(g),first(g+1)-1
                d=x(i,:)*dmu(i)/sqrt(v(i))
                if (right) then
                    left=d
                    rr=w(i)*d
                    r=w(i)*z(i)
                else
                    left=rootw(i)*d
                    rr=left
                    r=rootw(i)*z(i)
                end if
                ! Center the rank-one part online. This avoids cancellation
                ! in the intercept direction for long, highly correlated clusters.
                t=real(i-first(g)+1,dp)
                dl=left-ml
                ml=ml+dl/t
                mr=mr+(rr-mr)/t
                mz=mz+(r-mz)/t
                sg=sg+dl*(r-mz)
                do j=1,p
                    bg(:,j)=bg(:,j)+dl*(rr(j)-mr(j))
                end do
            end do
            do j=1,p
                bg(:,j)=fac*bg(:,j)+(real(m,dp)/den)*ml*mr(j)
            end do
            sg=fac*sg+(real(m,dp)/den)*ml*mz
            bread=bread+bg
            score=score+sg
            if (present(meat)) then
                do j=1,p
                    meat(:,j)=meat(:,j)+sg*sg(j)
                end do
            end if
            if (present(md)) call gee_md_add(md,md_total,bg,sg)
        end do
    end subroutine gee_weighted_matrices

    logical function gee_prepare_precision_weights(res,weights,ord,w,rootw,wmean) result(ok)
        class(gee_results), intent(inout) :: res
        real(dp), intent(in), optional :: weights(:)
        integer, intent(in) :: ord(:)
        real(dp), allocatable, intent(out) :: w(:),rootw(:)
        real(dp), intent(out) :: wmean
        integer :: n
        n=size(ord)
        ok=.false.
        wmean=1.0_dp
        allocate(w(n),rootw(n))
        w=1.0_dp
        if (present(weights)) then
            res%weighted=.true.
            res%weight_mode='precision'
            res%message='Require finite weights in [1e-60,1e60], length n'
            if (size(weights)/=n) return
            if (.not.all(ieee_is_finite(weights))) return
            if (minval(weights)<1.0e-60_dp.or.maxval(weights)>1.0e60_dp) return
            res%weight_sum=sum(weights)
            wmean=res%weight_sum/real(n,dp)
            w=weights(ord)/wmean
            if (res%n_groups<2.and.res%cov_type/='naive') then
                res%message='Cluster-robust covariance requires at least two clusters'
                return
            end if
        end if
        rootw=sqrt(w)
        ok=.true.
    end function gee_prepare_precision_weights

    pure function gee_weighted_pearson_scale(z,w,p) result(scale)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: p
        real(dp) :: scale
        scale=sum(w*z*z)/sum(w)*real(size(z),dp)/real(size(z)-p,dp)
    end function gee_weighted_pearson_scale

    function gee_nested_fit(y,x,groups,dep_data,family,offset,max_iter,tol,min_residual,cov_type, &
        weights,alpha,var_power) result(res)
        !! Moment-based nested working correlation, with top-level cluster sandwich.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in) :: dep_data(:,:) !! nested labels, outer to inner; local to parent
        character(len=*), intent(in), optional :: family
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: min_residual !! minimum independent variance fraction
        character(len=*), intent(in), optional :: cov_type !! robust, naive or bias_reduced
        real(dp), intent(in), optional :: weights(:) !! positive precision weights
        real(dp), intent(in), optional :: alpha,var_power !! fixed NB2 alpha and Tweedie variance power
        type(gee_nested_results) :: res
        integer :: n,p,k,i,j,l,it,maxit,phase
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:,:),ng(:)
        integer(int64), allocatable :: pairs(:)
        real(dp), allocatable :: xs(:,:),ys(:),off(:),scl(:),beta(:),delta(:),mu(:),v(:),dmu(:),z(:)
        real(dp), allocatable :: bread(:,:),ib(:,:),meat(:,:),score(:),rho(:),rnew(:),raw(:),vc(:)
        real(dp) :: tolerance,floor,step,pscale,roundoff
        real(dp), allocatable :: w(:),rootw(:)
        real(dp) :: wmean
        logical :: ok,done,projected,clipped
        n=size(y)
        p=size(x,2)
        k=1+size(dep_data,2)
        res%nobs=n
        if (.not. gee_cov_type_valid(res,cov_type)) return
        res%cov_struct='nested'
        if (present(family)) res%family=family
        if (present(alpha)) res%alpha=alpha
        if (present(var_power)) res%var_power=var_power
        if (.not.gee_family_parameters_valid(res%family,res%alpha,res%var_power)) then
            res%message='Invalid fixed NB2 alpha or Tweedie variance power'
            return
        end if
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n .or. size(dep_data,1)/=n) then
            res%message='Require y(n), x(n,p), groups(n), dep_data(n,k), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite nested GEE responses or predictors'
            return
        end if
        ! The existing mean/variance engine assumes moderate finite input magnitudes.
        if (maxval(abs(y))>1.0e60_dp .or. maxval(abs(x))>1.0e60_dp) then
            res%message='Nested GEE input magnitude exceeds 1e60'
            return
        end if
        select case (res%family)
        case ('gaussian')
        case ('binomial')
            if (any(abs(y-anint(y))>0.0_dp) .or. any(y<0.0_dp) .or. any(y>1.0_dp)) then
                res%message='Binomial GEE requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>0.0_dp)) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case ('gamma','inverse_gaussian')
            if (any(y<=0.0_dp)) then
                res%message='Gamma and inverse Gaussian GEE require positive responses'
                return
            end if
        case ('negative_binomial','tweedie')
            if (any(y<0.0_dp).or.maxval(y)<=0.0_dp) then
                res%message='NB2 and Tweedie GEE require nonnegative, not all-zero responses'
                return
            end if
        case default
            res%message='Unsupported nested GEE family'
            return
        end select
        tolerance=1.0e-9_dp
        floor=1.0e-6_dp
        maxit=200
        if (present(tol)) tolerance=tol
        if (present(min_residual)) floor=min_residual
        if (present(max_iter)) maxit=max_iter
        if (.not. ieee_is_finite(tolerance) .or. .not. ieee_is_finite(floor)) then
            res%message='Nonfinite nested GEE optimizer settings'
            return
        end if
        if (maxit<1 .or. tolerance<1.0e-14_dp .or. tolerance>0.01_dp .or. floor<1.0e-8_dp .or. floor>1.0_dp) then
            res%message='Invalid nested GEE optimizer settings'
            return
        end if
        allocate(labels(n,k),ord(n),tmp(n),first(n+1,k),ng(k),pairs(k))
        labels(:,1)=groups
        labels(:,2:k)=dep_data
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        ! Each prefix of the sorted labels is a partition into contiguous blocks.
        ng=1
        first(1,:)=1
        do i=2,n
            do l=1,k
                if (labels(ord(i),l)/=labels(ord(i-1),l)) then
                    do j=l,k
                        ng(j)=ng(j)+1
                        first(ng(j),j)=i
                    end do
                    exit
                end if
            end do
        end do
        do l=1,k
            first(ng(l)+1,l)=n+1
            pairs(l)=0_int64
            do j=1,ng(l)
                i=first(j+1,l)-first(j,l)
                pairs(l)=pairs(l)+int(i,int64)*int(i-1,int64)/2_int64
            end do
        end do
        pairs(:k-1)=pairs(:k-1)-pairs(2:k)
        res%pair_counts=pairs
        res%n_groups=ng(1)
        res%level_group_counts=ng
        if (sum(pairs)==0_int64) then
            res%message='Nested GEE requires repeated observations in top-level clusters'
            return
        end if
        allocate(xs(n,p),ys(n),off(n),scl(p),beta(p),delta(p),mu(n),v(n),dmu(n),z(n), &
            bread(p,p),ib(p,p),meat(p,p),score(p),rho(k),rnew(k),raw(k),vc(k))
        if (.not.gee_prepare_precision_weights(res,weights,ord,w,rootw,wmean)) return
        ys=y(ord)
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Nested GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite nested GEE offsets'
                return
            end if
            if (maxval(abs(offset))>1.0e60_dp) then
                res%message='Nested GEE offset magnitude exceeds 1e60'
                return
            end if
            off=offset(ord)
        end if
        do j=1,p
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)<1.0e-60_dp) then
                res%message='Zero or numerically tiny nested GEE design column'
                return
            end if
            xs(:,j)=x(ord,j)/scl(j)
        end do
        roundoff=0.0_dp
        if (res%family=='gaussian') roundoff=max(maxval(abs(ys)),maxval(abs(off)))
        beta=0.0_dp
        if (gee_extended_log_family(res%family)) then
            call gee_positive_start(ys,xs,off,beta,ok,w)
            if (.not.ok) then
                res%message='Unable to initialize positive-response nested GEE'
                return
            end if
        end if
        rho=0.0_dp
        ! First fit the independent GLM, then alternate mean and covariance updates.
        do phase=1,2
            done=.false.
            do it=1,maxit
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) then
                    res%message='Invalid nested GEE mean or variance'
                    return
                end if
                call nested_matrices(xs,v,dmu*rootw,z*rootw,first,ng,rho,bread,score)
                call gee_linear_solve(bread,score,delta,ok)
                if (.not. ok) then
                    res%message='Singular nested GEE information'
                    return
                end if
                step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
                if (gee_extended_log_family(res%family)) &
                    step=min(step,2.0_dp/max(2.0_dp,maxval(abs(matmul(xs,delta)))))
                if (res%family=='gaussian') step=1.0_dp
                beta=beta+step*delta
                rnew=rho
                if (phase==2) then
                    call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                    if (.not. ok) then
                        res%message='Invalid nested GEE mean update'
                        return
                    end if
                    call nested_moments(z,rootw,p,first,ng,pairs,floor,roundoff,raw,vc,pscale,rnew,projected,clipped)
                end if
                if (maxval(abs(step*delta))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. &
                    maxval(abs(rnew-rho))<=tolerance) done=.true.
                rho=rnew
                if (done) exit
            end do
            if (phase==1) then
                res%initial_iterations=min(it,maxit)
                if (.not. done) then
                    res%status=2
                    res%message='Independent starting fit reached iteration limit'
                    return
                end if
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) return
                call nested_moments(z,rootw,p,first,ng,pairs,floor,roundoff,raw,vc,pscale,rho,projected,clipped)
            end if
        end do
        res%iterations=min(it,maxit)
        call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
        if (.not. ok) return
        call nested_moments(z,rootw,p,first,ng,pairs,floor,roundoff,raw,vc,pscale,rho,projected,clipped)
        call nested_matrices(xs,v,dmu*rootw,z*rootw,first,ng,rho,bread,score,meat)
        call gee_inverse(bread,ib,ok)
        if (.not. ok) then
            res%message='Singular nested GEE final information'
            return
        end if
        res%params=beta/scl
        allocate(res%fittedvalues(n))
        res%fittedvalues(ord)=mu
        res%raw_components=raw
        res%variance_components=vc
        res%correlations=rho
        res%pearson_scale=pscale
        res%residual_variance=pscale*max(0.0_dp,1.0_dp-sum(rho))
        res%projected=projected
        res%clipped=clipped
        res%dep_params=rho(1)
        res%scale=1.0_dp
        if (res%family=='gaussian'.or.gee_positive_family(res%family)) res%scale=pscale
        res%cov_naive=res%scale*ib/wmean
        res%cov_robust=matmul(matmul(ib,meat),ib)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        do j=1,p
            res%cov_naive(:,j)=res%cov_naive(:,j)/scl(j)/scl
            res%cov_robust(:,j)=res%cov_robust(:,j)/scl(j)/scl
        end do
        res%robust_inference_available=ng(1)>1
        if (res%robust_inference_available) then
            res%bse=sqrt(max(0.0_dp,[(res%cov_robust(i,i),i=1,p)]))
        else
            res%cov_robust=ieee_value(0.0_dp,ieee_quiet_nan)
            allocate(res%bse(p))
            res%bse=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        allocate(res%zvalues(p),res%pvalues(p))
        res%zvalues=ieee_value(0.0_dp,ieee_quiet_nan)
        res%pvalues=res%zvalues
        if (res%robust_inference_available) then
            do j=1,p
                if (res%bse(j)<=0.0_dp) cycle
                res%zvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end do
        end if
        res%score_inf_norm=maxval(abs(score*scl))
        res%converged=done
        if (done) then
            res%status=0
            res%message='Nested GEE converged'
        else
            res%status=2
            res%message='Nested GEE iteration limit reached'
        end if
        if (res%cov_type=='bias_reduced') then
            block
                real(dp) :: total(p,p)
                total=bread
                call gee_md_begin(res,p)
                call nested_matrices(xs,v,dmu*rootw,z*rootw,first,ng,rho,bread,score,md_total=total,md=res)
            end block
        end if
        call gee_select_covariance(res,scl)
    end function gee_nested_fit

    function gee_unstructured_fit(y,x,groups,time,family,offset,max_iter,tol,min_eigen,ddof,relaxation,cov_type, &
        weights,alpha,var_power) result(res)
        !! Unstructured working correlation with incomplete observation schedules.
        !! Each (group,time) must be unique. Time labels need not be contiguous.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in) :: time(:)
        character(len=*), intent(in), optional :: family
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: min_eigen
        integer, intent(in), optional :: ddof
        real(dp), intent(in), optional :: relaxation
        character(len=*), intent(in), optional :: cov_type !! robust, naive or bias_reduced
        real(dp), intent(in), optional :: weights(:) !! positive precision weights
        real(dp), intent(in), optional :: alpha,var_power !! fixed NB2 alpha and Tweedie variance power
        type(gee_unstructured_results) :: res
        integer :: n,p,q,ng,i,j,g,it,phase,maxit,dof,ii,jj,nzero
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:),ti(:),mapped(:),occasion(:),counts(:,:)
        real(dp), allocatable :: xs(:,:),ys(:),off(:),scl(:),beta(:),delta(:),mu(:),v(:),dmu(:),z(:)
        real(dp), allocatable :: bread(:,:),ib(:,:),score(:),meat(:,:),r(:,:),rnew(:,:),raw(:,:)
        real(dp) :: tolerance,floor,relax,step,roundoff,pscale,shrink,nan
        real(dp), allocatable :: w(:),rootw(:)
        real(dp) :: wmean
        logical :: ok,done
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (.not. gee_cov_type_valid(res,cov_type)) return
        res%cov_struct='unstructured'
        if (present(family)) res%family=family
        if (present(alpha)) res%alpha=alpha
        if (present(var_power)) res%var_power=var_power
        if (.not.gee_family_parameters_valid(res%family,res%alpha,res%var_power)) then
            res%message='Invalid fixed NB2 alpha or Tweedie variance power'
            return
        end if
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n .or. size(time)/=n) then
            res%message='Require y(n), x(n,p), groups(n), time(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite unstructured GEE responses or predictors'
            return
        end if
        if (maxval(abs(y))>1.0e60_dp .or. maxval(abs(x))>1.0e60_dp) then
            res%message='Unstructured GEE input magnitude exceeds 1e60'
            return
        end if
        select case (res%family)
        case ('gaussian')
        case ('binomial')
            if (any(abs(y-anint(y))>0.0_dp) .or. any(y<0.0_dp) .or. any(y>1.0_dp)) then
                res%message='Binomial GEE requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>0.0_dp)) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case ('gamma','inverse_gaussian')
            if (any(y<=0.0_dp)) then
                res%message='Gamma and inverse Gaussian GEE require positive responses'
                return
            end if
        case ('negative_binomial','tweedie')
            if (any(y<0.0_dp).or.maxval(y)<=0.0_dp) then
                res%message='NB2 and Tweedie GEE require nonnegative, not all-zero responses'
                return
            end if
        case default
            res%message='Unsupported unstructured GEE family'
            return
        end select
        maxit=300
        tolerance=1.0e-9_dp
        floor=1.0e-6_dp
        relax=1.0_dp
        dof=p
        if (present(max_iter)) maxit=max_iter
        if (present(tol)) tolerance=tol
        if (present(min_eigen)) floor=min_eigen
        if (present(ddof)) dof=ddof
        if (present(relaxation)) relax=relaxation
        if (.not. all(ieee_is_finite([tolerance,floor,relax]))) then
            res%message='Nonfinite unstructured GEE optimizer settings'
            return
        end if
        if (maxit<1 .or. tolerance<1.0e-14_dp .or. tolerance>0.01_dp .or. floor<1.0e-8_dp .or. &
            floor>1.0_dp .or. relax<=0.0_dp .or. relax>1.0_dp .or. dof<0 .or. dof>=n) then
            res%message='Invalid unstructured GEE optimizer settings'
            return
        end if
        res%ddof_association=dof
        ! Map only observed occasions to contiguous indices, without max(label) allocation.
        allocate(labels(n,2),ord(n),tmp(n),first(n+1),ti(n),mapped(n),occasion(n))
        labels(:,1)=time
        labels(:,2)=0
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        q=1
        occasion(1)=time(ord(1))
        mapped(ord(1))=1
        do i=2,n
            if (time(ord(i))/=time(ord(i-1))) then
                q=q+1
                occasion(q)=time(ord(i))
            end if
            mapped(ord(i))=q
        end do
        if (q<2 .or. q>256) then
            res%message='Unstructured GEE requires 2 to 256 observed occasions'
            return
        end if
        res%occasions=occasion(:q)
        labels(:,1)=groups
        labels(:,2)=mapped
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        ti=mapped(ord)
        ng=1
        first(1)=1
        do i=2,n
            if (groups(ord(i))/=groups(ord(i-1))) then
                ng=ng+1
                first(ng)=i
            else if (ti(i)==ti(i-1)) then
                res%message='Duplicate measurement occasion within a GEE cluster'
                return
            end if
        end do
        first(ng+1)=n+1
        res%n_groups=ng
        if (ng==n) then
            res%message='Unstructured GEE requires repeated observations within clusters'
            return
        end if
        allocate(counts(q,q))
        counts=0
        do g=1,ng
            do i=first(g),first(g+1)-1
                ii=ti(i)
                do j=first(g),i
                    jj=ti(j)
                    counts(ii,jj)=counts(ii,jj)+1
                    if (ii/=jj) counts(jj,ii)=counts(jj,ii)+1
                end do
            end do
        end do
        res%pair_counts=counts
        do i=2,q
            res%sparse_pairs=res%sparse_pairs+count(counts(i,:i-1)<=dof)
        end do
        allocate(xs(n,p),ys(n),off(n),scl(p),beta(p),delta(p),mu(n),v(n),dmu(n),z(n), &
            bread(p,p),ib(p,p),score(p),meat(p,p),r(q,q),rnew(q,q),raw(q,q))
        if (.not.gee_prepare_precision_weights(res,weights,ord,w,rootw,wmean)) return
        ys=y(ord)
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Unstructured GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite unstructured GEE offsets'
                return
            end if
            if (maxval(abs(offset))>1.0e60_dp) then
                res%message='Unstructured GEE offset magnitude exceeds 1e60'
                return
            end if
            off=offset(ord)
        end if
        do j=1,p
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)<1.0e-60_dp) then
                res%message='Zero or numerically tiny unstructured GEE design column'
                return
            end if
            xs(:,j)=x(ord,j)/scl(j)
        end do
        roundoff=0.0_dp
        if (res%family=='gaussian') roundoff=max(maxval(abs(ys)),maxval(abs(off)))
        beta=0.0_dp
        if (gee_extended_log_family(res%family)) then
            call gee_positive_start(ys,xs,off,beta,ok,w)
            if (.not.ok) then
                res%message='Unable to initialize positive-response unstructured GEE'
                return
            end if
        end if
        r=0.0_dp
        do i=1,q
            r(i,i)=1.0_dp
        end do
        do phase=1,2
            done=.false.
            do it=1,maxit
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) then
                    res%message='Invalid unstructured GEE mean or variance'
                    return
                end if
                call unstructured_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok)
                if (.not. ok) then
                    res%message='Invalid working correlation factorization'
                    return
                end if
                call gee_linear_solve(bread,score,delta,ok)
                if (.not. ok) then
                    res%message='Singular unstructured GEE information'
                    return
                end if
                step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
                if (gee_extended_log_family(res%family)) &
                    step=min(step,2.0_dp/max(2.0_dp,maxval(abs(matmul(xs,delta)))))
                if (res%family=='gaussian') step=1.0_dp
                beta=beta+step*delta
                rnew=r
                if (phase==2) then
                    call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                    if (.not. ok) then
                        res%message='Invalid unstructured GEE mean update'
                        return
                    end if
                    call unstructured_moments(z,rootw,first(:ng+1),ti,counts,dof,floor,roundoff, &
                        raw,rnew,shrink,nzero)
                end if
                if (maxval(abs(step*delta))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. &
                    maxval(abs(rnew-r))<=tolerance) done=.true.
                r=(1.0_dp-relax)*r+relax*rnew
                if (done) exit
            end do
            if (phase==1) then
                res%initial_iterations=min(it,maxit)
                if (.not. done) then
                    res%status=2
                    res%message='Independent starting fit reached iteration limit'
                    return
                end if
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) return
                call unstructured_moments(z,rootw,first(:ng+1),ti,counts,dof,floor,roundoff,raw,r,shrink,nzero)
            end if
        end do
        res%iterations=min(it,maxit)
        call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
        if (.not. ok) return
        call unstructured_moments(z,rootw,first(:ng+1),ti,counts,dof,floor,roundoff,raw,r,shrink,nzero)
        call unstructured_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok,meat)
        if (.not. ok) then
            res%message='Invalid final working correlation factorization'
            return
        end if
        call gee_inverse(bread,ib,ok)
        if (.not. ok) then
            res%message='Singular unstructured GEE final information'
            return
        end if
        pscale=gee_weighted_pearson_scale(z,w,p)
        res%params=beta/scl
        allocate(res%fittedvalues(n))
        res%fittedvalues(ord)=mu
        res%raw_correlation=raw
        res%correlation=r
        res%pearson_scale=pscale
        res%shrinkage=shrink
        res%projected=shrink>0.0_dp
        res%zero_variance_occasions=nzero
        ! The inherited scalar dep_params has no meaning for this structure.
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%dep_params=nan
        res%scale=1.0_dp
        if (res%family=='gaussian'.or.gee_positive_family(res%family)) res%scale=pscale
        res%cov_naive=res%scale*ib/wmean
        res%cov_robust=matmul(matmul(ib,meat),ib)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        do j=1,p
            res%cov_naive(:,j)=res%cov_naive(:,j)/scl(j)/scl
            res%cov_robust(:,j)=res%cov_robust(:,j)/scl(j)/scl
        end do
        res%robust_inference_available=ng>1
        if (res%robust_inference_available) then
            res%bse=sqrt(max(0.0_dp,[(res%cov_robust(i,i),i=1,p)]))
        else
            res%cov_robust=nan
            allocate(res%bse(p))
            res%bse=nan
        end if
        allocate(res%zvalues(p),res%pvalues(p))
        res%zvalues=nan
        res%pvalues=nan
        if (res%robust_inference_available) then
            do j=1,p
                if (res%bse(j)<=0.0_dp) cycle
                res%zvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end do
        end if
        res%score_inf_norm=maxval(abs(score*scl))
        res%converged=done
        if (done) then
            res%status=0
            res%message='Unstructured GEE converged'
        else
            res%status=2
            res%message='Unstructured GEE iteration limit reached'
        end if
        if (res%cov_type=='bias_reduced') then
            block
                real(dp) :: total(p,p)
                total=bread
                call gee_md_begin(res,p)
                call unstructured_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok, &
                    md_total=total,md=res)
            end block
        end if
        call gee_select_covariance(res,scl)
    end function gee_unstructured_fit

    function gee_stationary_fit(y,x,groups,time,family,offset,max_iter,tol,min_eigen,max_lag,grid,relaxation,cov_type, &
        weights,alpha,var_power) result(res)
        !! Lag-indexed working correlation with banded cluster Cholesky.
        !! Grid mode uses within-cluster input order; otherwise use integer time distances.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: family
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: min_eigen
        integer, intent(in), optional :: max_lag
        logical, intent(in), optional :: grid
        real(dp), intent(in), optional :: relaxation
        character(len=*), intent(in), optional :: cov_type !! robust, naive or bias_reduced
        real(dp), intent(in), optional :: weights(:) !! positive precision weights
        real(dp), intent(in), optional :: alpha,var_power !! fixed NB2 alpha and Tweedie variance power
        type(gee_stationary_results) :: res
        integer :: n,p,q,ng,i,j,g,it,phase,maxit
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:),ti(:)
        integer(int64), allocatable :: counts(:)
        integer, allocatable :: group_counts(:)
        real(dp), allocatable :: xs(:,:),ys(:),off(:),scl(:),beta(:),delta(:),mu(:),v(:),dmu(:),z(:)
        real(dp), allocatable :: bread(:,:),ib(:,:),score(:),meat(:,:),r(:),rnew(:),raw(:)
        real(dp) :: tolerance,floor,relax,step,roundoff,pscale,shrink,nan
        real(dp), allocatable :: w(:),rootw(:)
        real(dp) :: wmean
        logical :: ok,done,zero_variance
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (.not. gee_cov_type_valid(res,cov_type)) return
        res%cov_struct='stationary'
        if (present(family)) res%family=family
        if (present(alpha)) res%alpha=alpha
        if (present(var_power)) res%var_power=var_power
        if (.not.gee_family_parameters_valid(res%family,res%alpha,res%var_power)) then
            res%message='Invalid fixed NB2 alpha or Tweedie variance power'
            return
        end if
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite stationary GEE responses or predictors'
            return
        end if
        if (maxval(abs(y))>1.0e60_dp .or. maxval(abs(x))>1.0e60_dp) then
            res%message='Stationary GEE input magnitude exceeds 1e60'
            return
        end if
        select case (res%family)
        case ('gaussian')
        case ('binomial')
            if (any(abs(y-anint(y))>0.0_dp) .or. any(y<0.0_dp) .or. any(y>1.0_dp)) then
                res%message='Binomial GEE requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>0.0_dp)) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case ('gamma','inverse_gaussian')
            if (any(y<=0.0_dp)) then
                res%message='Gamma and inverse Gaussian GEE require positive responses'
                return
            end if
        case ('negative_binomial','tweedie')
            if (any(y<0.0_dp).or.maxval(y)<=0.0_dp) then
                res%message='NB2 and Tweedie GEE require nonnegative, not all-zero responses'
                return
            end if
        case default
            res%message='Unsupported stationary GEE family'
            return
        end select
        maxit=300
        tolerance=1.0e-9_dp
        floor=1.0e-6_dp
        relax=1.0_dp
        q=1
        if (present(max_lag)) q=max_lag
        if (present(grid)) res%grid=grid
        if (.not. res%grid) then
            if (.not. present(time)) then
                res%message='Integer time required unless grid is true'
                return
            end if
            if (size(time)/=n) then
                res%message='Stationary GEE time length mismatch'
                return
            end if
        end if
        if (present(max_iter)) maxit=max_iter
        if (present(tol)) tolerance=tol
        if (present(min_eigen)) floor=min_eigen
        if (present(relaxation)) relax=relaxation
        if (.not. all(ieee_is_finite([tolerance,floor,relax]))) then
            res%message='Nonfinite stationary GEE optimizer settings'
            return
        end if
        if (maxit<1 .or. tolerance<1.0e-14_dp .or. tolerance>0.01_dp .or. floor<1.0e-8_dp .or. &
            floor>1.0_dp .or. relax<=0.0_dp .or. relax>1.0_dp .or. q<0 .or. q>256) then
            res%message='Invalid stationary GEE optimizer settings'
            return
        end if
        res%max_lag=q
        allocate(labels(n,2),ord(n),tmp(n),first(n+1),ti(n))
        labels(:,1)=groups
        if (res%grid) then
            labels(:,2)=[(i,i=1,n)]
        else
            labels(:,2)=time
        end if
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        ti=labels(ord,2)
        ng=1
        first(1)=1
        do i=2,n
            if (groups(ord(i))/=groups(ord(i-1))) then
                ng=ng+1
                first(ng)=i
            else if (ti(i)==ti(i-1)) then
                res%message='Duplicate measurement time within a stationary GEE cluster'
                return
            end if
        end do
        first(ng+1)=n+1
        res%n_groups=ng
        if (res%grid) then
            do g=1,ng
                do i=first(g),first(g+1)-1
                    ti(i)=i-first(g)
                end do
            end do
        end if
        allocate(counts(0:q),group_counts(0:q))
        allocate(xs(n,p),ys(n),off(n),scl(p),beta(p),delta(p),mu(n),v(n),dmu(n),z(n), &
            bread(p,p),ib(p,p),score(p),meat(p,p),r(0:q),rnew(0:q),raw(0:q))
        if (.not.gee_prepare_precision_weights(res,weights,ord,w,rootw,wmean)) return
        ys=y(ord)
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Stationary GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite stationary GEE offsets'
                return
            end if
            if (maxval(abs(offset))>1.0e60_dp) then
                res%message='Stationary GEE offset magnitude exceeds 1e60'
                return
            end if
            off=offset(ord)
        end if
        do j=1,p
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)<1.0e-60_dp) then
                res%message='Zero or numerically tiny stationary GEE design column'
                return
            end if
            xs(:,j)=x(ord,j)/scl(j)
        end do
        roundoff=0.0_dp
        if (res%family=='gaussian') roundoff=max(maxval(abs(ys)),maxval(abs(off)))
        beta=0.0_dp
        if (gee_extended_log_family(res%family)) then
            call gee_positive_start(ys,xs,off,beta,ok,w)
            if (.not.ok) then
                res%message='Unable to initialize positive-response stationary GEE'
                return
            end if
        end if
        r=0.0_dp
        r(0)=1.0_dp
        do phase=1,2
            done=.false.
            do it=1,maxit
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) then
                    res%message='Invalid stationary GEE mean or variance'
                    return
                end if
                call stationary_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok)
                if (.not. ok) then
                    res%message='Invalid working correlation factorization'
                    return
                end if
                call gee_linear_solve(bread,score,delta,ok)
                if (.not. ok) then
                    res%message='Singular stationary GEE information'
                    return
                end if
                step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
                if (gee_extended_log_family(res%family)) &
                    step=min(step,2.0_dp/max(2.0_dp,maxval(abs(matmul(xs,delta)))))
                if (res%family=='gaussian') step=1.0_dp
                beta=beta+step*delta
                rnew=r
                if (phase==2) then
                    call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                    if (.not. ok) then
                        res%message='Invalid stationary GEE mean update'
                        return
                    end if
                    call stationary_moments(z,rootw,first(:ng+1),ti,res%grid,floor,roundoff, &
                        raw,rnew,shrink,counts,group_counts,zero_variance)
                end if
                if (maxval(abs(step*delta))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. &
                    maxval(abs(rnew-r))<=tolerance) done=.true.
                r=(1.0_dp-relax)*r+relax*rnew
                if (done) exit
            end do
            if (phase==1) then
                res%initial_iterations=min(it,maxit)
                if (.not. done) then
                    res%status=2
                    res%message='Independent starting fit reached iteration limit'
                    return
                end if
                call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
                if (.not. ok) return
                call stationary_moments(z,rootw,first(:ng+1),ti,res%grid,floor,roundoff, &
                    raw,r,shrink,counts,group_counts,zero_variance)
            end if
        end do
        res%iterations=min(it,maxit)
        call gee_working(ys,xs,off,beta,res%family,mu,v,dmu,z,ok,res%alpha,res%var_power)
        if (.not. ok) return
        call stationary_moments(z,rootw,first(:ng+1),ti,res%grid,floor,roundoff, &
                    raw,r,shrink,counts,group_counts,zero_variance)
        call stationary_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok,meat)
        if (.not. ok) then
            res%message='Invalid final working correlation factorization'
            return
        end if
        call gee_inverse(bread,ib,ok)
        if (.not. ok) then
            res%message='Singular stationary GEE final information'
            return
        end if
        pscale=gee_weighted_pearson_scale(z,w,p)
        res%params=beta/scl
        allocate(res%fittedvalues(n))
        res%fittedvalues(ord)=mu
        allocate(res%raw_correlation(0:q),res%correlation(0:q))
        res%raw_correlation=raw
        res%correlation=r
        res%pearson_scale=pscale
        res%shrinkage=shrink
        res%projected=shrink>0.0_dp
        allocate(res%pair_counts(0:q),res%lag_group_counts(0:q))
        res%pair_counts=counts
        res%lag_group_counts=group_counts
        res%unsupported_lags=count(group_counts(1:)==0)
        res%zero_variance=zero_variance
        ! The inherited scalar dep_params has no meaning for this structure.
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%dep_params=nan
        res%scale=1.0_dp
        if (res%family=='gaussian'.or.gee_positive_family(res%family)) res%scale=pscale
        res%cov_naive=res%scale*ib/wmean
        res%cov_robust=matmul(matmul(ib,meat),ib)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        do j=1,p
            res%cov_naive(:,j)=res%cov_naive(:,j)/scl(j)/scl
            res%cov_robust(:,j)=res%cov_robust(:,j)/scl(j)/scl
        end do
        res%robust_inference_available=ng>1
        if (res%robust_inference_available) then
            res%bse=sqrt(max(0.0_dp,[(res%cov_robust(i,i),i=1,p)]))
        else
            res%cov_robust=nan
            allocate(res%bse(p))
            res%bse=nan
        end if
        allocate(res%zvalues(p),res%pvalues(p))
        res%zvalues=nan
        res%pvalues=nan
        if (res%robust_inference_available) then
            do j=1,p
                if (res%bse(j)<=0.0_dp) cycle
                res%zvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end do
        end if
        res%score_inf_norm=maxval(abs(score*scl))
        call gee_linear_solve(bread,score,delta,ok)
        if (.not. ok) done=.false.
        if (ok) done=done .and. maxval(abs(delta))<=10.0_dp*tolerance*(1.0_dp+maxval(abs(beta)))
        res%converged=done
        if (done) then
            res%status=0
            res%message='Stationary GEE converged'
        else
            res%status=2
            res%message='Stationary GEE iteration limit reached'
        end if
        if (res%cov_type=='bias_reduced') then
            block
                real(dp) :: total(p,p)
                total=bread
                call gee_md_begin(res,p)
                call stationary_matrices(xs,v,dmu*rootw,z*rootw,first(:ng+1),ti,r,bread,score,ok, &
                    md_total=total,md=res)
            end block
        end if
        call gee_select_covariance(res,scl)
    end function gee_stationary_fit

    subroutine stationary_moments(z,rootw,first,ti,grid,floor,roundoff,raw,r,shrink,counts,group_counts,zero_variance)
        real(dp), intent(in) :: z(:),rootw(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ti(:)
        logical, intent(in) :: grid
        real(dp), intent(in) :: floor
        real(dp), intent(in) :: roundoff
        real(dp), intent(out) :: raw(0:)
        real(dp), intent(out) :: r(0:)
        real(dp), intent(out) :: shrink
        integer(int64), intent(out) :: counts(0:)
        integer, intent(out) :: group_counts(0:)
        logical, intent(out) :: zero_variance
        real(dp) :: sums(0:ubound(raw,1)),mass(0:ubound(raw,1)),den,zmax,lo,hi,t,pw
        real(dp), allocatable :: zz(:),l(:,:)
        integer(int64) :: local_counts(0:ubound(raw,1)),lag
        integer :: g,i,j,k,q,m,bw
        q=ubound(raw,1)
        zmax=maxval(abs(z))
        zero_variance=zmax<=128.0_dp*epsilon(1.0_dp)*roundoff .or. zmax<=tiny(1.0_dp)
        allocate(zz(size(z)))
        zz=0.0_dp
        if (.not. zero_variance) zz=z/zmax
        raw=0.0_dp
        counts=0_int64
        group_counts=0
        do g=1,size(first)-1
            sums=0.0_dp
            mass=0.0_dp
            local_counts=0_int64
            do i=first(g),first(g+1)-1
                sums(0)=sums(0)+rootw(i)**2*zz(i)**2
                mass(0)=mass(0)+rootw(i)**2
                local_counts(0)=local_counts(0)+1_int64
                do j=i-1,first(g),-1
                    lag=int(ti(i),int64)-int(ti(j),int64)
                    if (lag>int(q,int64)) exit
                    k=int(lag)
                    pw=rootw(i)*rootw(j)
                    sums(k)=sums(k)+pw*zz(i)*zz(j)
                    mass(k)=mass(k)+pw
                    local_counts(k)=local_counts(k)+1_int64
                end do
            end do
            counts=counts+local_counts
            do k=0,q
                if (local_counts(k)==0_int64) cycle
                group_counts(k)=group_counts(k)+1
                raw(k)=raw(k)+sums(k)/mass(k)
            end do
        end do
        ! Grid mode uses the mean within-cluster residual variance. Time-distance
        ! mode uses the pooled residual variance, as in statsmodels Stationary.
        if (grid) then
            den=raw(0)/real(group_counts(0),dp)
        else
            den=sum((rootw*zz)**2)/sum(rootw**2)
        end if
        if (den>0.0_dp .and. .not. zero_variance) then
            do k=1,q
                if (group_counts(k)>0) raw(k)=raw(k)/real(group_counts(k),dp)/den
            end do
        else
            raw=0.0_dp
        end if
        raw(0)=1.0_dp
        r=raw
        shrink=0.0_dp
        if (q==0) return
        if (floor>=1.0_dp) then
            r(1:)=0.0_dp
            shrink=1.0_dp
            return
        end if
        ! A Gershgorin bound cheaply certifies all possible integer schedules.
        if (2.0_dp*sum(abs(raw(1:)))<1.0_dp-floor) return
        m=maxval(first(2:)-first(:size(first)-1))
        bw=min(q,m-1)
        allocate(l(0:bw,m))
        if (stationary_feasible(first,ti,r,floor,l)) return
        lo=0.0_dp
        hi=1.0_dp
        do k=1,42
            t=0.5_dp*(lo+hi)
            r(1:)=t*raw(1:)
            if (stationary_feasible(first,ti,r,floor,l)) then
                lo=t
            else
                hi=t
            end if
        end do
        r(1:)=lo*raw(1:)
        shrink=1.0_dp-lo
    end subroutine stationary_moments

    logical function stationary_feasible(first,ti,r,floor,l) result(ok)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ti(:)
        real(dp), intent(in) :: r(0:)
        real(dp), intent(in) :: floor
        real(dp), intent(inout) :: l(0:,:)
        integer :: g,m,b
        do g=1,size(first)-1
            b=first(g)-1
            m=first(g+1)-first(g)
            call stationary_cholesky(ti(b+1:b+m),r,l(:,:m),floor,ok)
            if (.not. ok) return
        end do
        ok=.true.
    end function stationary_feasible

    subroutine stationary_cholesky(ti,r,l,floor,ok)
        !! Lower band storage l(i-j,j); entries outside the band are zero.
        integer, intent(in) :: ti(:)
        real(dp), intent(in) :: r(0:)
        real(dp), intent(out) :: l(0:,:)
        real(dp), intent(in) :: floor
        logical, intent(out) :: ok
        integer :: i,j,k,bw,m,q
        integer(int64) :: lag
        real(dp) :: d
        m=size(ti)
        q=ubound(r,1)
        bw=min(ubound(l,1),m-1)
        l=0.0_dp
        ok=.false.
        do j=1,m
            d=1.0_dp-floor
            do k=max(1,j-bw),j-1
                d=d-l(j-k,k)**2
            end do
            if (d<=0.0_dp .or. .not. ieee_is_finite(d)) return
            l(0,j)=sqrt(d)
            do i=j+1,min(m,j+bw)
                lag=int(ti(i),int64)-int(ti(j),int64)
                d=0.0_dp
                if (lag<=int(q,int64)) d=r(int(lag))
                do k=max(1,i-bw),j-1
                    d=d-l(i-k,k)*l(j-k,k)
                end do
                l(i-j,j)=d/l(0,j)
            end do
        end do
        ok=.true.
    end subroutine stationary_cholesky

    subroutine stationary_matrices(x,v,dmu,z,first,ti,r,bread,score,ok,meat,md_total,md)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: dmu(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ti(:)
        real(dp), intent(in) :: r(0:)
        real(dp), intent(out) :: bread(:,:)
        real(dp), intent(out) :: score(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: meat(:,:)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2))
        real(dp), allocatable :: l(:,:),d(:,:),sg(:)
        integer :: g,i,j,k,b,m,p,bw,maxgroup
        p=size(x,2)
        maxgroup=maxval(first(2:)-first(:size(first)-1))
        bw=min(ubound(r,1),maxgroup-1)
        allocate(l(0:bw,maxgroup),d(maxgroup,p+1),sg(p))
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        do g=1,size(first)-1
            b=first(g)-1
            m=first(g+1)-first(g)
            call stationary_cholesky(ti(b+1:b+m),r,l(:,:m),0.0_dp,ok)
            if (.not. ok) return
            do i=1,m
                d(i,:p)=x(b+i,:)*dmu(b+i)/sqrt(v(b+i))
                d(i,p+1)=z(b+i)
                do k=max(1,i-bw),i-1
                    d(i,:)=d(i,:)-l(i-k,k)*d(k,:)
                end do
                d(i,:)=d(i,:)/l(0,i)
            end do
            bg=matmul(transpose(d(:m,:p)),d(:m,:p))
            bread=bread+bg
            sg=matmul(transpose(d(:m,:p)),d(:m,p+1))
            score=score+sg
            if (present(md)) call gee_md_add(md,md_total,bg,sg)
            if (present(meat)) then
                do j=1,p
                    meat(:,j)=meat(:,j)+sg*sg(j)
                end do
            end if
        end do
        ok=.true.
    end subroutine stationary_matrices

    subroutine unstructured_moments(z,rootw,first,ti,counts,dof,floor,roundoff,raw,r,shrink,nzero)
        real(dp), intent(in) :: z(:),rootw(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ti(:)
        integer, intent(in) :: counts(:,:)
        integer, intent(in) :: dof
        real(dp), intent(in) :: floor
        real(dp), intent(in) :: roundoff
        real(dp), intent(out) :: raw(:,:)
        real(dp), intent(out) :: r(:,:)
        real(dp), intent(out) :: shrink
        integer, intent(out) :: nzero
        real(dp) :: cross(size(r,1),size(r,2)),sd(size(r,1)),l(size(r,1),size(r,2))
        real(dp) :: lo,hi,t,zscale,pw,mass(size(r,1),size(r,2))
        integer :: q,g,i,j,a,b,den,k
        logical :: ok
        q=size(r,1)
        cross=0.0_dp
        mass=0.0_dp
        raw=0.0_dp
        zscale=maxval(abs(z))
        nzero=q
        if (zscale>max(tiny(1.0_dp),32.0_dp*epsilon(1.0_dp)*roundoff)) then
            ! Normalize residuals first so correlation does not depend on their magnitude.
            do g=1,size(first)-1
                do i=first(g),first(g+1)-1
                    a=ti(i)
                    do j=first(g),i
                        b=ti(j)
                        pw=rootw(i)*rootw(j)
                        cross(a,b)=cross(a,b)+pw*(z(i)/zscale)*(z(j)/zscale)
                        mass(a,b)=mass(a,b)+pw
                    end do
                end do
            end do
            do a=1,q
                do b=1,a
                    if (counts(a,b)==0) cycle
                    den=counts(a,b)-dof
                    if (den<=0) den=counts(a,b)
                    cross(a,b)=cross(a,b)/mass(a,b)*(real(counts(a,b),dp)/real(den,dp))
                end do
                sd(a)=sqrt(max(0.0_dp,cross(a,a)))
            end do
            nzero=count(sd<=tiny(1.0_dp))
            do a=2,q
                if (sd(a)<=tiny(1.0_dp)) cycle
                do b=1,a-1
                    if (sd(b)<=tiny(1.0_dp)) cycle
                    raw(a,b)=(cross(a,b)/sd(a))/sd(b)
                    raw(b,a)=raw(a,b)
                end do
            end do
        end if
        do a=1,q
            raw(a,a)=1.0_dp
        end do
        ! Find largest t in [0,1] with (1-t)I+t*raw >= floor*I.
        ! Cholesky tests avoid an external eigensolver dependency.
        r=raw
        shrink=0.0_dp
        if (floor>=1.0_dp) then
            ok=.true.
            do a=2,q
                if (any(abs(raw(a,:a-1))>0.0_dp)) ok=.false.
            end do
            if (ok) return
        end if
        call unstructured_cholesky(r,l,ok,floor)
        if (ok) return
        lo=0.0_dp
        hi=1.0_dp
        if (floor<1.0_dp) then
            do k=1,42
                t=0.5_dp*(lo+hi)
                r=t*raw
                do a=1,q
                    r(a,a)=1.0_dp
                end do
                call unstructured_cholesky(r,l,ok,floor)
                if (ok) then
                    lo=t
                else
                    hi=t
                end if
            end do
        end if
        r=lo*raw
        do a=1,q
            r(a,a)=1.0_dp
        end do
        shrink=1.0_dp-lo
    end subroutine unstructured_moments

    subroutine unstructured_cholesky(a,l,ok,floor)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: l(:,:)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: floor
        real(dp) :: d,shift
        integer :: i,j
        shift=0.0_dp
        if (present(floor)) shift=floor
        l=0.0_dp
        ok=.false.
        do j=1,size(a,1)
            d=a(j,j)-shift-dot_product(l(j,:j-1),l(j,:j-1))
            if (d<=0.0_dp .or. .not. ieee_is_finite(d)) return
            l(j,j)=sqrt(d)
            do i=j+1,size(a,1)
                l(i,j)=(a(i,j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
        end do
        ok=.true.
    end subroutine unstructured_cholesky

    subroutine unstructured_matrices(x,v,dmu,z,first,ti,r,bread,score,ok,meat,md_total,md)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: dmu(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: ti(:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(out) :: bread(:,:)
        real(dp), intent(out) :: score(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: meat(:,:)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2))
        real(dp) :: a(size(r,1),size(r,2)),l(size(r,1),size(r,2)),d(size(r,1),size(x,2)+1),sg(size(x,2))
        integer :: g,i,j,b,m,p
        p=size(x,2)
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        do g=1,size(first)-1
            b=first(g)-1
            m=first(g+1)-first(g)
            do i=1,m
                do j=1,m
                    a(i,j)=r(ti(b+i),ti(b+j))
                end do
                d(i,:p)=x(b+i,:)*dmu(b+i)/sqrt(v(b+i))
                d(i,p+1)=z(b+i)
            end do
            call unstructured_cholesky(a(:m,:m),l(:m,:m),ok)
            if (.not. ok) return
            ! Whiten both residual and design with the lower Cholesky factor.
            do i=1,m
                do j=1,p+1
                    d(i,j)=(d(i,j)-dot_product(l(i,:i-1),d(:i-1,j)))/l(i,i)
                end do
            end do
            bg=matmul(transpose(d(:m,:p)),d(:m,:p))
            bread=bread+bg
            sg=matmul(transpose(d(:m,:p)),d(:m,p+1))
            score=score+sg
            if (present(md)) call gee_md_add(md,md_total,bg,sg)
            if (present(meat)) then
                do j=1,p
                    meat(:,j)=meat(:,j)+sg*sg(j)
                end do
            end if
        end do
        ok=.true.
    end subroutine unstructured_matrices

    recursive subroutine nested_sort(labels,ord,tmp,lo,hi)
        !! Stable lexicographic merge sort, O(k*n*log(n)).
        integer, intent(in) :: labels(:,:),lo,hi
        integer, intent(inout) :: ord(:),tmp(:)
        integer :: mid,i,j,t,l
        logical :: left
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call nested_sort(labels,ord,tmp,lo,mid)
        call nested_sort(labels,ord,tmp,mid+1,hi)
        i=lo
        j=mid+1
        do t=lo,hi
            if (i>mid) then
                left=.false.
            else if (j>hi) then
                left=.true.
            else
                left=.true.
                do l=1,size(labels,2)
                    if (labels(ord(i),l)==labels(ord(j),l)) cycle
                    left=labels(ord(i),l)<labels(ord(j),l)
                    exit
                end do
            end if
            if (left) then
                tmp(t)=ord(i)
                i=i+1
            else
                tmp(t)=ord(j)
                j=j+1
            end if
        end do
        ord(lo:hi)=tmp(lo:hi)
    end subroutine nested_sort

    subroutine nested_moments(z,rootw,p,first,ng,pairs,floor,roundoff,raw,vc,scale,rho,projected,clipped)
        !! Regression of Pearson pair products on cumulative level indicators.
        real(dp), intent(in) :: z(:),rootw(:),floor,roundoff
        integer, intent(in) :: p,first(:,:),ng(:)
        integer(int64), intent(in) :: pairs(:)
        real(dp), intent(out) :: raw(:),vc(:),scale,rho(:)
        logical, intent(out) :: projected,clipped
        real(dp) :: cross(size(ng)),mass(size(ng)),prev,cur,total
        integer :: l
        scale=gee_weighted_pearson_scale(z,rootw**2,p)
        ! No identifiable correlation when residuals are at arithmetic noise.
        if (maxval(abs(z))<=32.0_dp*epsilon(1.0_dp)*roundoff) then
            raw=0.0_dp
            vc=0.0_dp
            rho=0.0_dp
            projected=.false.
            clipped=.false.
            return
        end if
        call nested_pair_totals(z*rootw,first,ng,cross)
        call nested_pair_totals(rootw,first,ng,mass)
        raw=0.0_dp
        prev=0.0_dp
        do l=1,size(ng)
            if (pairs(l)==0_int64) cycle
            cur=cross(l)/mass(l)
            raw(l)=cur-prev
            prev=cur
        end do
        clipped=any(raw<0.0_dp)
        vc=max(0.0_dp,raw)
        rho=0.0_dp
        projected=.false.
        total=sum(vc)
        if (scale<=tiny(scale) .or. total<=tiny(total)) then
            vc=0.0_dp
            return
        end if
        ! Enforce a positive independent variance, preserving component ratios.
        if (total>(1.0_dp-floor)*scale) then
            vc=(vc/total)*((1.0_dp-floor)*scale)
            projected=.true.
        end if
        rho=vc/scale
    end subroutine nested_moments

    subroutine nested_pair_totals(z,first,ng,cross)
        real(dp), intent(in) :: z(:)
        integer, intent(in) :: first(:,:),ng(:)
        real(dp), intent(out) :: cross(:)
        real(dp), allocatable :: subtotal(:),next_total(:)
        real(dp) :: s,ss,child
        integer :: l,g,i,ic
        cross=0.0_dp
        ! Cross products of child totals give exactly the pairs whose deepest
        ! common prefix is l, without subtracting two large cumulative sums.
        allocate(subtotal(size(z)),next_total(size(z)))
        subtotal=z
        do l=size(ng),1,-1
            ic=1
            do g=1,ng(l)
                s=0.0_dp
                ss=0.0_dp
                if (l==size(ng)) then
                    do i=first(g,l),first(g+1,l)-1
                        child=subtotal(i)
                        ss=ss+s*child
                        s=s+child
                    end do
                else
                    do while (ic<=ng(l+1))
                        if (first(ic,l+1)>=first(g+1,l)) exit
                        child=subtotal(ic)
                        ss=ss+s*child
                        s=s+child
                        ic=ic+1
                    end do
                end if
                next_total(g)=s
                cross(l)=cross(l)+ss
            end do
            subtotal(:ng(l))=next_total(:ng(l))
        end do
    end subroutine nested_pair_totals

    subroutine nested_matrices(x,v,dmu,z,first,ng,rho,bread,score,meat,md_total,md)
        !! R = d I + sum_l rho_l Z_l Z_l^T. Apply R^-1 by bottom-up rank-one updates.
        real(dp), intent(in) :: x(:,:),v(:),dmu(:),z(:),rho(:)
        integer, intent(in) :: first(:,:),ng(:)
        real(dp), intent(out) :: bread(:,:),score(:)
        real(dp), intent(out), optional :: meat(:,:)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2))
        real(dp), allocatable :: design(:,:),rhs(:,:),w(:)
        real(dp) :: a,den,fac,s(size(x,2)+1),sg(size(x,2))
        integer :: n,p,l,g,i,j,lo,hi
        n=size(x,1)
        p=size(x,2)
        allocate(design(n,p),rhs(n,p+1),w(n))
        do j=1,p
            design(:,j)=x(:,j)*dmu/sqrt(v)
        end do
        a=1.0_dp-sum(rho)
        rhs(:,:p)=design/a
        rhs(:,p+1)=z/a
        w=1.0_dp/a
        do l=size(ng),1,-1
            if (rho(l)<=0.0_dp) cycle
            do g=1,ng(l)
                lo=first(g,l)
                hi=first(g+1,l)-1
                den=1.0_dp+rho(l)*sum(w(lo:hi))
                fac=rho(l)/den
                s=fac*sum(rhs(lo:hi,:),dim=1)
                do j=1,p+1
                    rhs(lo:hi,j)=rhs(lo:hi,j)-w(lo:hi)*s(j)
                end do
                w(lo:hi)=w(lo:hi)/den
            end do
        end do
        bread=matmul(transpose(design),rhs(:,:p))
        bread=0.5_dp*(bread+transpose(bread))
        score=matmul(transpose(design),rhs(:,p+1))
        if (present(meat)) meat=0.0_dp
        if (present(meat) .or. present(md)) then
            do g=1,ng(1)
                lo=first(g,1)
                hi=first(g+1,1)-1
                sg=matmul(transpose(design(lo:hi,:)),rhs(lo:hi,p+1))
                if (present(md)) then
                    bg=matmul(transpose(design(lo:hi,:)),rhs(lo:hi,:p))
                    call gee_md_add(md,md_total,bg,sg)
                end if
                if (present(meat)) then
                    do j=1,p
                        do i=1,p
                            meat(i,j)=meat(i,j)+sg(i)*sg(j)
                        end do
                    end do
                end if
            end do
        end if
    end subroutine nested_matrices

    function gee_fit_regularized(y,x,groups,pen_wt,family,cov_struct,offset,scad_param, &
                                 max_iter,ddof_scale,update_assoc,ctol,ztol,eps,scale) result(res)
        !! Penalized GEE with locally quadratic SCAD approximation, following
        !! statsmodels GEE.fit_regularized (Wang, Zhou and Qu, 2012).
        !! One penalty weight applies to every coefficient, including intercepts.
        real(dp), intent(in) :: y(:)              !! outcomes, length n
        real(dp), intent(in) :: x(:,:)            !! covariates, shape (n,p)
        integer, intent(in) :: groups(:)          !! arbitrary integer cluster labels, length n
        real(dp), intent(in) :: pen_wt             !! SCAD penalty weight, >=0
        character(len=*), intent(in), optional :: family    !! gaussian/binomial/poisson
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable
        real(dp), intent(in), optional :: offset(:) !! linear predictor offsets (n)
        real(dp), intent(in), optional :: scad_param !! SCAD shape (>1), default 3.7
        integer, intent(in), optional :: max_iter   !! update limit, default 100
        integer, intent(in), optional :: ddof_scale !! scale correction, default p
        integer, intent(in), optional :: update_assoc !! association update interval, default 5
        real(dp), intent(in), optional :: ctol     !! update L2 convergence tolerance, default 1e-5
        real(dp), intent(in), optional :: ztol     !! post-fit zero cutoff, default 0.001
        real(dp), intent(in), optional :: eps      !! SCAD quadratic smoothing, default 1e-6
        real(dp), intent(in), optional :: scale    !! optional fixed dispersion, >0
        type(gee_regularized_results) :: res
        real(dp), allocatable :: off(:), beta(:), mu(:), v(:), dmu(:), z(:)
        real(dp), allocatable :: bread(:,:), score(:), meat(:,:), h(:,:), hinv(:,:), rhs(:), delta(:), en(:)
        real(dp), allocatable :: history(:,:)
        integer, allocatable :: group(:), group_label(:), group_size(:)
        integer :: n,p,ng,g,i,j,it,maxit,nacc,ddof,assoc_interval,maxgroup
        real(dp) :: a,pen,tolerance,zero_tol,smooth,rho,ap,sc,scale_now
        logical :: ok,exchangeable,converged
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite responses or predictors'
            return
        end if
        if (present(family)) res%family=family
        if (present(cov_struct)) res%cov_struct=cov_struct
        select case (trim(res%family))
        case ('gaussian')
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp)) then
                res%message='Binomial GEE requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y))) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case default
            res%message='Unsupported canonical-link GEE family'
            return
        end select
        select case (trim(res%cov_struct))
        case ('independence')
            exchangeable=.false.
        case ('exchangeable')
            exchangeable=.true.
        case default
            res%message='Unsupported GEE working correlation'
            return
        end select
        pen=pen_wt
        a=3.7_dp
        if (present(scad_param)) a=scad_param
        maxit=100
        if (present(max_iter)) maxit=max_iter
        ddof=p
        if (present(ddof_scale)) ddof=ddof_scale
        assoc_interval=5
        if (present(update_assoc)) assoc_interval=update_assoc
        tolerance=1.0e-5_dp
        if (present(ctol)) tolerance=ctol
        zero_tol=1.0e-3_dp
        if (present(ztol)) zero_tol=ztol
        smooth=1.0e-6_dp
        if (present(eps)) smooth=eps
        if (.not. ieee_is_finite(pen) .or. .not. ieee_is_finite(a) .or. &
            .not. ieee_is_finite(tolerance) .or. .not. ieee_is_finite(zero_tol) .or. &
            .not. ieee_is_finite(smooth)) then
            res%message='Nonfinite GEE regularization settings'
            return
        end if
        if (pen<0.0_dp .or. a<=1.0_dp .or. maxit<=0 .or. ddof<0 .or. ddof>=n .or. &
            assoc_interval<=0 .or. tolerance<=0.0_dp .or. zero_tol<0.0_dp .or. smooth<=0.0_dp) then
            res%message='Invalid SCAD weight, shape, iteration or convergence setting'
            return
        end if
        if (present(scale)) then
            if (.not. ieee_is_finite(scale) .or. scale<=0.0_dp) then
                res%message='Fixed dispersion must be positive and finite'
                return
            end if
        end if
        allocate(off(n),group(n),group_label(n),group_size(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite GEE offsets'
                return
            end if
            off=offset
        end if
        ng=0
        group_size=0
        do i=1,n
            g=0
            do j=1,ng
                if (groups(i)==group_label(j)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                group_label(ng)=groups(i)
                g=ng
            end if
            group(i)=g
            group_size(g)=group_size(g)+1
        end do
        res%n_groups=ng
        maxgroup=maxval(group_size(1:ng))
        if (exchangeable .and. maxgroup<=1) then
            res%message='Exchangeable GEE requires repeated observations within clusters'
            return
        end if
        res%penalty_weight=pen
        res%scad_parameter=a
        allocate(beta(p),mu(n),v(n),dmu(n),z(n),bread(p,p),score(p),meat(p,p), &
                 h(p,p),hinv(p,p),rhs(p),delta(p),en(p),history(p,maxit))
        beta=0.0_dp
        rho=0.0_dp
        nacc=0
        converged=.false.
        do it=1,maxit
            call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
            if (.not. ok) then
                res%message='Invalid mean or variance in SCAD GEE update'
                res%status=3
                return
            end if
            call gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score)
            do j=1,p
                ap=abs(beta(j))
                if (pen==0.0_dp) then
                    en(j)=0.0_dp
                else if (ap<=pen) then
                    en(j)=pen/(smooth+ap)
                else if (ap<a*pen) then
                    en(j)=(a*pen-ap)/((a-1.0_dp)*(smooth+ap))
                else
                    en(j)=0.0_dp
                end if
            end do
            h=bread
            do j=1,p
                h(j,j)=h(j,j)+real(ng,dp)*en(j)
            end do
            rhs=score-real(ng,dp)*en*beta
            call gee_linear_solve(h,rhs,delta,ok)
            if (.not. ok) then
                res%status=3
                res%message='Singular matrix in SCAD GEE update'
                return
            end if
            scale_now=1.0_dp
            if (res%family=='gaussian') scale_now=sum(z*z)/real(n-ddof,dp)
            if (present(scale)) scale_now=scale
            if (.not. ieee_is_finite(scale_now) .or. scale_now<=0.0_dp) then
                res%status=3
                res%message='Invalid GEE dispersion estimate'
                return
            end if
            h=h*scale_now
            res%iterations=it
            ! Python statsmodels requires at least 21 accepted updates.
            if (it>21 .and. sqrt(sum(delta*delta))<tolerance) then
                converged=.true.
                exit
            end if
            beta=beta+delta
            if (.not. all(ieee_is_finite(beta))) then
                res%status=3
                res%message='Nonfinite SCAD GEE coefficient update'
                return
            end if
            nacc=nacc+1
            history(:,nacc)=beta
            if (exchangeable .and. it>1 .and. mod(it-1,assoc_interval)==0) then
                call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
                if (.not. ok) then
                    res%status=3
                    res%message='Invalid mean during working-correlation update'
                    return
                end if
                call gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
                if (.not. ok) then
                    res%status=3
                    res%message='Singular exchangeable working correlation'
                    return
                end if
            end if
        end do
        where (abs(beta)<zero_tol) beta=0.0_dp
        res%params=beta
        res%history=history(:,1:nacc)
        res%selected=beta/=0.0_dp
        res%n_selected=count(res%selected)
        call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
        if (.not. ok) then
            res%status=3
            res%message='Invalid means at thresholded SCAD solution'
            return
        end if
        if (exchangeable) then
            call gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
            if (.not. ok) then
                res%status=3
                res%message='Invalid final exchangeable correlation'
                return
            end if
        end if
        call gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score,meat)
        call gee_inverse(h,hinv,ok)
        if (.not. ok) then
            res%status=3
            res%message='Singular penalized covariance matrix'
            return
        end if
        res%dep_params=rho
        res%fittedvalues=mu
        res%scale=1.0_dp
        if (res%family=='gaussian') res%scale=sum(z*z)/real(n-ddof,dp)
        if (present(scale)) res%scale=scale
        res%cov_naive=hinv
        res%cov_robust=matmul(matmul(hinv,meat),hinv)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        res%bse=sqrt(max(0.0_dp,[(res%cov_robust(j,j),j=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do j=1,p
            if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        res%score_inf_norm=maxval(abs(score))
        res%converged=converged
        if (converged) then
            res%status=0
            res%message='SCAD GEE converged'
        else
            res%status=2
            res%message='SCAD GEE iteration limit reached'
        end if
    end function gee_fit_regularized

    subroutine gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
        !! Match statsmodels' exchangeable Pearson moment normalization.
        real(dp), intent(in) :: z(:)             !! Pearson residuals, length n
        integer, intent(in) :: group(:)          !! mapped group indices, length n
        integer, intent(in) :: group_size(:)     !! counts by group index
        integer, intent(in) :: ng                !! cluster count
        integer, intent(in) :: n                 !! total observation count
        integer, intent(in) :: ddof              !! dispersion correction
        integer, intent(in) :: maxgroup          !! maximum cluster size
        real(dp), intent(out) :: rho             !! exchangeable working correlation
        logical, intent(out) :: ok               !! stable moment estimate
        real(dp) :: pairs, cross, zz, sg, scale_now
        integer :: g
        pairs=0.0_dp
        cross=0.0_dp
        zz=sum(z*z)
        ok=.false.
        if (zz<=tiny(zz)) return
        do g=1,ng
            sg=sum(z,mask=group==g)
            cross=cross+0.5_dp*(sg*sg-sum(z*z,mask=group==g))
            pairs=pairs+0.5_dp*real(group_size(g)*(group_size(g)-1),dp)
        end do
        if (pairs<=real(ddof,dp)) return
        scale_now=zz/real(n-ddof,dp)
        rho=cross/(scale_now*(pairs-real(ddof,dp)))
        if (.not. ieee_is_finite(rho)) return
        rho=max(-1.0_dp/real(maxgroup-1,dp)+1.0e-8_dp,min(1.0_dp-1.0e-8_dp,rho))
        ok=.true.
    end subroutine gee_scad_association

    pure logical function gee_positive_family(family) result(ok)
        character(len=*), intent(in) :: family
        ok=family=='gamma'.or.family=='inverse_gaussian'.or.family=='tweedie'
    end function gee_positive_family

    pure logical function gee_extended_log_family(family) result(ok)
        character(len=*), intent(in) :: family
        ok=gee_positive_family(family).or.family=='negative_binomial'
    end function gee_extended_log_family

    pure logical function gee_family_parameters_valid(family,alpha,var_power) result(ok)
        character(len=*), intent(in) :: family
        real(dp), intent(in) :: alpha,var_power
        ok=.true.
        if (family=='negative_binomial') ok=ieee_is_finite(alpha).and.alpha>=1.0e-8_dp.and.alpha<=1.0e8_dp
        if (family=='tweedie') ok=ieee_is_finite(var_power).and.var_power>1.0_dp.and.var_power<2.0_dp
    end function gee_family_parameters_valid

    pure elemental function gee_log_variance(family,mu,alpha,var_power) result(v)
        character(len=*), intent(in) :: family
        real(dp), intent(in) :: mu,alpha,var_power
        real(dp) :: v
        select case(family)
        case('negative_binomial')
            v=mu*(1.0_dp+alpha*mu)
        case('tweedie')
            v=mu**var_power
        case('gamma')
            v=mu*mu
        case('inverse_gaussian')
            v=mu*mu*mu
        case default
            v=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
    end function gee_log_variance

    pure elemental function gee_qic_expm1(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v,term
        integer :: i
        if (abs(x)>0.5_dp) then
            v=exp(x)-1.0_dp
        else
            v=x
            term=x
            do i=2,32
                term=term*x/real(i,dp)
                v=v+term
            end do
        end if
    end function gee_qic_expm1

    subroutine gee_positive_start(y,x,off,beta,ok,w)
        ! Approximate starting predictor by projecting log(y)-offset on the design.
        ! This avoids the very large initial scores of a zero-coefficient fit.
        real(dp), intent(in) :: y(:),x(:,:),off(:)
        real(dp), intent(out) :: beta(:)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: w(:)
        real(dp) :: xs(size(x,1),size(x,2)), target(size(y)), scl(size(x,2))
        integer :: j
        if (any(y==0.0_dp)) then
            if (maxval(y)<=0.0_dp) then
                ok=.false.
                return
            end if
            target=log(max(y,0.1_dp*sum(y)/real(size(y),dp)))-off
        else
            target=log(y)-off
        end if
        do j=1,size(x,2)
            scl(j)=maxval(abs(x(:,j)))
            if (scl(j)<=tiny(1.0_dp)) then
                ok=.false.
                return
            end if
            xs(:,j)=x(:,j)/scl(j)
        end do
        if (present(w)) then
            xs=xs*spread(sqrt(w),2,size(x,2))
            target=target*sqrt(w)
        end if
        call gee_linear_solve(matmul(transpose(xs),xs),matmul(transpose(xs),target),beta,ok)
        if (.not.ok) return
        beta=beta/scl
        ok=all(ieee_is_finite(beta))
    end subroutine gee_positive_start

    logical function gee_link_valid(res,link) result(ok)
        class(gee_results), intent(inout) :: res
        character(len=*), intent(in), optional :: link
        character(len=32) :: lk
        select case(res%family)
        case('gaussian'); lk='identity'
        case('binomial'); lk='logit'
        case default; lk='log'
        end select
        if (present(link)) then
            if (len_trim(link)>0) then
                if (len_trim(link)>len(lk)) then
                    res%message='Unsupported GEE link'
                    ok=.false.; return
                end if
                lk=trim(link)
            end if
        end if
        if (lk=='ident') lk='identity'
        if (lk=='inv'.or.lk=='inverse_power') lk='inverse'
        if (lk=='complementary_log_log') lk='cloglog'
        select case(res%family)
        case('gaussian'); ok=lk=='identity'.or.lk=='log'.or.lk=='inverse'
        case('binomial'); ok=lk=='logit'.or.lk=='probit'.or.lk=='cloglog'
        case('poisson','gamma','inverse_gaussian','negative_binomial','tweedie'); ok=lk=='log'
        case default; ok=.false.
        end select
        if (ok) then
            res%link=lk
        else
            res%message='Unsupported GEE family/link combination'
        end if
    end function gee_link_valid

    pure logical function gee_new_link(family,link) result(ok)
        character(len=*), intent(in) :: family,link
        ok=(family=='gaussian'.and.(link=='log'.or.link=='inverse')).or. &
            (family=='binomial'.and.(link=='probit'.or.link=='cloglog'))
    end function gee_new_link

    subroutine gee_link_derivative(family,link,mu,dmu,ok)
        ! Reconstruct the noncanonical derivative from fitted means for QIC and score tests.
        character(len=*), intent(in) :: family,link
        real(dp), intent(in) :: mu(:)
        real(dp), intent(out) :: dmu(:)
        logical, intent(out) :: ok
        real(dp), parameter :: pi=acos(-1.0_dp)
        integer :: i
        ok=.false.
        if (.not.all(ieee_is_finite(mu))) return
        if (family=='gaussian') then
            select case(link)
            case('log')
                if (any(mu<=0.0_dp)) return
                dmu=mu
            case('inverse')
                if (any(mu==0.0_dp).or.maxval(abs(mu))>1.0e60_dp) return
                dmu=-mu**2
            case default; return
            end select
        else if (family=='binomial') then
            if (any(mu<=0.0_dp).or.any(mu>=1.0_dp)) return
            select case(link)
            case('probit')
                do i=1,size(mu)
                    dmu(i)=exp(-0.5_dp*normal_isf(mu(i))**2)/sqrt(2.0_dp*pi)
                end do
            case('cloglog')
                do i=1,size(mu)
                    dmu(i)=-(1.0_dp-mu(i))*gee_qic_log1p(-mu(i))
                end do
            case default; return
            end select
        else
            return
        end if
        ok=all(ieee_is_finite(dmu)).and.all(dmu/=0.0_dp)
    end subroutine gee_link_derivative

    subroutine gee_new_link_start(y,x,off,family,link,beta,ok,w)
        real(dp), intent(in) :: y(:),x(:,:),off(:)
        character(len=*), intent(in) :: family,link
        real(dp), intent(out) :: beta(:)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: w(:)
        real(dp) :: xs(size(x,1),size(x,2)),target(size(y)),scl(size(x,2)),yn(size(y))
        real(dp) :: mu(size(y)),v(size(y)),d(size(y)),z(size(y)),s,avg,sgn
        integer :: j
        beta=0.0_dp
        if (family=='gaussian') then
            s=maxval(abs(y))
            if (s==0.0_dp) s=1.0_dp
            ok=.false.
            if (abs(log(s))>120.0_dp) return
            yn=y/s
            avg=sum(yn)/real(size(y),dp)
            if (present(w)) avg=sum(w*yn)/sum(w)
            if (link=='log') then
                target=log(max(0.5_dp*(yn+max(avg,0.05_dp)),0.01_dp))+log(s)-off
            else
                sgn=sign(1.0_dp,avg)
                target=sgn/(s*max(0.5_dp*(sgn*yn+max(abs(avg),0.05_dp)),0.05_dp))-off
            end if
            do j=1,size(x,2)
                scl(j)=maxval(abs(x(:,j)))
                if (scl(j)<=tiny(1.0_dp)) return
                xs(:,j)=x(:,j)/scl(j)
            end do
            if (present(w)) then
                xs=xs*spread(sqrt(w),2,size(x,2))
                target=target*sqrt(w)
            end if
            call gee_linear_solve(matmul(transpose(xs),xs),matmul(transpose(xs),target),beta,ok)
            if (.not.ok) return
            beta=beta/scl
            if (link=='inverse') then
                ok=all(sgn*(matmul(x,beta)+off)>0.0_dp)
                if (.not.ok) return
            end if
        end if
        call gee_working(y,x,off,beta,family,mu,v,d,z,ok,link=link)
    end subroutine gee_new_link_start

    subroutine gee_damped_update(y,x,off,beta,delta,family,link,step,ok)
        real(dp), intent(in) :: y(:),x(:,:),off(:),beta(:),delta(:)
        character(len=*), intent(in) :: family,link
        real(dp), intent(inout) :: step
        logical, intent(out) :: ok
        real(dp) :: mu(size(y)),v(size(y)),d(size(y)),z(size(y)),eta(size(y)),de(size(y))
        integer :: k
        eta=matmul(x,beta)+off
        de=matmul(x,delta)
        if (link=='log') step=min(step,2.0_dp/max(2.0_dp,maxval(abs(de))))
        do k=1,60
            if (link=='inverse') then
                if (any((eta+step*de>0.0_dp).neqv.(eta>0.0_dp))) then
                    step=0.5_dp*step
                    cycle
                end if
            end if
            call gee_working(y,x,off,beta+step*delta,family,mu,v,d,z,ok,link=link)
            if (ok) return
            step=0.5_dp*step
        end do
        ok=.false.
    end subroutine gee_damped_update

    subroutine gee_working(y,x,offset,beta,family,mu,v,dmu,z,ok,alpha,var_power,link)
        real(dp), intent(in) :: y(:)         !! observed response (n)
        real(dp), intent(in) :: x(:,:)       !! design (n,p)
        real(dp), intent(in) :: offset(:)    !! fixed link offsets (n)
        real(dp), intent(in) :: beta(:)      !! candidate coefficients (p)
        character(len=*), intent(in) :: family !! response family
        real(dp), intent(out) :: mu(:)       !! means (n)
        real(dp), intent(out) :: v(:)        !! variance function (n)
        real(dp), intent(out) :: dmu(:)      !! derivative of mean w.r.t. link (n)
        real(dp), intent(out) :: z(:)        !! Pearson residuals (n)
        logical, intent(out) :: ok          !! valid moments
        real(dp), intent(in), optional :: alpha,var_power
        character(len=*), intent(in), optional :: link
        real(dp) :: eta(size(y)),a,power
        integer :: i
        a=1.0_dp
        power=1.5_dp
        if (present(alpha)) a=alpha
        if (present(var_power)) power=var_power
        eta=matmul(x,beta)+offset
        ok=.true.
        if (.not. all(ieee_is_finite(eta))) then
            ok=.false.
            return
        end if
        if (present(link)) then
            if (gee_new_link(family,link)) then
                do i=1,size(y)
                    ! Limit pathological intermediate values before evaluating link powers.
                    if (link=='inverse'.and.abs(eta(i))<1.0e-60_dp) then
                        ok=.false.; return
                    end if
                    if (link=='log'.and.abs(eta(i))>120.0_dp) then
                        ok=.false.; return
                    end if
                    call glm_prediction_mean(family,link,a,1.0_dp,eta(i),mu(i),dmu(i),ok)
                    if (.not.ok) return
                end do
                v=1.0_dp
                if (family=='binomial') v=mu*(1.0_dp-mu)
                if (any(v<=0.0_dp)) then
                    ok=.false.; return
                end if
                z=(y-mu)/sqrt(v)
                ok=all(ieee_is_finite(z))
                return
            end if
        end if
        select case (trim(family))
        case ('gaussian')
            mu=eta
            v=1.0_dp
            dmu=1.0_dp
        case ('binomial')
            mu=1.0_dp/(1.0_dp+exp(-max(-30.0_dp,min(30.0_dp,eta))))
            v=max(1.0e-12_dp,mu*(1.0_dp-mu))
            dmu=mu*(1.0_dp-mu)
        case ('poisson')
            if (maxval(eta)>30.0_dp) then
                ok=.false.
                return
            end if
            mu=exp(max(-30.0_dp,eta))
            v=max(1.0e-12_dp,mu)
            dmu=mu
        case ('gamma','inverse_gaussian','negative_binomial','tweedie')
            ! Do not clip the log link: clipping would change the score.
            if (any(abs(eta)>30.0_dp)) then
                ok=.false.
                return
            end if
            mu=exp(eta)
            dmu=mu
            v=gee_log_variance(family,mu,a,power)
        case default
            ok=.false.
            return
        end select
        z=(y-mu)/sqrt(v)
        ok=all(ieee_is_finite(z))
    end subroutine gee_working

    subroutine gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score,meat,md_total,md)
        !! Sum cluster scores and information without forming dense V_g^-1.
        real(dp), intent(in) :: x(:,:)          !! design (n,p)
        real(dp), intent(in) :: v(:)            !! response variance function (n)
        real(dp), intent(in) :: dmu(:)          !! response derivative (n)
        real(dp), intent(in) :: z(:)            !! Pearson residual (n)
        integer, intent(in) :: group(:)        !! mapped group identifiers (n)
        integer, intent(in) :: ng              !! number of groups
        integer, intent(in) :: group_size(:)   !! group counts
        real(dp), intent(in) :: rho            !! working exchangeable correlation
        real(dp), intent(out) :: bread(:,:)    !! GEE sensitivity (p,p)
        real(dp), intent(out) :: score(:)      !! GEE total score (p)
        real(dp), intent(out), optional :: meat(:,:) !! score outer products (p,p)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2))
        real(dp) :: d(size(x,2)), sd(size(x,2)), dz(size(x,2)), sg(size(x,2))
        real(dp) :: denom, adjust, sumz, invfac
        integer :: g, i, j, k, p
        p=size(x,2)
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        do g=1,ng
            bg=0.0_dp
            sd=0.0_dp
            dz=0.0_dp
            sumz=0.0_dp
            do i=1,size(z)
                if (group(i)/=g) cycle
                d=x(i,:)*dmu(i)/sqrt(v(i))
                sd=sd+d
                dz=dz+d*z(i)
                sumz=sumz+z(i)
                do j=1,p
                    do k=1,p
                        bg(j,k)=bg(j,k)+d(j)*d(k)/max(1.0e-12_dp,1.0_dp-rho)
                    end do
                end do
            end do
            invfac=1.0_dp/max(1.0e-12_dp,1.0_dp-rho)
            denom=1.0_dp+real(group_size(g)-1,dp)*rho
            adjust=rho/denom
            do j=1,p
                do k=1,p
                    bg(j,k)=bg(j,k)-invfac*adjust*sd(j)*sd(k)
                end do
            end do
            bread=bread+bg
            sg=invfac*(dz-adjust*sd*sumz)
            score=score+sg
            if (present(md)) call gee_md_add(md,md_total,bg,sg)
            if (present(meat)) then
                do j=1,p
                    do k=1,p
                        meat(j,k)=meat(j,k)+sg(j)*sg(k)
                    end do
                end do
            end if
        end do
    end subroutine gee_matrices

    logical function gee_cov_type_valid(res,cov_type) result(ok)
        class(gee_results), intent(inout) :: res
        character(len=*), intent(in), optional :: cov_type
        ok=.true.
        if (.not. present(cov_type)) return
        select case (trim(cov_type))
        case ('robust','naive','bias_reduced')
            res%cov_type=trim(cov_type)
        case default
            res%message='Unsupported GEE covariance type'
            ok=.false.
        end select
    end function gee_cov_type_valid

    subroutine gee_md_begin(res,p)
        class(gee_results), intent(inout) :: res
        integer, intent(in) :: p
        allocate(res%cov_robust_bc(p,p))
        res%cov_robust_bc=0.0_dp
        res%bias_reduced_failed_clusters=0
    end subroutine gee_md_begin

    subroutine gee_md_add(res,total,bg,sg)
        !! Mancl-DeRouen: corrected coefficient influence = (B-B_g)^(-1) s_g.
        !! Scale by the full information diagonal before factorization; a
        !! nearly singular leave-cluster-out information matrix is not usable.
        class(gee_results), intent(inout) :: res
        real(dp), intent(in) :: total(:,:)
        real(dp), intent(in) :: bg(:,:)
        real(dp), intent(in) :: sg(:)
        real(dp) :: a(size(sg),size(sg)),l(size(sg),size(sg)),v(size(sg)),d(size(sg))
        integer :: i,j,p
        logical :: ok
        p=size(sg)
        d=[(total(i,i),i=1,p)]
        ok=all(ieee_is_finite(d)) .and. all(d>0.0_dp)
        if (ok) then
            d=sqrt(d)
            do j=1,p
                a(:,j)=(total(:,j)-bg(:,j))/d/d(j)
            end do
            a=0.5_dp*(a+transpose(a))
            call unstructured_cholesky(a,l,ok)
            if (ok) ok=minval([(l(i,i),i=1,p)])>1.0e-6_dp
        end if
        if (ok) then
            v=sg/d
            do i=1,p
                v(i)=(v(i)-dot_product(l(i,:i-1),v(:i-1)))/l(i,i)
            end do
            do i=p,1,-1
                v(i)=(v(i)-dot_product(l(i+1:p,i),v(i+1:p)))/l(i,i)
            end do
            v=v/d
            ok=all(ieee_is_finite(v))
        end if
        if (.not. ok) then
            res%bias_reduced_failed_clusters=res%bias_reduced_failed_clusters+1
            return
        end if
        do j=1,p
            res%cov_robust_bc(:,j)=res%cov_robust_bc(:,j)+v*v(j)
        end do
    end subroutine gee_md_add

    subroutine gee_select_covariance(res,scl)
        class(gee_results), intent(inout) :: res
        real(dp), intent(in), optional :: scl(:) !! scales of internally normalized predictors
        integer :: j,p
        real(dp) :: nan
        if (res%cov_type=='robust') return
        p=size(res%params)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%zvalues=nan
        res%pvalues=nan
        select case (res%cov_type)
        case ('naive')
            res%bse=sqrt(max(0.0_dp,[(res%cov_naive(j,j),j=1,p)]))
        case ('bias_reduced')
            res%bias_reduced_available=res%n_groups>1 .and. res%bias_reduced_failed_clusters==0
            if (.not. res%bias_reduced_available) then
                res%cov_robust_bc=nan
                res%bse=nan
                if (res%status==0) res%message='Converged; bias-reduced covariance unavailable (singular cluster deletion)'
                return
            end if
            if (present(scl)) then
                do j=1,p
                    res%cov_robust_bc(:,j)=res%cov_robust_bc(:,j)/scl/scl(j)
                end do
            end if
            res%cov_robust_bc=0.5_dp*(res%cov_robust_bc+transpose(res%cov_robust_bc))
            res%bse=sqrt(max(0.0_dp,[(res%cov_robust_bc(j,j),j=1,p)]))
        end select
        do j=1,p
            if (res%bse(j)<=0.0_dp) cycle
            res%zvalues(j)=res%params(j)/res%bse(j)
            res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
        end do
    end subroutine gee_select_covariance

    subroutine gee_linear_solve(a,b,x,ok)
        !! Small dense system with Gaussian elimination and scaled partial pivoting.
        real(dp), intent(in) :: a(:,:)        !! nonsingular coefficient matrix (p,p)
        real(dp), intent(in) :: b(:)          !! right-hand side (p)
        real(dp), intent(out) :: x(:)         !! solution (p)
        logical, intent(out) :: ok           !! solver success
        real(dp) :: aa(size(b),size(b)), bb(size(b)), pivot_row(size(b)), fac, temp, scale
        integer :: n,i,k,ip
        n=size(b)
        aa=a
        bb=b
        scale=max(1.0_dp,maxval(abs(a)))
        ok=.false.
        do k=1,n
            ip=maxloc(abs(aa(k:n,k)),dim=1)+k-1
            if (abs(aa(ip,k))<=1.0e-13_dp*scale) return
            if (ip/=k) then
                pivot_row=aa(ip,:)
                aa(ip,:)=aa(k,:)
                aa(k,:)=pivot_row
                temp=bb(ip)
                bb(ip)=bb(k)
                bb(k)=temp
            end if
            do i=k+1,n
                fac=aa(i,k)/aa(k,k)
                aa(i,k:n)=aa(i,k:n)-fac*aa(k,k:n)
                bb(i)=bb(i)-fac*bb(k)
            end do
        end do
        x=0.0_dp
        do k=n,1,-1
            x(k)=(bb(k)-sum(aa(k,k+1:n)*x(k+1:n)))/aa(k,k)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine gee_linear_solve

    subroutine gee_inverse(a,inverse,ok)
        !! Invert the GEE sensitivity matrix through p linear solves.
        real(dp), intent(in) :: a(:,:)         !! sensitivity matrix (p,p)
        real(dp), intent(out) :: inverse(:,:) !! inverse sensitivity (p,p)
        logical, intent(out) :: ok           !! success flag
        real(dp) :: e(size(a,1)), x(size(a,1))
        integer :: j
        inverse=0.0_dp
        do j=1,size(a,1)
            e=0.0_dp
            e(j)=1.0_dp
            call gee_linear_solve(a,e,x,ok)
            if (.not. ok) return
            inverse(:,j)=x
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
    end subroutine gee_inverse

    function gee_predict(self,x,offset) result(mu)
        !! Marginal means at new covariates and fixed link offsets.
        class(gee_results), intent(in) :: self !! fitted GEE
        real(dp), intent(in) :: x(:,:)       !! new design (m,p)
        real(dp), intent(in), optional :: offset(:) !! new fixed offsets (m)
        real(dp), allocatable :: mu(:)      !! response means (m)
        real(dp), allocatable :: eta(:)
        integer :: n,i
        real(dp) :: der
        logical :: ok
        n=size(x,1)
        allocate(mu(n))
        mu=ieee_value(1.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%params)) return
        if (size(x,2)/=size(self%params)) return
        eta=matmul(x,self%params)
        if (present(offset)) then
            if (size(offset)/=n) return
            eta=eta+offset
        end if
        if (gee_new_link(self%family,self%link)) then
            do i=1,n
                if (self%link=='inverse'.and.abs(eta(i))<1.0e-60_dp) cycle
                if (self%link=='log'.and.abs(eta(i))>120.0_dp) cycle
                call glm_prediction_mean(self%family,self%link,self%alpha,1.0_dp,eta(i),mu(i),der,ok)
                if (.not.ok) mu(i)=ieee_value(0.0_dp,ieee_quiet_nan)
            end do
            return
        end if
        select case (self%family)
        case ('gaussian')
            mu=eta
        case ('binomial')
            mu=1.0_dp/(1.0_dp+exp(-max(-30.0_dp,min(30.0_dp,eta))))
        case ('poisson')
            if (maxval(eta)>30.0_dp) return
            mu=exp(max(-30.0_dp,eta))
        case ('gamma','inverse_gaussian','negative_binomial','tweedie')
            if (.not.all(ieee_is_finite(eta))) return
            if (any(abs(eta)>30.0_dp)) return
            mu=exp(eta)
        end select
    end function gee_predict
end module statsmodels_gee
