! SPDX-License-Identifier: MIT
! GLM score tests with efficient-score nuisance projection.
! General family/link score and Hessian factors follow statsmodels 0.14.6.
module statsmodels_glm_score
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm, only: glm_results, glm_binomial, glm_poisson
    use statsmodels_glm_power, only: glm_power_results, glm_gaussian, glm_gamma, glm_inverse_gaussian, glm_tweedie
    use statsmodels_glm_negative_binomial, only: glm_negative_binomial, glm_negative_binomial_results
    use statsmodels_glm_score_core, only: glm_score_test_result, glm_score_test_from_eta, weighted_columns, orthogonalize
    use statsmodels_glm_constrained, only: glm_constrained_results, glm_fit_constrained
    use statsmodels_regression, only: add_constant
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    public :: glm_score_test, glm_score_test_constrained, glm_score_test_from_null, glm_score_test_result

    public :: glm_score_test_general, glm_score_test_from_eta

contains
    function glm_score_test(y,x,exog_extra,family,add_intercept,offset,cov_type,max_iter,tol, &
                            statsmodels_compat) result(res)
        !! Test additional columns, with zero coefficients under the null.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: exog_extra(:,:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        character(len=*), intent(in), optional :: cov_type
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: statsmodels_compat
        type(glm_score_test_result) :: res
        type(glm_results) :: fit
        real(dp), allocatable :: design(:,:), fixed(:)
        res%message='Need finite matching response and designs with at least three observations'
        if (size(y)<3.or.size(x,1)/=size(y).or.size(exog_extra,1)/=size(y)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(exog_extra))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        allocate(fixed(size(y)))
        fixed=0.0_dp
        if (present(offset)) then
            res%message='Invalid offset'
            if (size(offset)/=size(y).or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        select case(family)
        case('binomial')
            fit=glm_binomial(y,design,offset=fixed,max_iter=max_iter,tol=tol)
        case('poisson')
            fit=glm_poisson(y,design,offset=fixed,max_iter=max_iter,tol=tol)
        case default
            res%message='Supported families are binomial and poisson'
            return
        end select
        res%null_fit_status=fit%status
        if (fit%status/=0) then
            res%status=2
            res%message='Null GLM: '//trim(fit%message)
            return
        end if
        res=glm_score_test_from_null(y,fit%fittedvalues,design,exog_extra,family,cov_type,statsmodels_compat)
        res%null_fit_status=fit%status
        res%null_params=fit%params
    end function

    function glm_score_test_constrained(y,x,r,q,family,add_intercept,offset,cov_type,max_iter,tol, &
                                        statsmodels_compat,exog_extra) result(res)
        !! Test R*beta=q, optionally jointly with zero coefficients on extra columns.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        character(len=*), intent(in), optional :: cov_type
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: statsmodels_compat
        real(dp), intent(in), optional :: exog_extra(:,:)
        type(glm_score_test_result) :: res
        type(glm_constrained_results) :: fit
        real(dp), allocatable :: design(:,:), alternative(:,:)
        if (present(exog_extra)) then
            res%message='Extra design must match response and be finite'
            if (size(exog_extra,1)/=size(y).or..not.all(ieee_is_finite(exog_extra))) return
        end if
        fit=glm_fit_constrained(y,x,r,q,family,add_intercept,offset,max_iter,tol,lr_test=.false.)
        res%null_fit_status=fit%status
        if (fit%status/=0) then
            res%status=2
            res%message='Restricted GLM: '//trim(fit%message)
            return
        end if
        design=x
        if (fit%inserted_intercept) design=add_constant(x)
        if (present(exog_extra)) then
            allocate(alternative(size(y),size(design,2)+size(exog_extra,2)))
            alternative(:,:size(design,2))=design
            alternative(:,size(design,2)+1:)=exog_extra
        else
            alternative=design
        end if
        res=glm_score_test_from_null(y,fit%fittedvalues,matmul(design,fit%null_basis), &
                                     alternative,family,cov_type,statsmodels_compat)
        res%null_fit_status=fit%status
        res%null_params=fit%params
    end function

    function glm_score_test_from_null(y,mu,nuisance,exog_extra,family,cov_type,statsmodels_compat) result(res)
        !! Evaluate at externally fitted means. Nuisance columns span the free
        !! directions of the null predictor; extra columns span added directions.
        !! For canonical links observed and expected information coincide.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: nuisance(:,:)
        real(dp), intent(in) :: exog_extra(:,:)
        character(len=*), intent(in) :: family
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: statsmodels_compat
        type(glm_score_test_result) :: res
        real(dp), allocatable :: w(:), residual(:), u(:,:), v(:,:), scores(:,:), &
            cov(:,:), l(:,:), s(:), solution(:), scales(:)
        real(dp) :: nan, scale
        integer :: n,j,k,pass,istat
        logical :: robust,compat
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%statistic=nan
        res%pvalue=nan
        n=size(y)
        res%message='Need finite response, means and matching designs with n>=3'
        if (n<3.or.size(mu)/=n.or.size(nuisance,1)/=n.or.size(exog_extra,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(mu)).or. &
            .not.all(ieee_is_finite(nuisance)).or..not.all(ieee_is_finite(exog_extra))) return
        robust=.false.
        if (present(cov_type)) then
            select case(cov_type)
            case('nonrobust')
            case('HC0','hc0')
                robust=.true.
                res%cov_type='HC0'
            case default
                res%message='cov_type must be nonrobust or HC0'
                return
            end select
        end if
        compat=.false.
        if (present(statsmodels_compat)) compat=statsmodels_compat
        select case(family)
        case('binomial')
            res%message='Bernoulli responses must be 0/1 and means strictly between 0 and 1'
            if (any(y/=0.0_dp.and.y/=1.0_dp).or.any(mu<=0.0_dp.or.mu>=1.0_dp)) return
            w=sqrt(mu)*sqrt(1.0_dp-mu)
        case('poisson')
            res%message='Poisson responses must be nonnegative integers and means strictly positive'
            if (any(y<0.0_dp.or.y/=anint(y)).or.any(mu<=0.0_dp)) return
            w=sqrt(mu)
        case default
            res%message='Supported families are binomial and poisson'
            return
        end select
        residual=(y-mu)/w
        res%message='Nonfinite standardized residual'
        if (.not.all(ieee_is_finite(residual))) return
        res%fittedvalues=mu
        call weighted_columns(nuisance,w,u)
        call orthogonalize(u,res%rank_null)
        ! Reject nonstationary supplied null means rather than silently testing
        ! at an arbitrary parameter vector.
        if (res%rank_null>0) res%null_score_norm=norm2(matmul(transpose(u(:,:res%rank_null)),residual))
        if (res%null_score_norm>1.0e-6_dp*(1.0_dp+norm2(residual))) then
            res%status=2
            res%message='Null means do not satisfy nuisance score equations'
            return
        end if
        call weighted_columns(exog_extra,w,v)
        do j=1,size(v,2)
            do pass=1,2
                v(:,j)=v(:,j)-matmul(u(:,:res%rank_null),matmul(transpose(u(:,:res%rank_null)),v(:,j)))
            end do
        end do
        call orthogonalize(v,k)
        res%df=k
        res%rank_full=res%rank_null+k
        if (k==0) then
            res%status=3
            res%message='No additional identifiable score directions'
            return
        end if
        if (res%rank_full>=n) then
            res%status=3
            res%message='Full model must have positive residual degrees of freedom'
            return
        end if
        scores=v(:,:k)*spread(residual,2,k)
        s=sum(scores,dim=1)
        res%efficient_score=s
        allocate(cov(k,k))
        cov=0.0_dp
        if (.not.robust) then
            do j=1,k
                cov(j,j)=1.0_dp
            end do
            res%statistic=dot_product(s,s)
        else
            ! HC0 uses uncentered efficient scores; statsmodels 0.14.6
            ! uses n times centered sample covariance with denominator n-1.
            if (compat) scores=scores-spread(s/real(n,dp),1,n)
            allocate(scales(k),l(k,k),solution(k))
            do j=1,k
                scales(j)=norm2(scores(:,j))
                if (scales(j)<=tiny(1.0_dp).or..not.ieee_is_finite(scales(j))) then
                    res%status=4
                    res%message='Singular robust score covariance'
                    return
                end if
            end do
            cov=matmul(transpose(scores),scores)
            scale=1.0_dp
            if (compat) scale=real(n,dp)/real(n-1,dp)
            res%score_covariance=scale*cov
            do j=1,k
                scores(:,j)=scores(:,j)/scales(j)
            end do
            cov=matmul(transpose(scores),scores)
            call cholesky_lower(cov,l,istat)
            if (istat/=linalg_status_success.or.any([(l(j,j)<=1.0e-7_dp,j=1,k)])) then
                res%status=4
                res%message='Singular or ill-conditioned robust score covariance'
                return
            end if
            call solve_lower(l,(s/scales)/sqrt(scale),solution,istat)
            if (istat/=linalg_status_success) then
                res%status=4
                res%message='Robust score covariance solve failed'
                return
            end if
            res%statistic=dot_product(solution,solution)
        end if
        if (.not.robust) res%score_covariance=cov
        if (.not.ieee_is_finite(res%statistic)) then
            res%status=4
            res%message='Nonfinite score statistic'
            return
        end if
        res%pvalue=gammaincc(0.5_dp*real(k,dp),0.5_dp*res%statistic)
        res%status=0
        res%message='OK'
    end function

    function glm_score_test_general(y,x,exog_extra,family,link,add_intercept,offset,exposure, &
        freq_weights,var_weights,n_trials,variance_power,link_power,nb_alpha,cov_type,observed, &
        statsmodels_compat,max_iter,tol,start_params,hypothesis) result(res)
        !! Fit a null GLM and jointly test omitted regressors. y is a proportion for grouped binomial.
        real(dp), intent(in) :: y(:),x(:,:),exog_extra(:,:)
        character(len=*), intent(in) :: family,link
        logical, intent(in), optional :: add_intercept,observed,statsmodels_compat
        real(dp), intent(in), optional :: offset(:),exposure(:),freq_weights(:),var_weights(:),n_trials(:)
        real(dp), intent(in), optional :: variance_power,link_power,nb_alpha,tol,start_params(:)
        character(len=*), intent(in), optional :: cov_type,hypothesis
        integer, intent(in), optional :: max_iter
        type(glm_score_test_result) :: res
        type(glm_results) :: fit
        type(glm_power_results) :: pf
        type(glm_negative_binomial_results) :: nf
        real(dp), allocatable :: design(:,:),fixed(:),params(:),counts(:,:),eta(:)
        real(dp) :: phi,vp
        real(dp), allocatable :: power_arg
        integer :: n,status
        character(len=180) :: msg
        res%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
        res%pvalue=res%statistic
        n=size(y)
        res%message='Invalid response or design shape'
        if (n<3.or.size(x,1)/=n.or.size(exog_extra,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(exog_extra))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        allocate(fixed(n))
        fixed=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        if (present(exposure)) then
            res%message='Exposure requires a non-binomial log link and positive values'
            if (link/='log'.or.family=='binomial'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        if (present(n_trials)) then
            res%message='Binomial trials must be finite positive counts, matching the response'
            if (family/='binomial'.or.size(n_trials)/=n) return
            if (.not.all(ieee_is_finite(n_trials)).or.any(n_trials<=0.0_dp)) return
            if (any(n_trials/=anint(n_trials)).or.any(y<0.0_dp.or.y>1.0_dp)) return
            allocate(counts(n,2))
            counts(:,1)=anint(y*n_trials)
            if (any(abs(y*n_trials-counts(:,1))>1.0e-8_dp*(1.0_dp+abs(counts(:,1))))) return
            counts(:,2)=n_trials-counts(:,1)
        end if
        vp=1.5_dp
        if (present(variance_power)) vp=variance_power
        if (link=='power'.and.present(link_power)) power_arg=link_power
        select case(family)
        case('binomial')
            if (present(n_trials)) then
                fit=glm_binomial(counts,design,offset=fixed,link=link,freq_weights=freq_weights, &
                    var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
            else
                fit=glm_binomial(y,design,offset=fixed,link=link,freq_weights=freq_weights, &
                    var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
            end if
            status=fit%status; msg=fit%message; phi=fit%scale
            if (status==0) params=fit%params
        case('poisson')
            fit=glm_poisson(y,design,offset=fixed,link=link,freq_weights=freq_weights, &
                var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
            status=fit%status; msg=fit%message; phi=fit%scale
            if (status==0) params=fit%params
        case('gaussian')
            pf=glm_gaussian(y,design,offset=fixed,link=link,freq_weights=freq_weights, &
                var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
        case('gamma')
            pf=glm_gamma(y,design,offset=fixed,link=link,freq_weights=freq_weights, &
                var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
        case('inverse_gaussian')
            pf=glm_inverse_gaussian(y,design,offset=fixed,link=link,freq_weights=freq_weights, &
                var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
        case('tweedie')
            pf=glm_tweedie(y,design,vp,offset=fixed,link=link,link_power=power_arg,freq_weights=freq_weights, &
                var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
        case('negative_binomial')
            nf=glm_negative_binomial(y,design,alpha=nb_alpha,offset=fixed,link=link,link_power=power_arg, &
                freq_weights=freq_weights,var_weights=var_weights,max_iter=max_iter,tol=tol,start_params=start_params)
            status=nf%status; msg=nf%message; phi=nf%scale
            if (status==0) params=nf%params
        case default
            res%message='Unsupported GLM family'
            return
        end select
        select case(family)
        case('gaussian','gamma','inverse_gaussian','tweedie')
            status=pf%status; msg=pf%message; phi=pf%scale
            if (status==0) params=pf%params
        end select
        if (status/=0) then
            res%status=2; res%null_fit_status=status
            res%message='Null GLM: '//trim(msg)
            return
        end if
        eta=matmul(design,params)+fixed
        res=glm_score_test_from_eta(y,eta,design,exog_extra,family,link,scale=phi, &
            freq_weights=freq_weights,var_weights=var_weights,n_trials=n_trials,variance_power=vp, &
            link_power=link_power,nb_alpha=nb_alpha,cov_type=cov_type,observed=observed, &
            statsmodels_compat=statsmodels_compat,hypothesis=hypothesis)
        res%null_fit_status=status
        res%null_params=params
    end function

end module statsmodels_glm_score
