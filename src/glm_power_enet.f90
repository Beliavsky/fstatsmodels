! SPDX-License-Identifier: MIT
! Gaussian and positive-response elastic-net GLMs; optional Pearson-scale Gaussian ridge.
module statsmodels_glm_power_enet
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_math, only: expm1_safe
    use scifort_linalg, only: linalg_status_success
    use scifort_linalg_svd, only: svdvals
    use statsmodels_glm_power, only: glm_power_results, prepare_power_weights, tweedie_loglike, &
        discrete_glm_scale, refit_options_valid, power_robust_covariance, expand_refit_covariance
    use statsmodels_regression, only: add_constant, ols, regression_results
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    use statsmodels_glm_prediction, only: glm_set_inference
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: glm_power_fit_regularized, glm_power_regularized_results
    public :: glm_gaussian_fit_regularized, glm_tweedie_fit_regularized

    type, extends(glm_power_results) :: glm_power_regularized_results
        type(conditional_enet_result) :: regularization
        real(dp) :: pearson_scale=0.0_dp ! Available after refit or estimated-scale ridge
        logical :: has_pearson_scale=.false.
        logical :: estimates_penalty_scale=.false. ! Gaussian ridge using the upstream Pearson-scaled score
    end type glm_power_regularized_results
contains
    function glm_power_fit_regularized(y,x,family,var_power,alpha,l1_wt,alpha_vector, &
                                       scale,add_intercept,offset,exposure,start_params, &
                                       refit,max_iter,max_cd_iter,tol,link,freq_weights,var_weights,link_power,eql, &
                                       estimate_scale, &
                                       refit_scale,refit_scale_type,cov_type,hac_lags,groups, &
                                       use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Minimize weighted deviance/(2*n*scale) + elastic-net penalty, with scale fixed by default.
        !! n is the physical row count, as in upstream GLM.fit_regularized.
        !! Log Gamma/Tweedie and canonical Gamma/IG objectives are convex.
        !! Other links need not be convex; convergence certifies only local stationarity.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: family
        real(dp), intent(in), optional :: var_power ! Required for Tweedie, in [0,4]
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: scale ! Fixed dispersion, default 1
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        real(dp), intent(in), optional :: exposure(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_cd_iter
        real(dp), intent(in), optional :: tol
        character(len=*), intent(in), optional :: link ! Default log (legacy interface)
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),link_power
        logical, intent(in), optional :: eql,estimate_scale
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_regularized_results) :: res
        real(dp) :: disp
        type(regression_results) :: initial
        real(dp), allocatable :: design(:,:),extra(:),logy(:),eta(:),mu(:),score(:),info(:,:)
        real(dp), allocatable :: start(:),cols(:),logmu(:),fw(:),vw(:),iw(:),sqrtw(:),target(:)
        real(dp) :: p,phi,pen,ll,nan,power,shift,yscale,etas,ybar
        integer :: n,k,i,m,maxit,j
        logical :: ok

        res%message='Refit inference options require refit=.true. and valid scale/covariance arguments'
        if (.not.refit_options_valid(refit,refit_scale,refit_scale_type,cov_type,hac_lags, &
            groups,use_correction,groups2,kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)) return
        if (present(eql)) then
            res%eql=eql
            if (eql.and.family/='tweedie') then
                res%message='EQL is supported only for Tweedie'; return
            end if
        end if
        if (present(link_power)) then
            res%message='link_power requires Tweedie family and link="power"'
            if (family/='tweedie'.or..not.present(link)) return
            if (link/='power') return
        end if
        if (present(estimate_scale)) then
            if (estimate_scale.and.family/='gaussian') then
                res%message='Estimated penalty scale is supported only for Gaussian ridge'; return
            end if
        end if
        if (family=='gaussian') then
            if (present(var_power)) then
                if (.not.ieee_is_finite(var_power).or.var_power/=0.0_dp) then
                    res%message='Gaussian variance power must be zero'; return
                end if
            end if
            res=glm_gaussian_fit_regularized(y,x,alpha,l1_wt,alpha_vector,scale,add_intercept,offset, &
                exposure,start_params,refit,max_iter,max_cd_iter,tol,link,freq_weights,var_weights, &
                refit_scale=refit_scale,estimate_scale=estimate_scale,refit_scale_type=refit_scale_type, &
                cov_type=cov_type,hac_lags=hac_lags,groups=groups,use_correction=use_correction, &
                groups2=groups2,kernel=kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)
            return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%llf=nan
        res%aic=nan
        res%bic_llf=nan
        res%pearson_scale=nan
        res%df_resid=-1
        n=size(y)
        res%nobs=n
        res%nobs_effective=real(n,dp)
        res%family=family
        res%message='Expected finite y(n), x(n,k) with n>=2 and k>=1'
        if (n<2 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        select case(family)
        case('gamma')
            p=2.0_dp
        case('inverse_gaussian')
            p=3.0_dp
        case('tweedie')
            res%message='Tweedie requires variance power in [0,4]'
            if (.not.present(var_power)) return
            p=var_power
            if (.not.ieee_is_finite(p)) return
            if (p<0.0_dp .or. p>4.0_dp) return
            if (res%eql.and.(p<1.0_dp.or.p>2.0_dp)) then
                res%message='EQL requires Tweedie variance power in [1,2]'; return
            end if
        case default
            res%message='Supported families: gaussian, gamma, inverse_gaussian, tweedie'
            return
        end select
        if (present(var_power)) then
            res%message='Variance power does not match family'
            if (.not.ieee_is_finite(var_power)) return
            if (var_power/=p) return
        end if
        res%var_power=p
        if (present(link)) res%link=trim(link)
        ! Validate the original string before relying on the fixed-length result field.
        if (present(link)) then
            res%message='Unsupported link for regularized power-family GLM'
            if (len_trim(link)>len(res%link)) return
        end if
        res%message='Unsupported link for regularized power-family GLM'
        power=0.0_dp
        select case(res%link)
        case('log')
        case('identity')
            power=1.0_dp
        case('inverse','inverse_power')
            res%link='inverse'
            power=-1.0_dp
        case('inverse_squared')
            if (family/='inverse_gaussian'.and.family/='tweedie') return
            power=-2.0_dp
        case('sqrt')
            if (family/='tweedie') return
            power=0.5_dp
        case('power')
            if (family/='tweedie'.or..not.present(link_power)) return
            res%message='Tweedie power-link exponent must satisfy 0.01 <= abs(power) <= 4'
            power=link_power
            if (.not.ieee_is_finite(power)) return
            if (abs(power)<0.01_dp.or.abs(power)>4.0_dp) return
        case default
            res%message='Unsupported link for regularized power-family GLM'
            return
        end select
        res%link_power=power
        if (power/=0.0_dp.and.present(exposure)) then
            res%message='Exposure is supported only with log link'
            return
        end if
        res%message='Invalid response domain'
        if (any(y<0.0_dp)) return
        if ((family/='tweedie'.or.p>=2.0_dp).and.any(y<=0.0_dp)) return
        if (maxval(y)<=0.0_dp) return
        allocate(logy(n),extra(n),eta(n),mu(n))
        logy=0.0_dp
        do i=1,n
            if (y(i)>0.0_dp) logy(i)=log(y(i))
        end do
        ! Explicit numerical envelope, also avoiding overflow in the deviance terms.
        res%message='Positive responses must have absolute log magnitude <= 200'
        if (maxval(abs(logy))>200.0_dp) return
        phi=1.0_dp
        if (present(scale)) phi=scale
        res%message='Scale must be finite and in [exp(-20),exp(20)]'
        if (.not.ieee_is_finite(phi)) return
        if (phi<exp(-20.0_dp) .or. phi>exp(20.0_dp)) return
        res%scale=phi
        extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be a finite n-vector'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=offset
        end if
        if (present(exposure)) then
            res%message='Exposure must be a positive finite n-vector'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)) .or. any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        res%message='Invalid frequency or variance weights'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok, &
            allow_underdetermined=.true.)
        if (.not.ok) return
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        res%message='At least one positive response must have positive frequency'
        if (.not.any(y>0.0_dp.and.fw>0.0_dp)) return
        allocate(score(k),info(k,k),logmu(n),start(k))
        ! The zero start is valid for log links but generally invalid for power
        ! links. Fit a positive target on scaled columns, without requiring
        ! full rank. A constant column permits an additive feasibility shift.
        start=0.0_dp
        if (present(start_params)) then
            res%message='start_params must be a finite vector of fitted design length'
            if (size(start_params)/=k) return
            if (.not.all(ieee_is_finite(start_params))) return
            start=start_params
        else if (power/=0.0_dp) then
            yscale=maxval(y)
            res%message='Could not find feasible positive starting means; supply start_params'
            if (abs(log(yscale))>40.0_dp) return
            if (abs(power*log(yscale))>120.0_dp) return
            etas=yscale**power
            cols=maxval(abs(design),dim=1)
            where (cols==0.0_dp) cols=1.0_dp
            ! Weight the starting regression too. Normalize the weights to
            ! avoid unnecessary scale extremes in this feasibility heuristic.
            sqrtw=sqrt(iw/maxval(iw))
            ybar=sum((iw/maxval(iw))*(y/yscale))/sum(iw/maxval(iw))
            target=(0.5_dp*(y/yscale+ybar))**power-extra/etas
            initial=ols(sqrtw*target,design*spread(sqrtw,2,k)/spread(cols,1,n))
            if (allocated(initial%params)) start=(initial%params*etas)/cols
            eta=matmul(design,start)+extra
            call mean_log(eta,logmu,ok)
            if (.not.ok.and.all(ieee_is_finite(eta))) then
                do j=1,k
                    if (design(1,j)==0.0_dp) cycle
                    if (.not.all(design(:,j)==design(1,j))) cycle
                    shift=max(0.0_dp,0.1_dp*max(etas,maxval(abs(eta)))-minval(eta))
                    start(j)=start(j)+shift/design(1,j)
                    exit
                end do
                eta=matmul(design,start)+extra
                call mean_log(eta,logmu,ok)
            end if
            if (.not.ok) then
                ! Positive offsets alone may provide a feasible origin.
                start=0.0_dp
                call mean_log(extra,logmu,ok)
            end if
            if (.not.ok) return
        end if
        if (power/=0.0_dp) then
            call mean_log(matmul(design,start)+extra,logmu,ok)
            res%message='Starting predictor must imply positive finite means within numerical bounds'
            if (.not.ok) return
        end if
        ! Keep the same default penalty as the older elastic_net_fit interface.
        pen=0.05_dp
        if (present(alpha)) pen=alpha
        maxit=500
        if (present(max_iter)) maxit=max_iter
        if (present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            if (present(alpha)) return
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha_vector=alpha_vector, &
                l1_wt=l1_wt,start_params=start,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        else
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha=pen, &
                l1_wt=l1_wt,start_params=start,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        end if
        res%status=res%regularization%status
        res%message=res%regularization%message
        res%converged=res%regularization%converged
        res%iterations=res%regularization%iterations
        if (.not.allocated(res%regularization%params)) return
        res%params=res%regularization%params
        res%exog=design; res%offset=extra
        call evaluate(res%params,ll,score,info,ok)
        if (.not.ok) then
            res%status=3
            res%message='Final mean or deviance is invalid'
            res%converged=.false.
            return
        end if
        eta=matmul(design,res%params)+extra
        call mean_log(eta,logmu,ok)
        mu=exp(logmu)
        res%fittedvalues=mu
        res%resid_response=y-mu
        res%fitted_variance=phi*mu**p/vw
        res%deviance=-2.0_dp*phi*ll
        res%pearson_chi2=sum(iw*(y-mu)**2/mu**p)
        ! Recover the true fixed-scale log density from the saturated density.
        ! Tweedie uses the exact mixed mass/density normalization.
        select case(family)
        case('gamma')
            res%llf=ll
            do i=1,n
                if (fw(i)==0.0_dp) cycle
                res%llf=res%llf+fw(i)*(gamma_saturated_constant(vw(i)/phi)-logy(i))
            end do
        case('inverse_gaussian')
            res%llf=ll-0.5_dp*sum(fw*(log(2.0_dp*pi*phi)+3.0_dp*logy-log(vw)))
        case('tweedie')
            res%llf=tweedie_loglike(y,mu,p,phi,fw,vw,res%eql)
        end select
        if (res%regularization%refitted) then
            m=size(res%regularization%selected)
            res%df_resid=res%nobs_effective-real(m,dp)
            if (res%df_resid>0.0_dp) then
                res%pearson_scale=res%pearson_chi2/res%df_resid
                res%has_pearson_scale=.true.
            end if
            disp=phi
            if (present(refit_scale).or.present(refit_scale_type)) then
                call discrete_glm_scale(res%pearson_chi2,res%deviance,res%df_resid, &
                    refit_scale,refit_scale_type,disp,ok)
                if (.not.ok) then
                    res%status=4; res%converged=.false.; res%message='Invalid selected-model dispersion'; return
                end if
                res%scale=disp
                res%fitted_variance=disp*mu**p/vw
                select case(family)
                case('gamma')
                    res%llf=-res%deviance/(2.0_dp*disp)
                    do i=1,n
                        if (fw(i)==0.0_dp) cycle
                        res%llf=res%llf+fw(i)*(gamma_saturated_constant(vw(i)/disp)-logy(i))
                    end do
                case('inverse_gaussian')
                    res%llf=-res%deviance/(2.0_dp*disp)- &
                        0.5_dp*sum(fw*(log(2.0_dp*pi*disp)+3.0_dp*logy-log(vw)))
                case('tweedie')
                    res%llf=tweedie_loglike(y,mu,p,disp,fw,vw,res%eql)
                end select
            end if
            res%regularization%cov_params=res%regularization%cov_params*(disp/phi)
            call power_refit_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor)
            if (res%status/=0) return
            res%aic=-2.0_dp*res%llf+2.0_dp*real(m,dp)
            res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(m,dp)
            if (.not.all(ieee_is_finite(res%fitted_variance)).or.any(res%fitted_variance<=0.0_dp).or. &
                (family/='tweedie'.and..not.all(ieee_is_finite([res%llf,res%aic,res%bic_llf])))) then
                res%status=4; res%converged=.false.; res%message='Nonrepresentable refit dispersion diagnostics'
            end if
        end if
    contains
        subroutine mean_log(lin,logmean,ok)
            real(dp), intent(in) :: lin(:)
            real(dp), intent(out) :: logmean(:)
            logical, intent(out) :: ok
            ok=.false.
            if (.not.all(ieee_is_finite(lin))) return
            if (power==0.0_dp) then
                logmean=lin
            else
                if (any(lin<=0.0_dp)) return
                logmean=log(lin)/power
            end if
            ok=all(abs(logmean)<=40.0_dp)
        end subroutine mean_log

        subroutine evaluate(beta,ll,gradient,fisher,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: gradient(:)
            real(dp), intent(out) :: fisher(:,:)
            logical, intent(out) :: ok
            real(dp) :: lin(n),w(n),s(n),lm(n),jac(n),d,term,total
            integer :: i,j
            ok=.false.
            ll=0.0_dp
            gradient=0.0_dp
            fisher=0.0_dp
            lin=matmul(design,beta)+extra
            call mean_log(lin,lm,ok)
            if (.not.ok) return
            ok=.false.
            w=iw*exp((2.0_dp-p)*lm)/phi
            total=0.0_dp
            do i=1,n
                if (fw(i)==0.0_dp) then
                    s(i)=0.0_dp
                    cycle
                end if
                if (y(i)>0.0_dp) then
                    d=lm(i)-logy(i)
                    term=exp((2.0_dp-p)*logy(i))*half_deviance_ratio(d,p)
                    s(i)=w(i)*expm1_safe(-d)
                else
                    term=exp((2.0_dp-p)*lm(i))/(2.0_dp-p)
                    s(i)=-w(i)
                end if
                total=total+iw(i)*term
            end do
            ll=-total/phi
            if (power/=0.0_dp) then
                ! Chain rule from log(mean) to eta=g(mean). Fisher curvature
                ! stays positive; the shared solver backtracks on actual loss.
                jac=1.0_dp/(power*lin)
                s=s*jac
                w=w*jac*jac
            end if
            gradient=matmul(transpose(design),s)
            ! Positive Fisher curvature is used even when observed curvature is indefinite.
            do j=1,k
                fisher(:,j)=matmul(transpose(design),w*design(:,j))
            end do
            ok=ieee_is_finite(ll).and.all(ieee_is_finite(gradient)).and.all(ieee_is_finite(fisher))
        end subroutine evaluate
    end function glm_power_fit_regularized

    function glm_tweedie_fit_regularized(y,x,var_power,alpha,l1_wt,alpha_vector,scale, &
            add_intercept,offset,exposure,start_params,refit,max_iter,max_cd_iter,tol, &
            link,freq_weights,var_weights,link_power,eql, &
            refit_scale,refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Positive-mean Tweedie elastic net with fixed penalty scale and optional refit inference.
        real(dp), intent(in) :: y(:),x(:,:),var_power
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),scale
        real(dp), intent(in), optional :: offset(:),exposure(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),link_power
        logical, intent(in), optional :: add_intercept,refit
        integer, intent(in), optional :: max_iter,max_cd_iter
        character(len=*), intent(in), optional :: link
        logical, intent(in), optional :: eql
        real(dp), intent(in), optional :: refit_scale
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_regularized_results) :: res
        res=glm_power_fit_regularized(y,x,'tweedie',var_power,alpha,l1_wt,alpha_vector, &
            scale,add_intercept,offset,exposure,start_params,refit,max_iter,max_cd_iter,tol, &
            link,freq_weights,var_weights,link_power,eql,refit_scale=refit_scale, &
            refit_scale_type=refit_scale_type,cov_type=cov_type,hac_lags=hac_lags,groups=groups, &
            use_correction=use_correction,groups2=groups2,kernel=kernel,use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)
    end function glm_tweedie_fit_regularized

    function glm_gaussian_fit_regularized(y,x,alpha,l1_wt,alpha_vector,scale,add_intercept,offset, &
            exposure,start_params,refit,max_iter,max_cd_iter,tol,link,freq_weights,var_weights, &
            refit_scale,estimate_scale, &
            refit_scale_type,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor) result(res)
        !! Fixed-scale Gaussian elastic net by default. For ridge, estimate_scale=.true.
        !! solves the upstream Pearson-scaled score equation using its consistent objective:
        !! df/(2*n)*log(SSE/df) + sum(alpha*beta**2)/2. See continuation notes.
        !! Selected-model inference estimates Pearson scale unless refit_scale is specified.
        !! Inverse-link fitting remains on the sign branch of the initial linear predictors.
        real(dp), intent(in) :: y(:),x(:,:)
        real(dp), intent(in), optional :: alpha,l1_wt,alpha_vector(:),scale,offset(:),exposure(:),start_params(:),tol
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),refit_scale
        logical, intent(in), optional :: add_intercept,refit,estimate_scale
        integer, intent(in), optional :: max_iter,max_cd_iter
        character(len=*), intent(in), optional :: link
        character(len=*), intent(in), optional :: refit_scale_type,cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_regularized_results) :: res
        type(regression_results) :: initial
        real(dp), allocatable :: design(:,:),extra(:),fw(:),vw(:),iw(:),start(:),eta(:),mu(:),der(:), &
            score(:),info(:,:),target(:),cols(:),sqrtw(:)
        logical, allocatable :: positive(:)
        real(dp) :: nan,phi,pen,ll,avg,s,sgn,shift,phi_ll,disp,ridge_df,sse_floor
        real(dp), allocatable :: singular_values(:)
        integer :: n,k,i,j,m,maxit,rank,svd_status
        logical :: ok,check_branch,estimated_ridge

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%family='gaussian'; res%var_power=0.0_dp; res%link='identity'; res%nobs=size(y)
        res%llf=nan; res%aic=nan; res%bic_llf=nan; res%pearson_scale=nan; res%df_resid=-1.0_dp
        res%message='Refit inference options require refit=.true. and valid scale/covariance arguments'
        if (.not.refit_options_valid(refit,refit_scale,refit_scale_type,cov_type,hac_lags, &
            groups,use_correction,groups2,kernel,legacy_scale=.true., &
            use_t=use_t,df_correction=df_correction, &
            time=time,hac_correction=hac_correction,scaling_factor=scaling_factor)) return
        if (present(link)) then
            select case(trim(link))
            case('identity','ident'); res%link='identity'
            case('log'); res%link='log'
            case('inverse','inverse_power','inv'); res%link='inverse'
            case default
                res%message='Gaussian link must be identity, log or inverse'; return
            end select
        end if
        n=size(y)
        res%message='Expected finite y(n), x(n,k) with n>=2 and k>=1'
        if (n<2.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        res%message='Response or design exceeds numerical bounds'
        if (any(abs(y)>exp(80.0_dp)).or.any(abs(x)>exp(40.0_dp))) return
        estimated_ridge=.false.
        if (present(estimate_scale)) estimated_ridge=estimate_scale
        res%estimates_penalty_scale=estimated_ridge
        ridge_df=0.0_dp; sse_floor=0.0_dp
        if (estimated_ridge) then
            res%message='Estimated penalty scale requires l1_wt=0'
            if (.not.present(l1_wt)) return
            if (l1_wt/=0.0_dp) return
            res%message='Estimated penalty scale cannot be combined with scale or refit_scale'
            if (present(scale).or.present(refit_scale)) return
            if (present(refit)) then
                if (refit) then
                    res%message='Estimated-scale ridge does not support selected-model refitting'; return
                end if
            end if
        end if
        phi=1.0_dp
        if (present(scale)) phi=scale
        res%message='Scale must be finite and in [exp(-20),exp(20)]'
        if (.not.ieee_is_finite(phi)) return
        if (phi<exp(-20.0_dp).or.phi>exp(20.0_dp)) return
        if (present(refit_scale)) then
            res%message='refit_scale must be finite and strictly positive'
            if (.not.ieee_is_finite(refit_scale)) return
            if (refit_scale<=0.0_dp) return
        end if
        res%scale=phi
        allocate(extra(n),eta(n),mu(n),der(n),positive(n)); extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be a finite n-vector'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=offset
        end if
        if (present(exposure)) then
            res%message='Exposure requires the log link and a positive finite n-vector'
            if (res%link/='log'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2); res%inserted_intercept=k>size(x,2)
        res%message='Invalid frequency or variance weights'
        call prepare_power_weights(n,k,freq_weights,var_weights,fw,vw,iw,res%nobs_effective,ok, &
            allow_underdetermined=.true.)
        if (.not.ok) return
        if (present(freq_weights)) res%freq_weights=fw
        if (present(var_weights)) res%var_weights=vw
        if (estimated_ridge) then
            ! Upstream uses the numerical rank of the physical, unweighted design,
            ! including zero-frequency rows, rather than the active weighted rank.
            allocate(singular_values(min(n,k)))
            call svdvals(design,singular_values,svd_status)
            res%message='Gaussian ridge design rank estimation failed'
            if (svd_status/=linalg_status_success) return
            rank=count(singular_values>real(max(n,k),dp)*epsilon(1.0_dp)*singular_values(1))
            ridge_df=res%nobs_effective-real(rank,dp)
            res%message='Estimated-scale ridge requires positive effective residual df'
            if (ridge_df<=0.0_dp) return
            res%df_resid=ridge_df
            ! No finite estimated-scale likelihood at a perfect fit. A floor at
            ! roundoff level also avoids interpreting numerical interpolation as a fit.
            sse_floor=max(tiny(1.0_dp),epsilon(1.0_dp)**2*sum(iw*y**2))
        end if
        allocate(start(k),score(k),info(k,k)); start=0.0_dp
        check_branch=.false.
        if (present(start_params)) then
            res%message='start_params must be a finite vector of fitted design length'
            if (size(start_params)/=k) return
            if (.not.all(ieee_is_finite(start_params))) return
            start=start_params
        else if (res%link/='identity') then
            ! Weighted transformed-response start, including signed inverse means.
            s=max(1.0_dp,maxval(abs(y),mask=fw>0.0_dp))
            sqrtw=sqrt(iw/maxval(iw))
            avg=sum(sqrtw**2*(y/s))/sum(sqrtw**2)
            sgn=sign(1.0_dp,avg)
            if (res%link=='log') then
                target=log(max(0.5_dp*(y/s+max(avg,0.05_dp)),0.01_dp))+log(s)-extra
            else
                target=(sgn/s)/max(0.5_dp*(sgn*y/s+max(abs(avg),0.05_dp)),0.05_dp)-extra
            end if
            cols=maxval(abs(design),dim=1)
            where (cols==0.0_dp) cols=1.0_dp
            initial=ols(sqrtw*target,design*spread(sqrtw,2,k)/spread(cols,1,n))
            if (allocated(initial%params)) start=initial%params/cols
            eta=matmul(design,start)+extra
            if (res%link=='inverse'.and.any(sgn*eta<=0.0_dp)) then
                do j=1,k
                    if (design(1,j)==0.0_dp) cycle
                    if (.not.all(design(:,j)==design(1,j))) cycle
                    shift=max(0.0_dp,0.1_dp*max(1.0_dp/s,maxval(abs(eta)))-minval(sgn*eta))
                    start(j)=start(j)+sgn*shift/design(1,j)
                    exit
                end do
            end if
            call means(matmul(design,start)+extra,mu,der,ok)
            if (.not.ok) start=0.0_dp ! Offsets alone may give a feasible start.
        end if
        eta=matmul(design,start)+extra
        call means(eta,mu,der,ok)
        res%message='Invalid starting mean; supply feasible start_params'
        if (.not.ok) return
        positive=eta>0.0_dp; check_branch=res%link=='inverse'
        pen=0.05_dp
        if (present(alpha)) pen=alpha
        maxit=500
        if (present(max_iter)) maxit=max_iter
        if (present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            if (present(alpha)) return
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha_vector=alpha_vector,l1_wt=l1_wt, &
                start_params=start,refit=refit,max_iter=maxit,max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        else
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha=pen,l1_wt=l1_wt, &
                start_params=start,refit=refit,max_iter=maxit,max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        end if
        res%status=res%regularization%status; res%message=res%regularization%message
        res%iterations=res%regularization%iterations; res%converged=res%regularization%converged
        if (.not.allocated(res%regularization%params)) return
        res%params=res%regularization%params; res%exog=design; res%offset=extra
        call evaluate(res%params,ll,score,info,ok)
        if (.not.ok) then
            res%status=3; res%message='Invalid final Gaussian likelihood'; res%converged=.false.; return
        end if
        call means(matmul(design,res%params)+extra,mu,der,ok)
        res%fittedvalues=mu; res%resid_response=y-mu
        res%deviance=sum(iw*(y-mu)**2); res%pearson_chi2=res%deviance
        disp=phi
        if (estimated_ridge) then
            disp=res%deviance/ridge_df
            res%pearson_scale=disp; res%has_pearson_scale=.true.
        end if
        if (res%regularization%refitted) then
            m=size(res%regularization%selected)
            res%df_resid=res%nobs_effective-real(m,dp)
            if (res%df_resid>0.0_dp) then
                res%pearson_scale=res%deviance/res%df_resid
                res%has_pearson_scale=ieee_is_finite(res%pearson_scale)
            end if
            if (present(refit_scale_type)) then
                call discrete_glm_scale(res%deviance,res%deviance,res%df_resid, &
                    refit_scale,refit_scale_type,disp,ok)
                if (.not.ok) then
                    res%status=4; res%converged=.false.; res%message='Invalid selected-model dispersion'; return
                end if
            else if (present(refit_scale)) then
                disp=refit_scale
            else
                disp=res%pearson_scale
            end if
            if (.not.ieee_is_finite(disp).or.disp<=0.0_dp) then
                res%status=4; res%converged=.false.
                res%message='Refit scale undefined or zero; supply positive refit_scale'; return
            end if
            res%regularization%cov_params=res%regularization%cov_params*(disp/phi)
            call power_refit_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor)
            if (res%status/=0) return
        end if
        res%scale=disp; res%fitted_variance=disp/vw
        phi_ll=disp
        ! Match ordinary Gaussian GLM identity-link concentrated likelihood after refitting.
        if (res%regularization%refitted.and.res%link=='identity') phi_ll=res%deviance/res%nobs_effective
        if (phi_ll>0.0_dp) then
            res%llf=-0.5_dp*(res%deviance/phi_ll+sum(fw*(log(2.0_dp*pi)+log(phi_ll)-log(vw))))
            if (res%regularization%refitted) then
                res%aic=-2.0_dp*res%llf+2.0_dp*real(m,dp)
                res%bic_llf=-2.0_dp*res%llf+log(res%nobs_effective)*real(m,dp)
            end if
        end if
        if (.not.all(ieee_is_finite(res%fitted_variance))) then
            res%status=3; res%message='Nonrepresentable fitted variance'; return
        end if
    contains
        subroutine means(lin,mean,jac,ok)
            real(dp), intent(in) :: lin(:)
            real(dp), intent(out) :: mean(:),jac(:)
            logical, intent(out) :: ok
            ok=.false.
            if (.not.all(ieee_is_finite(lin))) return
            select case(res%link)
            case('identity')
                if (any(abs(lin)>exp(80.0_dp))) return
                mean=lin; jac=1.0_dp
            case('log')
                if (any(abs(lin)>40.0_dp)) return
                mean=exp(lin); jac=mean
            case('inverse')
                if (any(abs(lin)<exp(-40.0_dp)).or.any(abs(lin)>exp(40.0_dp))) return
                if (check_branch) then
                    if (any((lin>0.0_dp).neqv.positive)) return
                end if
                mean=1.0_dp/lin; jac=-mean**2
            end select
            ok=.true.
        end subroutine means
        subroutine evaluate(beta,ll,gradient,fisher,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll,gradient(:),fisher(:,:)
            logical, intent(out) :: ok
            real(dp) :: lin(n),mean(n),jac(n),w(n),s(n),ss,eval_scale
            integer :: j
            ll=0.0_dp; gradient=0.0_dp; fisher=0.0_dp
            lin=matmul(design,beta)+extra
            call means(lin,mean,jac,ok)
            if (.not.ok) return
            ! Drop constants from the Gaussian log density for optimization.
            ss=sum(iw*(y-mean)**2)
            eval_scale=phi
            if (estimated_ridge) then
                ok=.false.
                if (.not.ieee_is_finite(ss).or.ss<=sse_floor) return
                eval_scale=ss/ridge_df
                if (.not.ieee_is_finite(eval_scale).or.eval_scale<=tiny(1.0_dp)) return
                ! The derivative of the upstream reported likelihood is scaled by
                ! nobs_effective/df relative to its score. This working likelihood
                ! instead integrates the actual score. Fisher curvature is used
                ! only as a positive-semidefinite search metric.
                ll=-0.5_dp*ridge_df*log(eval_scale)
            else
                ll=-0.5_dp*ss/phi
            end if
            s=iw*(y-mean)*jac/eval_scale; w=iw*jac**2/eval_scale
            gradient=matmul(transpose(design),s)
            do j=1,k
                fisher(:,j)=matmul(transpose(design),w*design(:,j))
            end do
            ok=ieee_is_finite(ll).and.all(ieee_is_finite(gradient)).and.all(ieee_is_finite(fisher))
        end subroutine evaluate
    end function glm_gaussian_fit_regularized

    subroutine power_refit_covariance(res,cov_type,hac_lags,groups,use_correction,groups2,kernel,use_t,df_correction, &
            time,hac_correction,scaling_factor)
        type(glm_power_regularized_results), intent(inout) :: res
        character(len=*), intent(in), optional :: cov_type,kernel
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:)
        logical, intent(in), optional :: use_correction,use_t,df_correction
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: hac_correction
        real(dp), intent(in), optional :: scaling_factor
        type(glm_power_results) :: reduced
        integer, allocatable :: selected(:)
        integer :: m,k,i
        selected=res%regularization%selected
        m=size(selected); k=size(res%params)
        res%cov_params=res%regularization%cov_params
        reduced=res%glm_power_results
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
        reduced%params=res%params(selected); reduced%exog=res%exog(:,selected)
        reduced%cov_params=res%cov_params(selected,selected)
        reduced%bse=sqrt(max(0.0_dp,[(reduced%cov_params(i,i),i=1,m)]))
        reduced%zvalues=reduced%bse; reduced%pvalues=reduced%bse
        if (present(cov_type)) then
            if (trim(cov_type)/='nonrobust') then
                if (m==0.or.m>=res%nobs) then
                    res%status=4; res%converged=.false.
                    res%message='Robust refit requires 1 <= selected coefficients < physical rows'; return
                end if
                call power_robust_covariance(reduced,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
                    time,hac_correction,scaling_factor)
                if (reduced%status/=0) then
                    res%status=4; res%converged=.false.; res%message=reduced%message; return
                end if
            end if
        end if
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
        if (res%status/=0) res%converged=.false.
    end subroutine power_refit_covariance


    pure function gamma_saturated_constant(shape) result(v)
        !! shape*log(shape)-shape-log_gamma(shape) without large-term cancellation.
        real(dp), intent(in) :: shape
        real(dp) :: v, r
        if (shape>=100.0_dp) then
            r=1.0_dp/shape
            v=0.5_dp*(log(shape)-log(2.0_dp*pi))-r*(1.0_dp/12.0_dp &
                -r*r*(1.0_dp/360.0_dp-r*r*(1.0_dp/1260.0_dp-r*r/1680.0_dp)))
        else
            v=shape*log(shape)-shape-log_gamma(shape)
        end if
    end function gamma_saturated_constant

    pure function half_deviance_ratio(d,p) result(v)
        !! Half deviance divided by y**(2-p), d=log(mu/y), y>0.
        !! Series near d=0 removes cancellation of the two linear terms.
        real(dp), intent(in) :: d
        real(dp), intent(in) :: p
        real(dp) :: v,a,b,term
        integer :: j
        a=2.0_dp-p
        b=1.0_dp-p
        if (abs(d)<0.1_dp) then
            term=0.5_dp*d*d
            v=term
            do j=3,18
                term=term*d/real(j,dp)
                v=v+term*(a**(j-1)-b**(j-1))
            end do
        else if (a==0.0_dp) then
            v=d-expm1_safe(b*d)/b
        else if (b==0.0_dp) then
            v=expm1_safe(a*d)/a-d
        else
            v=expm1_safe(a*d)/a-expm1_safe(b*d)/b
        end if
        v=max(0.0_dp,v)
    end function half_deviance_ratio
end module statsmodels_glm_power_enet
