! SPDX-License-Identifier: MIT
! GLM prediction inference (statsmodels 0.14.6 get_prediction).
module statsmodels_glm_prediction
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only: normal_isf
    use scifort_student_t, only: t_sf, t_isf
    use statsmodels_glm_influence, only: inverse_link
    implicit none
    private
    integer, parameter :: dp=real64
    public :: glm_prediction_results, glm_prediction_from_params, glm_prediction_from_fit, glm_prediction_mean

    public :: glm_set_inference, glm_coefficient_intervals, glm_inference_critical

    type :: glm_prediction_results
        integer :: status=1
        character(len=180) :: message='Not evaluated'
        character(len=16) :: which='mean'
        logical :: average=.false., use_t=.false.
        real(dp) :: df_resid_inference=-1.0_dp
        real(dp) :: alpha=0.05_dp
        real(dp), allocatable :: predicted(:), se(:), var_pred(:), jacobian(:,:)
        real(dp), allocatable :: lower(:), upper(:), delta_lower(:), delta_upper(:)
        logical, allocatable :: endpoint_valid(:)
    end type
contains
    subroutine glm_set_inference(status,message,df_resid,n_clusters,cov_type,statistic,pvalues, &
            use_t,df_resid_inference,requested_t,df_correction)
        !! Cluster reference df is independent of the sandwich scaling correction.
        integer, intent(inout) :: status
        character(len=*), intent(inout) :: message
        real(dp), intent(in) :: df_resid
        integer, intent(in) :: n_clusters
        character(len=*), intent(in) :: cov_type
        real(dp), allocatable, intent(in) :: statistic(:)
        real(dp), allocatable, intent(inout) :: pvalues(:)
        logical, intent(out) :: use_t
        real(dp), intent(out) :: df_resid_inference
        logical, intent(in), optional :: requested_t,df_correction
        logical :: adjust
        use_t=.false.; df_resid_inference=df_resid
        if (status/=0) return
        if (present(requested_t)) use_t=requested_t
        adjust=.true.
        if (present(df_correction)) adjust=df_correction
        if (adjust.and.(cov_type=='cluster'.or.cov_type=='hac-panel'.or.cov_type=='hac-groupsum')) &
            df_resid_inference=real(n_clusters-1,dp)
        if (.not.use_t) return
        if (.not.ieee_is_finite(df_resid_inference).or.df_resid_inference<=0.0_dp) then
            status=4; message='Student-t inference requires positive reference degrees of freedom'; return
        end if
        if (allocated(statistic).and.allocated(pvalues)) pvalues=2.0_dp*t_sf(abs(statistic),df_resid_inference)
    end subroutine

    pure function glm_inference_critical(alpha,use_t,df) result(crit)
        real(dp), intent(in) :: alpha,df
        logical, intent(in) :: use_t
        real(dp) :: crit
        crit=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(alpha)) return
        if (alpha<=0.0_dp.or.alpha>=1.0_dp.or.0.5_dp*alpha<=0.0_dp) return
        if (use_t) then
            if (.not.ieee_is_finite(df).or.df<=0.0_dp) return
            crit=t_isf(0.5_dp*alpha,df)
        else
            crit=normal_isf(0.5_dp*alpha)
        end if
    end function

    function glm_coefficient_intervals(params,bse,status,use_t,df,alpha) result(ci)
        real(dp), allocatable, intent(in) :: params(:),bse(:)
        integer, intent(in) :: status
        logical, intent(in) :: use_t
        real(dp), intent(in) :: df
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        real(dp) :: a,crit
        allocate(ci(0,2))
        if (status/=0.or..not.allocated(params).or..not.allocated(bse)) return
        if (size(params)/=size(bse)) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        crit=glm_inference_critical(a,use_t,df)
        if (.not.ieee_is_finite(crit)) return
        deallocate(ci); allocate(ci(size(params),2))
        ci(:,1)=params-crit*bse; ci(:,2)=params+crit*bse
    end function

    pure subroutine glm_prediction_mean(family,link,nb_alpha,link_power,eta,mu,der,ok)
        character(len=*), intent(in) :: family,link
        real(dp), intent(in) :: nb_alpha,link_power,eta
        real(dp), intent(out) :: mu,der
        logical, intent(out) :: ok
        real(dp) :: curv
        character(len=24) :: lk
        ok=.false.; mu=0.0_dp; der=0.0_dp
        if (.not.ieee_is_finite(eta)) return
        lk=link
        select case(lk)
        case('identity','ident'); lk='ident'
        case('inverse','inv'); lk='inv'
        case('inverse_squared','invsq'); lk='invsq'
        case('log','logit','probit','sqrt','cloglog','loglog','cauchit','logc','negative_binomial','power')
        case default; return
        end select
        if (family/='gaussian') then
            if (lk=='ident'.or.lk=='inv'.or.lk=='sqrt') then
                if (eta<=0.0_dp) return
            end if
        end if
        if (family=='binomial') then
            if (lk=='ident'.and.eta>=1.0_dp) return
            if (lk=='log'.and.eta>=0.0_dp) return
        end if
        if (lk=='cloglog'.and.eta>log(-log(epsilon(1.0_dp)))) return
        if (lk=='loglog'.and.-eta>log(-log(tiny(1.0_dp)))) return
        if (lk=='power'.and.link_power==0.0_dp) return
        if (lk=='negative_binomial'.and.nb_alpha<=0.0_dp) return
        call inverse_link(eta,lk,nb_alpha,link_power,mu,der,curv,ok)
        if (.not.ok) return
        if (family/='gaussian') ok=mu>0.0_dp
        if (family=='binomial'.or.lk=='cloglog') ok=ok.and.mu<1.0_dp
    end subroutine

    function glm_prediction_from_fit(params,cov_params,family,link,inserted_intercept,stored_x,stored_offset, &
            x,offset,exposure,alpha,which,average,agg_weights,variance_power,link_power,nb_alpha, &
            use_t,df_resid_inference,df_resid,statsmodels_compat) result(out)
        !! An explicit new design never inherits a training offset. Since fit results
        !! store the combined offset/log-exposure, supplying either replaces both.
        real(dp), intent(in) :: params(:),cov_params(:,:)
        character(len=*), intent(in) :: family,link
        logical, intent(in) :: inserted_intercept
        real(dp), intent(in), optional :: stored_x(:,:),stored_offset(:),x(:,:),offset(:),exposure(:),alpha,agg_weights(:)
        real(dp), intent(in), optional :: variance_power,link_power,nb_alpha
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,use_t,statsmodels_compat
        real(dp), intent(in), optional :: df_resid_inference,df_resid
        type(glm_prediction_results) :: out
        real(dp), allocatable :: design(:,:),fixed(:)
        integer :: n,k
        logical :: tref,compat,avg
        real(dp) :: df
        character(len=16) :: statistic
        out%message='Invalid prediction design, offset or exposure'
        k=size(params)
        if (present(x)) then
            n=size(x,1)
            if (size(x,2)==k) then
                design=x
            else if (inserted_intercept.and.size(x,2)==k-1) then
                allocate(design(n,k)); design(:,1)=1.0_dp; design(:,2:)=x
            else
                return
            end if
        else if (present(stored_x)) then
            design=stored_x
        else
            return
        end if
        n=size(design,1)
        allocate(fixed(n)); fixed=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        else if (.not.present(x).and..not.present(exposure).and.present(stored_offset)) then
            if (size(stored_offset)/=n) return
            fixed=stored_offset
        end if
        if (present(exposure)) then
            if (family=='binomial'.or.link/='log'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        tref=.false.; if (present(use_t)) tref=use_t
        df=-1.0_dp; if (present(df_resid_inference)) df=df_resid_inference
        compat=.true.; if (present(statsmodels_compat)) compat=statsmodels_compat
        avg=.false.; if (present(average)) avg=average
        statistic='mean'; if (present(which)) statistic=which
        if (compat) then
            ! Upstream 0.14.6 uses ordinary residual df for linear and
            ! monotonic predictions; generic delta predictions use normal.
            if (present(df_resid)) df=df_resid
            if (statistic=='var_unscaled'.or.(avg.and.statistic/='linear')) tref=.false.
        end if
        out=glm_prediction_from_params(params,cov_params,design,family,link,fixed,alpha,which,average,agg_weights, &
            variance_power,link_power,nb_alpha,tref,df)
    end function

    function glm_prediction_from_params(params,cov_params,x,family,link,offset,alpha,which,average,agg_weights, &
            variance_power,link_power,nb_alpha,use_t,df_resid_inference,linear_predictor) result(out)
        !! Analytic delta-method Jacobian; aggregation is mean(w_i*f_i),
        !! not sum(w_i*f_i)/sum(w_i), following upstream's generic API.
        !! Optional supplied predictor allows a restricted model to evaluate
        !! values at its original predictor but derivatives in free coordinates.
        real(dp), intent(in) :: params(:),cov_params(:,:),x(:,:)
        character(len=*), intent(in) :: family,link
        real(dp), intent(in), optional :: offset(:),alpha,agg_weights(:),variance_power,link_power,nb_alpha
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,use_t
        real(dp), intent(in), optional :: df_resid_inference,linear_predictor(:)
        type(glm_prediction_results) :: out
        real(dp), allocatable :: eta(:),value(:),jac(:,:),w(:),work(:)
        real(dp) :: a,p,lp,crit,mu,der,dv,v,roundoff,lo,hi,unused,linvar,linse,nan
        integer :: n,k,m,i
        logical :: ok,lok,hok
        out%message='Invalid prediction arguments'
        n=size(x,1); k=size(params)
        if(n<1.or.size(x,2)/=k.or.any(shape(cov_params)/=[k,k])) return
        if(.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(params)).or. &
            .not.all(ieee_is_finite(cov_params))) return
        if(present(alpha)) out%alpha=alpha
        if(.not.ieee_is_finite(out%alpha)) return
        if(out%alpha<=0.0_dp.or.out%alpha>=1.0_dp.or.0.5_dp*out%alpha<=0.0_dp) return
        if(present(which)) then
            select case(which)
            case('mean','linear','var_unscaled'); out%which=which
            case default; return
            end select
        end if
        if(present(average)) out%average=average
        allocate(w(n)); w=1.0_dp/real(n,dp)
        if(present(agg_weights)) then
            if(.not.out%average.or.size(agg_weights)/=n) return
            if(.not.all(ieee_is_finite(agg_weights))) return
            w=agg_weights/real(n,dp)
        end if
        if (present(use_t)) out%use_t=use_t
        if (present(df_resid_inference)) out%df_resid_inference=df_resid_inference
        crit=glm_inference_critical(out%alpha,out%use_t,out%df_resid_inference)
        if (.not.ieee_is_finite(crit)) then
            out%message='Invalid reference distribution or degrees of freedom'; return
        end if
        a=1.0_dp; lp=0.0_dp; p=0.0_dp
        if(present(nb_alpha)) a=nb_alpha
        if(present(link_power)) lp=link_power
        select case(family)
        case('gaussian'); p=0.0_dp
        case('poisson'); p=1.0_dp
        case('gamma'); p=2.0_dp
        case('inverse_gaussian'); p=3.0_dp
        case('tweedie')
            if(.not.present(variance_power)) return
            p=variance_power
        case('binomial')
        case('negative_binomial')
            if(a<=0.0_dp) return
        case default; return
        end select
        if(.not.all(ieee_is_finite([a,lp,p]))) return
        if(family=='tweedie'.and.(p<0.0_dp.or.p>4.0_dp)) return
        if (present(linear_predictor)) then
            if (size(linear_predictor)/=n.or.present(offset)) return
            eta=linear_predictor
        else
            eta=matmul(x,params)
            if(present(offset)) then
                if(size(offset)/=n) return
                if(.not.all(ieee_is_finite(offset))) return
                eta=eta+offset
            end if
        end if
        if(.not.all(ieee_is_finite(eta))) return
        allocate(value(n),jac(n,k))
        out%message='Invalid inverse-link predictor or variance'
        do i=1,n
            if(out%which=='linear') then
                value(i)=eta(i); jac(i,:)=x(i,:)
                cycle
            end if
            call glm_prediction_mean(family,link,a,lp,eta(i),mu,der,ok)
            if(.not.ok) return
            if(out%which=='mean') then
                value(i)=mu; jac(i,:)=der*x(i,:)
            else
                select case(family)
                case('gaussian'); v=1.0_dp; dv=0.0_dp
                case('binomial'); v=mu*(1.0_dp-mu); dv=1.0_dp-2.0_dp*mu
                case('negative_binomial'); v=mu*(1.0_dp+a*mu); dv=1.0_dp+2.0_dp*a*mu
                case default
                    if(p==0.0_dp) then
                        v=1.0_dp; dv=0.0_dp
                    else
                        v=mu**p; dv=p*mu**(p-1.0_dp)
                    end if
                end select
                value(i)=v; jac(i,:)=dv*der*x(i,:)
            end if
        end do
        if(.not.all(ieee_is_finite(value)).or..not.all(ieee_is_finite(jac))) return
        m=n
        if(out%average) m=1
        allocate(out%predicted(m),out%jacobian(m,k),out%var_pred(m),out%se(m), &
            out%lower(m),out%upper(m),out%delta_lower(m),out%delta_upper(m),out%endpoint_valid(m))
        if(out%average) then
            out%predicted(1)=dot_product(w,value); out%jacobian(1,:)=matmul(w,jac)
        else
            out%predicted=value; out%jacobian=jac
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%endpoint_valid=.false.; out%lower=nan; out%upper=nan
        out%status=2; out%message='Invalid prediction covariance'
        do i=1,m
            work=matmul(cov_params,out%jacobian(i,:))
            v=dot_product(out%jacobian(i,:),work)
            roundoff=128.0_dp*epsilon(1.0_dp)*sum(abs(out%jacobian(i,:)*work))
            if(.not.ieee_is_finite(v).or.v < -roundoff) return
            out%var_pred(i)=max(0.0_dp,v); out%se(i)=sqrt(out%var_pred(i))
            out%delta_lower(i)=out%predicted(i)-crit*out%se(i)
            out%delta_upper(i)=out%predicted(i)+crit*out%se(i)
            if(.not.all(ieee_is_finite([out%delta_lower(i),out%delta_upper(i)]))) return
            if(out%which/='mean'.or.out%average) then
                out%lower(i)=out%delta_lower(i); out%upper(i)=out%delta_upper(i)
            else
                work=matmul(cov_params,x(i,:)); linvar=dot_product(x(i,:),work)
                roundoff=128.0_dp*epsilon(1.0_dp)*sum(abs(x(i,:)*work))
                if(.not.ieee_is_finite(linvar).or.linvar < -roundoff) return
                linse=sqrt(max(0.0_dp,linvar))
                call glm_prediction_mean(family,link,a,lp,eta(i)-crit*linse,lo,unused,lok)
                call glm_prediction_mean(family,link,a,lp,eta(i)+crit*linse,hi,unused,hok)
                if(link=='inverse'.or.link=='inv') then
                    if(eta(i)-crit*linse<=0.0_dp.and.eta(i)+crit*linse>=0.0_dp) lok=.false.
                end if
                if(lok.and.hok) then
                    out%lower(i)=min(lo,hi); out%upper(i)=max(lo,hi); out%endpoint_valid(i)=.true.
                end if
            end if
        end do
        out%status=0; out%message='OK'
    end function
end module statsmodels_glm_prediction
