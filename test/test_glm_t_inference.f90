! SPDX-License-Identifier: MIT
program test_glm_t_inference
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_prediction_results, glm_prediction_from_params, &
        glm_results, glm_binomial, glm_poisson, glm_power_results, glm_gamma, glm_inverse_gaussian, &
        glm_gaussian, glm_tweedie, glm_negative_binomial_results, glm_negative_binomial, &
        glm_general_constrained_results, glm_fit_constrained_general, glm_constrained_prediction_results
    use scifort_student_t, only: t_isf, t_sf
    implicit none
    type(glm_prediction_results) :: pred,avg,consistent,standalone,meanpred,varpred
    type(glm_results) :: fit
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    type(glm_general_constrained_results) :: con
    type(glm_constrained_prediction_results) :: cp
    real(dp), allocatable :: y(:),x(:,:),beta(:),off(:),fw(:),fw0(:),vw(:),nt(:),counts(:,:), &
        b(:),se(:),z(:),pv(:),ci(:,:),cov(:,:),ref(:,:),r(:,:),q(:)
    integer, allocatable :: g(:),g2(:)
    real(dp), allocatable :: lp_opt
    real(dp) :: phi,vp,lp,a,df,dfref,actualdf,actualref,discard(2),pavg(6),pr(5,4),pm(5,7),vr(5,4),maxerr,crit
    integer :: u,v,nc,nconfig,ic,n,k,m,mode,i,j,checks,configs,conchecks,endpoints
    character(len=24) :: fam,link,ff,ll
    character(len=12) :: ct
    character(len=12), parameter :: covtypes(7)=[character(len=12)::'nonrobust','HC0','HAC', &
        'cluster','cluster','cluster','cluster']
    logical :: uset,dfcorr,corr,actualt
    checks=0; configs=0; conchecks=0; endpoints=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_t_inference_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i,nconfig
    if(i/=nc.or.nconfig/=7) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),beta(k),off(n),fw(n),fw0(n),vw(n),nt(n),counts(n,2),g(n),ref(k,6))
        read(u,*) y; read(u,*) beta; read(u,*) off; read(u,*) fw0; read(u,*) vw; read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n+6
            read(u,*) discard
        end do
        counts(:,1)=anint(y*nt); counts(:,2)=nt-counts(:,1)
        g=[(mod(i-1,7),i=1,n)]
        do j=1,nconfig
            ct=covtypes(j); uset=j/=7; dfcorr=j/=5; corr=j==3.or.j==4
            fw=fw0
            if(j/=1) where(fw==0.0_dp) fw=0.4_dp
            if(j==5.or.j==6) then
                allocate(g2(n)); g2=[(mod(i-1,14),i=1,n)]
            end if
        select case(fam)
        case('binomial')
            if(mode==0) then
                fit=glm_binomial(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            else
                fit=glm_binomial(counts,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            end if
        case('poisson')
            fit=glm_poisson(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
        case('negative_binomial')
            if(link=='power') then
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            else
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            end if
        case('gaussian')
            pf=glm_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
        case('gamma')
            pf=glm_gamma(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
        case('inverse_gaussian')
            pf=glm_inverse_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
        case('tweedie')
            if(link=='power') then
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            else
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=2,groups=g,groups2=g2)
            end if
        end select
            read(v,*) df,dfref
            do i=1,k
                read(v,*) ref(i,:)
            end do
            do i=1,5
                read(v,*) pr(i,:)
            end do
            do i=1,5
                read(v,*) pm(i,:)
            end do
            do i=1,5
                read(v,*) vr(i,:)
            end do
            read(v,*) pavg
            select case(fam)
            case('binomial','poisson')
                if(fit%status/=0) then
                    print *,fam,link,j,fit%message; error stop 'fit'
                end if
                b=fit%params; se=fit%bse; z=fit%zvalues; pv=fit%pvalues; ci=fit%conf_int(0.10_dp)
                cov=fit%cov_params; actualdf=fit%df_resid; actualref=fit%df_resid_inference; actualt=fit%use_t
                pred=fit%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='linear')
                meanpred=fit%get_prediction(x(:5,:),off(:5),alpha=0.10_dp)
                varpred=fit%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='var_unscaled')
                avg=fit%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.)
                consistent=fit%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.,statsmodels_compat=.false.)
            case('negative_binomial')
                if(nf%status/=0) then
                    print *,fam,link,j,nf%message; error stop 'nb fit'
                end if
                b=nf%params; se=nf%bse; z=nf%zvalues; pv=nf%pvalues; ci=nf%conf_int(0.10_dp)
                cov=nf%cov_params; actualdf=nf%df_resid; actualref=nf%df_resid_inference; actualt=nf%use_t
                pred=nf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='linear')
                meanpred=nf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp)
                varpred=nf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='var_unscaled')
                avg=nf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.)
                consistent=nf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.,statsmodels_compat=.false.)
            case default
                if(pf%status/=0) then
                    print *,fam,link,j,pf%message; error stop 'power fit'
                end if
                b=pf%params; se=pf%bse; z=pf%zvalues; pv=pf%pvalues; ci=pf%conf_int(0.10_dp)
                cov=pf%cov_params; actualdf=pf%df_resid; actualref=pf%df_resid_inference; actualt=pf%use_t
                pred=pf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='linear')
                meanpred=pf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp)
                varpred=pf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,which='var_unscaled')
                avg=pf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.)
                consistent=pf%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,average=.true.,statsmodels_compat=.false.)
            end select
            if(actualt.neqv.uset) error stop 'use_t'
            call check([actualdf,actualref],[df,dfref])
            call check(b,ref(:,1)); call check(se,ref(:,2)); call check(z,ref(:,3)); call check(pv,ref(:,4))
            call check(ci(:,1),ref(:,5)); call check(ci(:,2),ref(:,6))
            if(pred%status/=0.or.avg%status/=0.or.consistent%status/=0) error stop 'prediction'
            if((pred%use_t.neqv.uset).or.avg%use_t.or.(consistent%use_t.neqv.uset)) error stop 'prediction distribution'
            call check([pred%df_resid_inference,consistent%df_resid_inference],[df,dfref])
            call check(pred%predicted,pr(:,1)); call check(pred%se,pr(:,2))
            call check(pred%lower,pr(:,3)); call check(pred%upper,pr(:,4))
            if(meanpred%status/=0.or.varpred%status/=0.or.varpred%use_t) error stop 'mean or variance prediction'
            if(meanpred%use_t.neqv.uset) error stop 'mean prediction reference distribution'
            call check(meanpred%predicted,pm(:,1)); call check(meanpred%se,pm(:,2))
            call check(meanpred%delta_lower,pm(:,3)); call check(meanpred%delta_upper,pm(:,4))
            do i=1,5
                if(meanpred%endpoint_valid(i).neqv.(pm(i,7)>0.5_dp)) error stop 'endpoint validity'
                if(meanpred%endpoint_valid(i)) then
                    call check([meanpred%lower(i),meanpred%upper(i)],pm(i,5:6)); endpoints=endpoints+1
                else
                    if(.not.ieee_is_nan(meanpred%lower(i)).or..not.ieee_is_nan(meanpred%upper(i))) error stop 'endpoint'
                end if
            end do
            call check(varpred%predicted,vr(:,1)); call check(varpred%se,vr(:,2))
            call check(varpred%lower,vr(:,3)); call check(varpred%upper,vr(:,4))
            call check([avg%predicted(1),avg%se(1),avg%lower(1),avg%upper(1)],pavg(:4))
            call check([consistent%lower(1),consistent%upper(1)],pavg(5:6))
            standalone=glm_prediction_from_params(b,cov,x(:5,:),fam,link,off(:5),alpha=0.10_dp, &
                variance_power=vp,link_power=lp,nb_alpha=a,average=.true.,use_t=uset,df_resid_inference=dfref)
            if(standalone%status/=0) error stop 'standalone prediction'
            call check(standalone%lower,consistent%lower); call check(standalone%upper,consistent%upper)
            configs=configs+1
            if(allocated(g2)) deallocate(g2)
        end do
        ! Check constrained reference df and projected prediction inference on
        ! all unweighted family/link configurations (one fixed slope).
        if(mode==0) then
            allocate(r(1,k),q(1)); r=0.0_dp; r(1,k)=1.0_dp; q=beta(k)
            if(link=='power') lp_opt=lp
            con=glm_fit_constrained_general(y,x,r,q,fam,link,offset=off,variance_power=vp, &
                link_power=lp_opt,nb_alpha=a,start_params=beta,fixed_scale=phi,var_weights=vw,cov_type='cluster',groups=g, &
                use_t=.true.,use_correction=.false.,lr_test=.false.)
            if(con%status/=0) then
                print *,fam,link,con%message; error stop 'constrained fit'
            end if
            call check([con%df_resid,con%df_resid_inference],[real(n-k+1,dp),6.0_dp])
            call check(con%pvalues(:k-1),2.0_dp*t_sf(abs(con%zvalues(:k-1)),6.0_dp))
            ci=con%conf_int(0.10_dp); crit=t_isf(0.05_dp,6.0_dp)
            call check(ci(:,1),con%params-crit*con%bse); call check(ci(:,2),con%params+crit*con%bse)
            cp=con%get_prediction(x(:5,:),off(:5),alpha=0.10_dp,statsmodels_compat=.false.)
            if(cp%status/=0.or..not.cp%use_t) error stop 'constrained prediction'
            call check(cp%linear_upper,cp%linear+crit*cp%linear_se)
            cp=con%get_prediction(x(:5,:),off(:5),alpha=0.10_dp)
            if(cp%status/=0.or..not.cp%use_t) error stop 'constrained prediction compatibility'
            call check(cp%linear_upper,cp%linear+t_isf(0.05_dp,con%df_resid)*cp%linear_se)
            conchecks=conchecks+1; deallocate(r,q)
            if(allocated(lp_opt)) deallocate(lp_opt)
        end if
        deallocate(y,x,beta,off,fw,fw0,vw,nt,counts,g,ref)
    end do
    close(u); close(v)
    standalone=glm_prediction_from_params([1.0_dp],reshape([1.0_dp],[1,1]),reshape([1.0_dp],[1,1]), &
        'gaussian','identity',use_t=.true.,df_resid_inference=0.0_dp)
    if(standalone%status==0) error stop 'invalid df accepted'
    print *, 'PASS: datasets, ordinary configurations, constrained configurations, checks:',nc,configs,conchecks,checks
    print *, 'Valid endpoint intervals:',endpoints
    print *, 'Maximum scaled error:',maxerr
contains
    subroutine check(got,want)
        real(dp), intent(in) :: got(:),want(:)
        real(dp) :: e
        if(size(got)/=size(want)) error stop 'shape'
        if(.not.all(ieee_is_finite(got)).or..not.all(ieee_is_finite(want))) error stop 'nonfinite'
        e=maxval(abs(got-want)/(1.0_dp+abs(want)))
        checks=checks+size(got); maxerr=max(maxerr,e)
        if(e>5.0e-7_dp) then
            print *,fam,link,mode,j,e; print *,got; print *,want; error stop 'reference mismatch'
        end if
    end subroutine
end program
