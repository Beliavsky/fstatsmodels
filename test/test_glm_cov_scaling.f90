! SPDX-License-Identifier: MIT
program test_glm_cov_scaling
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_results, glm_binomial, glm_poisson, glm_power_results, &
        glm_gamma, glm_inverse_gaussian, glm_gaussian, glm_tweedie, glm_negative_binomial_results, &
        glm_negative_binomial, glm_general_constrained_results, glm_fit_constrained_general
    implicit none
    type(glm_results) :: fit
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    type(glm_general_constrained_results) :: con
    real(dp), allocatable :: y(:),x(:,:),beta(:),off(:),fw(:),fw0(:),vw(:),nt(:),counts(:,:), &
        ref(:,:),refcov(:,:),r(:,:),q(:),lp_opt,nt_opt(:)
    integer, allocatable :: g(:),tm(:),g2(:),lag_opt
    logical, allocatable :: corr
    character(len=:), allocatable :: hc
    character(len=12) :: ct,kern
    character(len=24) :: fam,link,ff,ll
    real(dp) :: phi,vp,lp,a,df,dfref,discard(2),maxerr,sf
    integer :: u,v,nc,nconfig,ic,n,k,m,mode,i,j,checks,configs,conchecks,lags,ng
    real(dp), parameter :: factors(9)=[0.25_dp,1.0_dp,2.0_dp,3.5_dp,0.65_dp,1.7_dp,2.25_dp,0.4_dp,4.0_dp]
    character(len=12), parameter :: types(9)=[character(len=12):: &
        'HC0','HC1','HC2','HC3','HAC','cluster','cluster','hac-panel','hac-groupsum']
    logical :: uset,dfcorr
    checks=0; configs=0; conchecks=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_cov_scaling_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i,nconfig
    if(i/=nc.or.nconfig/=9) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),beta(k),off(n),fw(n),fw0(n),vw(n),nt(n),counts(n,2),ref(k,3),refcov(k,k))
        read(u,*) y; read(u,*) beta; read(u,*) off; read(u,*) fw0; read(u,*) vw; read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n+6
            read(u,*) discard
        end do
        counts(:,1)=anint(y*nt); counts(:,2)=nt-counts(:,1)
        do j=1,nconfig
            ct=types(j); sf=factors(j)
            uset=mod(j,2)==1.or.j>=6; dfcorr=j/=6
            fw=fw0; where(fw==0.0_dp) fw=0.4_dp
            ng=0; lags=0; kern='bartlett'
            select case(j)
            case(5)
                lag_opt=2; lags=2; kern='uniform'; corr=.true.
            case(6,7,8)
                g=[((i-1)/6+10,i=1,n)]; ng=(n+5)/6
                if(j==7) then
                    g2=[(mod(i-1,5),i=1,n)]; ng=min(ng,5); corr=.false.
                end if
                if(j==8) then
                    lags=2; lag_opt=2; hc='hac'
                end if
            case(9)
                tm=[(mod(i-1,6),i=1,n)]; ng=(n+5)/6; lags=2; lag_opt=2; hc='cluster'
            end select
        select case(fam)
        case('binomial')
            if(mode==0) then
                fit=glm_binomial(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            else
                fit=glm_binomial(counts,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            end if
        case('poisson')
            fit=glm_poisson(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
        case('negative_binomial')
            if(link=='power') then
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            else
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            end if
        case('gaussian')
            pf=glm_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
        case('gamma')
            pf=glm_gamma(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
        case('inverse_gaussian')
            pf=glm_inverse_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
        case('tweedie')
            if(link=='power') then
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            else
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct, &
                    use_t=uset,df_correction=dfcorr,use_correction=corr,hac_lags=lag_opt,groups=g,groups2=g2, &
                    time=tm,kernel=kern,hac_correction=hc,scaling_factor=sf)
            end if
        end select
            call readref(k)
            select case(fam)
            case('binomial','poisson')
                call verify(fit%status,fit%message,fit%params,fit%bse,fit%pvalues,fit%cov_params, &
                    fit%df_resid,fit%df_resid_inference,fit%use_t,fit%cov_type,fit%n_clusters,fit%hac_lags,k)
                if(fit%scaling_factor/=sf) error stop "scaling metadata"
            case('negative_binomial')
                call verify(nf%status,nf%message,nf%params,nf%bse,nf%pvalues,nf%cov_params, &
                    nf%df_resid,nf%df_resid_inference,nf%use_t,nf%cov_type,nf%n_clusters,nf%hac_lags,k)
                if(nf%scaling_factor/=sf) error stop "scaling metadata"
            case default
                call verify(pf%status,pf%message,pf%params,pf%bse,pf%pvalues,pf%cov_params, &
                    pf%df_resid,pf%df_resid_inference,pf%use_t,pf%cov_type,pf%n_clusters,pf%hac_lags,k)
                if(pf%scaling_factor/=sf) error stop "scaling metadata"
            end select
            configs=configs+1
            if(allocated(g)) deallocate(g)
            if(allocated(tm)) deallocate(tm)
            if(allocated(hc)) deallocate(hc)
            if(allocated(corr)) deallocate(corr)
            if(allocated(g2)) deallocate(g2)
            if(allocated(lag_opt)) deallocate(lag_opt)
        end do
        allocate(r(1,k),q(1)); r=0.0_dp; r(1,k)=1.0_dp; q=beta(k)
        if(link=='power') lp_opt=lp
        if(fam=='binomial'.and.mode/=0) nt_opt=nt
        fw=fw0; where(fw==0.0_dp) fw=0.4_dp
        uset=.true.; lags=2; ng=(n+5)/6
        do j=1,2
            ct='hac-panel'
            if(j==2) ct='hac-groupsum'
            sf=factors(j+7)
            if(j==1) g=[((i-1)/6+10,i=1,n)]
            if(j==2) tm=[(mod(i-1,6),i=1,n)]
            con=glm_fit_constrained_general(y,x,r,q,fam,link,offset=off,freq_weights=fw,var_weights=vw, &
                n_trials=nt_opt,variance_power=vp,link_power=lp_opt,nb_alpha=a,start_params=beta,fixed_scale=phi, &
                cov_type=ct,hac_lags=2,groups=g,time=tm,use_t=.true.,lr_test=.false.,scaling_factor=sf)
            if(con%status/=0) then
                print *,fam,link,j,con%message; error stop 'constrained fit'
            end if
            call readref(k-1)
            call verify(con%status,con%message,con%params(:k-1),con%bse(:k-1),con%pvalues(:k-1), &
                con%cov_params(:k-1,:k-1),con%df_resid,con%df_resid_inference, &
                con%use_t,con%cov_type,con%n_clusters,con%hac_lags,k-1)
            if(con%scaling_factor/=sf) error stop 'constrained scaling metadata'
            if(abs(con%params(k)-beta(k))>1.e-12_dp.or.any(con%cov_params(k,:)/=0.0_dp)) error stop 'fixed coefficient'
            conchecks=conchecks+1
            if(allocated(g)) deallocate(g)
            if(allocated(tm)) deallocate(tm)
        end do
        if(allocated(lp_opt)) deallocate(lp_opt)
        if(allocated(nt_opt)) deallocate(nt_opt)
        deallocate(y,x,beta,off,fw,fw0,vw,nt,counts,ref,refcov,r,q)
    end do
    close(u); close(v)
    call edge_cases()
    print *, 'PASS scaled GLM covariance datasets=',nc,' ordinary=',configs,' constrained=',conchecks
    print *, 'comparisons=',checks,' max scaled error=',maxerr
contains
    subroutine readref(kk)
        integer,intent(in)::kk
        integer :: ii
        read(v,*) df,dfref
        do ii=1,kk
            read(v,*) ref(ii,:)
        end do
        do ii=1,kk
            read(v,*) refcov(ii,:kk)
        end do
    end subroutine
    subroutine verify(st,msg,b,se,pv,cv,actualdf,actualref,actualt,covtype,actualng,actuallags,kk)
        integer,intent(in)::st,actualng,actuallags,kk
        character(len=*),intent(in)::msg,covtype
        real(dp),intent(in)::b(:),se(:),pv(:),cv(:,:),actualdf,actualref
        logical,intent(in)::actualt
        if(st/=0) then
            print *,fam,link,j,msg; error stop 'fit'
        end if
        if((actualt.neqv.uset).or.actualng/=ng.or.covtype/=ct.or.actuallags/=lags) error stop 'metadata'
        call check([actualdf,actualref],[df,dfref]); call check(b,ref(:kk,1))
        call check(se,ref(:kk,2)); call check(pv,ref(:kk,3))
        call check(reshape(cv,[kk*kk]),reshape(refcov(:kk,:kk),[kk*kk]))
        if(maxval(abs(cv-refcov(:kk,:kk)))>2.e-5_dp*max(1.e-12_dp,maxval(abs(refcov(:kk,:kk))))) &
            error stop 'relative covariance error'
    end subroutine
    subroutine check(got,want)
        real(dp),intent(in)::got(:),want(:)
        real(dp) :: err
        integer :: ii
        if(size(got)/=size(want)) error stop 'shape'
        do ii=1,size(got)
            if(ieee_is_nan(want(ii))) then
                if(.not.ieee_is_nan(got(ii))) error stop 'expected NaN'
            else
                if(.not.ieee_is_finite(got(ii))) error stop 'nonfinite'
                err=abs(got(ii)-want(ii))/(1.0_dp+abs(want(ii)))
                maxerr=max(maxerr,err)
                if(err>2.e-6_dp) then
                    print *,ic,fam,link,j,ii,got(ii),want(ii),err
                    error stop 'reference disagreement'
                end if
            end if
            checks=checks+1
        end do
    end subroutine
    subroutine edge_cases()
        type(glm_results) :: h,p
        real(dp) :: xx(12,1), yy(12)
        integer :: ii
        xx(:,1)=[(real(mod(ii,5),dp)/5.0_dp,ii=1,12)]
        yy=[(real(mod(3*ii,7)+1,dp),ii=1,12)]
        h=glm_poisson(yy,xx,add_intercept=.true.,cov_type='HC0',fixed_scale=0.7_dp)
        p=glm_poisson(yy,xx,add_intercept=.true.,cov_type='HC0',fixed_scale=0.7_dp,scaling_factor=4.0_dp)
        if(h%status/=0.or.p%status/=0) error stop 'edge fit'
        call check(reshape(p%cov_params,[4]),4.0_dp*reshape(h%cov_params,[4]))
        call check(p%bse,2.0_dp*h%bse)
        if(any(p%params/=h%params).or.p%scale/=h%scale.or.p%llf/=h%llf) error stop 'fit changed by scaling'
        p=glm_poisson(yy,xx,add_intercept=.true.,cov_type='HC0',scaling_factor=0.0_dp)
        if(p%status==0) error stop 'zero scaling accepted'
        p=glm_poisson(yy,xx,add_intercept=.true.,cov_type='HC0',scaling_factor=-1.0_dp)
        if(p%status==0) error stop 'negative scaling accepted'
        p=glm_poisson(yy,xx,add_intercept=.true.,scaling_factor=2.0_dp)
        if(p%status==0) error stop 'nonrobust scaling accepted'
    end subroutine
end program
