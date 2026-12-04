! SPDX-License-Identifier: MIT
program test_glm_refit_panel
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_regularized_results, glm_nb_regularized_results, glm_power_regularized_results, &
        glm_binomial_fit_regularized, glm_poisson_fit_regularized, glm_negative_binomial_fit_regularized, &
        glm_power_fit_regularized, glm_gaussian_fit_regularized, glm_tweedie_fit_regularized
    implicit none
    type :: snapshot
        integer :: status=1, hac_lags=0, n_clusters=0
        logical :: converged=.false.,refitted=.false.
        character(len=180) :: message
        character(len=12) :: cov_type
        integer, allocatable :: selected(:)
        real(dp), allocatable :: params(:),penalized(:),cov(:,:),solver_cov(:,:),bse(:),z(:),pv(:),mu(:),var(:)
        real(dp) :: diag(7),objective,kkt,df,sf
    end type snapshot
    type(snapshot) :: fit,legacy
    type(glm_regularized_results) :: special
    type(glm_power_regularized_results) :: powerfit
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),mu(:),fixed,lp
    integer, allocatable :: g1(:),g2(:)
    character(len=:), allocatable :: scale_type
    character(len=24) :: fam,link
    character(len=12), parameter :: cov_names(6)=[character(len=12)::'nonrobust','HC0','HAC','HAC','cluster','cluster']
    real(dp), parameter :: pen(3)=[0.0_dp,0.001_dp,10000.0_dp],alpha=0.7_dp
    real(dp) :: p,start(3),beta(3),diag(7),covs(3,3,6),maxerr,expected,variance(1),tol
    integer :: n,nc,mode,u,v,ic,i,c,checks,ncr,nconfig,configs
    real(dp) :: dfref,small(2,2),ref(2,2),sf
    real(dp), parameter :: factors(4)=[0.7_dp,1.9_dp,2.5_dp,1.0_dp]
    checks=0; maxerr=0.0_dp; configs=0
    open(newunit=u,file='test/fixtures/glm_refit_inference_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_refit_panel_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) ncr,nconfig
    if(nc/=ncr.or.nconfig/=4) error stop 'reference count' 
    do ic=1,nc
        read(u,*) fam,link,mode,n,p,expected
        if (link=='power') lp=expected
        allocate(y(n),x(n,3),off(n),fw(n),vw(n),nt(n),mu(n),g1(n),g2(n))
        read(u,*) y; read(u,*) x; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt
        read(u,*) start; read(u,*) beta; read(u,*) mu; read(u,*) diag
        do c=1,6
            read(u,*) covs(:,:,c)
        end do
        do i=1,n
            g1(i)=(i-1)/6; g2(i)=mod(i-1,6)
        end do
        select case(mode)
        case(0); fixed=0.37_dp
        case(1); scale_type='X2'
        case(2); scale_type='dev'
        end select
        legacy=run_fit(y,x,off,fw,vw,nt,start,pen,'nonrobust')
        call good(legacy,'legacy')
        do c=1,4
            sf=factors(c)
            select case(c)
            case(1)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'hac-panel',fixed,scale_type,lags=2,groups=g1, &
                    hc='hac',sf=sf,dfcorr=.true.)
            case(2)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'hac-panel',fixed,scale_type,lags=2,groups=g1, &
                    kernel='uniform',hc='cluster',sf=sf,dfcorr=.false.)
            case(3)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'hac-groupsum',fixed,scale_type,lags=2,tm=g2, &
                    hc='cluster',sf=sf,dfcorr=.true.)
            case(4)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'hac-groupsum',fixed,scale_type,lags=2,tm=g2, &
                    kernel='uniform',correction=.false.,sf=sf,dfcorr=.false.)
            end select
            call good(fit,'panel refit')
            if(fit%hac_lags/=2.or.fit%n_clusters/=12.or.fit%sf/=sf) error stop 'panel metadata'
            read(v,*) dfref
            do i=1,2
                read(v,*) ref(i,:)
            end do
            do i=1,2
                read(v,*) small(i,:)
            end do
            call check(fit%params,beta,'refit params')
            call check(fit%mu,mu,'refit means')
            call check(fit%diag,diag,'refit diagnostics')
            call check(reshape(fit%cov(:2,:2),[4]),reshape(small,[4]),'refit covariance')
            call check(fit%bse(:2),ref(:,1),'refit standard errors')
            call check(fit%pv(:2),ref(:,2),'refit p values')
            call check([fit%df],[dfref],'reference degrees of freedom')
            call check(fit%penalized,legacy%penalized,'unchanged penalized fit')
            call check([fit%objective,fit%kkt],[legacy%objective,legacy%kkt],'unchanged penalty objective')
            if(any(fit%cov(3,:)/=0.0_dp).or.any(fit%cov(:,3)/=0.0_dp)) error stop 'excluded covariance'
            if(.not.ieee_is_nan(fit%pv(3))) error stop 'excluded coefficient pvalue'
            if(any(fit%cov/=fit%solver_cov)) error stop 'solver covariance consistency'
            configs=configs+1
        end do
        if(allocated(fixed)) deallocate(fixed)
        if(allocated(scale_type)) deallocate(scale_type)
        if(allocated(lp)) deallocate(lp)
        deallocate(y,x,off,fw,vw,nt,mu,g1,g2)
    end do
    close(u); close(v)
    call edge_cases()
    print *, 'PASS panel selected refits: datasets=',nc,' configurations=',configs, &
        ' checks=',checks,' max scaled error=',maxerr
contains
    subroutine good(a,label)
        type(snapshot), intent(in) :: a
        character(len=*), intent(in) :: label
        if (a%status/=0.or..not.a%converged.or..not.a%refitted) then
            print *,ic,trim(fam),' ',trim(link),mode,' ',label,' status=',a%status,' ',trim(a%message)
            error stop 'fit failed'
        end if
        if (size(a%selected)/=2) then
            print *,ic,fam,link,mode,label,a%selected,a%params,a%penalized
            error stop 'selected size'
        end if
        if (any(a%selected/=[1,2])) error stop 'selected columns'
    end subroutine good
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        integer :: ii
        e=0.0_dp
        do ii=1,size(b)
            if(ieee_is_nan(b(ii))) then
                if(.not.ieee_is_nan(a(ii))) error stop 'expected NaN'
            else
                if(.not.ieee_is_finite(a(ii)).or..not.ieee_is_finite(b(ii))) error stop 'unexpected nonfinite'
                e=max(e,abs(a(ii)-b(ii))/max(1.0_dp,abs(b(ii))))
            end if
        end do
        checks=checks+size(a); maxerr=max(e,maxerr)
        if (e>2.0e-6_dp) then
            print *,ic,fam,link,mode,c,label,e
            print *,a; print *,b
            error stop 'reference mismatch'
        end if
    end subroutine check
    function run_fit(y,x,off,fw,vw,nt,start,pen,ct,fixed,stype,lags,groups,groups2,correction,kernel,tm,hc,sf,dfcorr) result(out)
        real(dp), intent(in) :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),start(:),pen(:)
        character(len=*), intent(in) :: ct
        real(dp), intent(in), optional :: fixed,sf
        character(len=*), intent(in), optional :: stype,kernel,hc
        integer, intent(in), optional :: lags,groups(:),groups2(:),tm(:)
        logical, intent(in), optional :: correction,dfcorr
        type(snapshot) :: out
        type(glm_regularized_results) :: fit
        type(glm_nb_regularized_results) :: nb
        type(glm_power_regularized_results) :: pw
        real(dp) :: grouped(size(y),2)
        logical :: student
        student=present(dfcorr)
        select case(fam)
        case('binomial')
            if (any(nt/=1.0_dp)) then
                grouped(:,1)=anint(y*nt); grouped(:,2)=nt-grouped(:,1)
                fit=glm_binomial_fit_regularized(grouped,x,alpha_vector=pen,l1_wt=0.8_dp, &
                    start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                    tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            else
                fit=glm_binomial_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                    start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                    tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            end if
            out=pack_glm(fit)
        case('poisson')
            fit=glm_poisson_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            out=pack_glm(fit)
        case('negative_binomial')
            nb=glm_negative_binomial_fit_regularized(y,x,alpha=alpha,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            out=pack_nb(nb)
        case('tweedie')
            pw=glm_tweedie_fit_regularized(y,x,p,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            out=pack_power(pw)
        case('gaussian')
            pw=glm_gaussian_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            out=pack_power(pw)
        case default
            pw=glm_power_fit_regularized(y,x,trim(fam),alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    time=tm,hac_correction=hc,scaling_factor=sf,use_t=student,df_correction=dfcorr)
            out=pack_power(pw)
        end select
    end function run_fit
    function pack_glm(a) result(out)
        type(glm_regularized_results), intent(in) :: a
        type(snapshot) :: out
        out%status=a%status; out%converged=a%converged; out%refitted=a%regularization%refitted
        out%message=a%message; out%cov_type=a%cov_type; out%n_clusters=a%n_clusters; out%hac_lags=a%hac_lags
        if (a%status/=0) return
        out%selected=a%regularization%selected; out%params=a%params; out%penalized=a%regularization%penalized_params
        out%cov=a%cov_params; out%solver_cov=a%regularization%cov_params; out%bse=a%bse; out%z=a%zvalues
        out%pv=a%pvalues; out%mu=a%fittedvalues; out%var=a%fitted_variance
        out%diag=[a%scale,a%df_resid,a%deviance,a%pearson_chi2,a%llf,a%aic,a%bic_llf]
        out%df=a%df_resid_inference; out%sf=a%scaling_factor
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
    end function pack_glm
    function pack_nb(a) result(out)
        type(glm_nb_regularized_results), intent(in) :: a
        type(snapshot) :: out
        out%status=a%status; out%converged=a%converged; out%refitted=a%regularization%refitted
        out%message=a%message; out%cov_type=a%cov_type; out%n_clusters=a%n_clusters; out%hac_lags=a%hac_lags
        if (a%status/=0) return
        out%selected=a%regularization%selected; out%params=a%params; out%penalized=a%regularization%penalized_params
        out%cov=a%cov_params; out%solver_cov=a%regularization%cov_params; out%bse=a%bse; out%z=a%zvalues
        out%pv=a%pvalues; out%mu=a%fittedvalues; out%var=a%fitted_variance
        out%diag=[a%scale,a%df_resid,a%deviance,a%pearson_chi2,a%llf,a%aic,a%bic_llf]
        out%df=a%df_resid_inference; out%sf=a%scaling_factor
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
    end function pack_nb
    function pack_power(a) result(out)
        type(glm_power_regularized_results), intent(in) :: a
        type(snapshot) :: out
        out%status=a%status; out%converged=a%converged; out%refitted=a%regularization%refitted
        out%message=a%message; out%cov_type=a%cov_type; out%n_clusters=a%n_clusters; out%hac_lags=a%hac_lags
        if (a%status/=0) return
        out%selected=a%regularization%selected; out%params=a%params; out%penalized=a%regularization%penalized_params
        out%cov=a%cov_params; out%solver_cov=a%regularization%cov_params; out%bse=a%bse; out%z=a%zvalues
        out%pv=a%pvalues; out%mu=a%fittedvalues; out%var=a%fitted_variance
        out%diag=[a%scale,a%df_resid,a%deviance,a%pearson_chi2,a%llf,a%aic,a%bic_llf]
        out%df=a%df_resid_inference; out%sf=a%scaling_factor
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
    end function pack_power
    subroutine edge_cases()
        real(dp) :: yy(12),xx(12,1)
        integer :: gg(12),tt(12),i
        do i=1,12
            yy(i)=real(mod(i,4)+1,dp); xx(i,1)=real(i,dp)/12.0_dp
        end do
        gg=[((i-1)/4,i=1,12)]; tt=[(mod(i-1,4),i=1,12)]
        special=glm_poisson_fit_regularized(yy,xx,cov_type='hac-panel',groups=gg,hac_lags=1)
        if(special%status==0) error stop 'panel covariance without refit'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,cov_type='hac-groupsum',hac_lags=1)
        if(special%status==0) error stop 'missing time'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,cov_type='HC0',scaling_factor=-1.0_dp)
        if(special%status==0) error stop 'invalid scaling'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,scaling_factor=2.0_dp)
        if(special%status==0) error stop 'nonrobust scaling'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,add_intercept=.true.,cov_type='hac-panel', &
            groups=gg,hac_lags=1,scaling_factor=2.0_dp)
        if(special%status/=0) error stop 'panel refit edge case'
    end subroutine
end program test_glm_refit_panel
