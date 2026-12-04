! SPDX-License-Identifier: MIT
program test_glm_refit_t
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_regularized_results, glm_nb_regularized_results, glm_power_regularized_results, &
        glm_binomial_fit_regularized, glm_poisson_fit_regularized, glm_negative_binomial_fit_regularized, &
        glm_power_fit_regularized, glm_gaussian_fit_regularized, glm_tweedie_fit_regularized, &
        glm_prediction_results, glm_contrast_results, glm_wald_results, glm_wald_term_results
    implicit none
    type :: snapshot
        integer :: status=1, hac_lags=0, n_clusters=0
        logical :: converged=.false.,refitted=.false.,student=.false.
        character(len=180) :: message
        character(len=12) :: cov_type
        integer, allocatable :: selected(:)
        real(dp), allocatable :: params(:),penalized(:),cov(:,:),solver_cov(:,:),bse(:),z(:),pv(:),mu(:),var(:),ci(:,:)
        real(dp) :: diag(7),objective,kkt,df
        type(glm_contrast_results) :: contrast
        type(glm_wald_results) :: joint
        type(glm_wald_term_results) :: terms
        type(glm_prediction_results) :: pred(5)
    end type snapshot
    type(snapshot) :: fit,legacy
    type(glm_regularized_results) :: special,unadj,normal
    type(glm_power_regularized_results) :: powerfit
    real(dp), allocatable :: y(:),design(:,:),off(:),fw(:),vw(:),nt(:),mu(:),fixed,lp
    integer, allocatable :: g1(:),g2(:)
    character(len=:), allocatable :: scale_type
    character(len=24) :: fam,link
    character(len=12), parameter :: cov_names(6)=[character(len=12)::'nonrobust','HC0','HAC','HAC','cluster','cluster']
    real(dp), parameter :: pen(3)=[0.0_dp,0.001_dp,10000.0_dp],alpha=0.7_dp
    real(dp) :: p,start(3),beta(3),diag(7),covs(3,3,6),maxerr,expected,df,pv(3),ci(3,2),cvals(4),preds(4,5)
    real(dp) :: rvec(3),err
    integer :: mode,n,nc,nct,u,v,ic,i,j,c,d,checks,cj,ids(2),npred,ncontr
    checks=0; maxerr=0.0_dp; npred=0; ncontr=0
    open(newunit=u,file='test/fixtures/glm_refit_inference_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_refit_t_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) nct
    if (nc/=nct) error stop 'fixture count'
    do ic=1,nc
        read(u,*) fam,link,mode,n,p,expected
        if (link=='power') lp=expected
        allocate(y(n),design(n,3),off(n),fw(n),vw(n),nt(n),mu(n),g1(n),g2(n))
        read(u,*) y; read(u,*) design; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt
        read(u,*) start; read(u,*) beta; read(u,*) mu; read(u,*) diag
        do c=1,6
            read(u,*) covs(:,:,c)
        end do
        do i=1,n
            g1(i)=(i-1)/6; g2(i)=mod(i-1,7)
        end do
        select case(mode)
        case(0); fixed=0.37_dp
        case(1); scale_type='X2'
        case(2); scale_type='dev'
        end select
        legacy=run_fit(y,design,off,fw,vw,nt,start,pen,'nonrobust',fixed,scale_type)
        call good(legacy)
        if (legacy%student) error stop 'default is normal'
        do c=1,8
            read(v,*) df,cj,ids; read(v,*) pv; read(v,*) ci; read(v,*) cvals; read(v,*) preds
            rvec=0.0_dp
            if (cj>0) rvec(cj)=1.0_dp
            d=c
            if (c>6) d=c-2
            select case(d)
            case(1,2)
                fit=run_fit(y,design,off,fw,vw,nt,start,pen,trim(cov_names(d)),fixed,scale_type,student=.true.)
            case(3)
                fit=run_fit(y,design,off,fw,vw,nt,start,pen,'HAC',fixed,scale_type,lags=3, &
                    correction=.true.,student=.true.)
            case(4)
                fit=run_fit(y,design,off,fw,vw,nt,start,pen,'HAC',fixed,scale_type,lags=2, &
                    correction=.false.,kernel='uniform',student=.true.)
            case(5)
                fit=run_fit(y,design,off,fw,vw,nt,start,pen,'cluster',fixed,scale_type,groups=g1, &
                    student=.true.,dfcorrect=c<=6)
            case(6)
                fit=run_fit(y,design,off,fw,vw,nt,start,pen,'cluster',fixed,scale_type,groups=g1,groups2=g2, &
                    student=.true.,dfcorrect=c<=6)
            end select
            call good(fit)
            if (.not.fit%student) error stop 'missing Student-t'
            call check([fit%df],[df],'reference df')
            call check(fit%params,beta,'refit coefficients')
            call check(reshape(fit%cov,[9]),reshape(covs(:,:,d),[9]),'refit covariance')
            call check(fit%penalized,legacy%penalized,'penalized coefficients unchanged')
            call check([fit%objective,fit%kkt],[legacy%objective,legacy%kkt],'penalty objective unchanged')
            call check(fit%pv,pv,'coefficient pvalues')
            call check(reshape(fit%ci,[6]),reshape(ci,[6]),'coefficient intervals')
            if (.not.ieee_is_nan(fit%pv(3)).or..not.ieee_is_nan(fit%z(3))) error stop 'excluded inference'
            if (cj>0) then
                if (fit%contrast%status/=0.or..not.fit%contrast%defined(1)) error stop 'contrast status'
                if (fit%joint%status/=0.or.fit%joint%df_num/=1) error stop 'joint status'
                if (fit%contrast%distribution/='t'.or.fit%joint%distribution/='F') error stop 'contrast distribution'
                call check([fit%contrast%df_denom,fit%joint%df_denom],[df,df],'contrast df')
                call check([fit%contrast%statistic(1),fit%contrast%pvalue(1), &
                    fit%joint%statistic,fit%joint%pvalue],cvals,'contrast t and F')
                if (fit%terms%status/=0.or.size(fit%terms%rows)/=3) error stop 'term status'
                if (fit%terms%rows(cj)%test%status/=0) error stop 'term contrast status'
                call check([fit%terms%rows(cj)%test%df_denom],[df],'term df')
                ncontr=ncontr+1
            end if
            if (ids(2)>0) then
                do j=1,5
                    if (fit%pred(j)%status/=0) then
                        print *,ic,c,j,trim(fit%pred(j)%message)
                        error stop 'prediction status'
                    end if
                    if (fit%pred(j)%use_t.neqv.(j/=3)) error stop 'prediction distribution'
                    if (j==1) then
                        call check([fit%pred(j)%df_resid_inference],[diag(2)],'compatible prediction df')
                    else if (j/=3) then
                        call check([fit%pred(j)%df_resid_inference],[df],'consistent prediction df')
                    end if
                    call check([fit%pred(j)%predicted(1),fit%pred(j)%se(1), &
                        fit%pred(j)%delta_lower(1),fit%pred(j)%delta_upper(1)],preds(:,j),'prediction intervals')
                    npred=npred+1
                end do
            end if
        end do
        deallocate(y,design,off,fw,vw,nt,mu,g1,g2)
        if (allocated(fixed)) deallocate(fixed)
        if (allocated(scale_type)) deallocate(scale_type)
        if (allocated(lp)) deallocate(lp)
    end do
    close(u); close(v)
    call edge_cases()
    print '(a,i0,a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',8*nc,' refit configurations; ',npred, &
        ' prediction configurations; ',ncontr,' contrast configurations; ',checks,' checks; max scaled error ',maxerr
contains
    subroutine good(a)
        type(snapshot), intent(in) :: a
        if (a%status/=0.or..not.a%converged.or..not.a%refitted) then
            print *,ic,fam,link,c,a%status,trim(a%message)
            error stop 'fit failed'
        end if
        if (size(a%selected)/=2) error stop 'selected columns count'
        if (any(a%selected/=[1,2])) error stop 'selected columns'
    end subroutine
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        integer :: k
        real(dp) :: e
        do k=1,size(a)
            if (ieee_is_nan(b(k))) then
                if (.not.ieee_is_nan(a(k))) error stop 'expected NaN'
                cycle
            end if
            if (.not.ieee_is_finite(a(k))) error stop 'unexpected nonfinite result'
            e=abs(a(k)-b(k))/max(1.0_dp,abs(b(k)))
            checks=checks+1; maxerr=max(maxerr,e)
            if (e>2.0e-6_dp) then
                print *,ic,fam,link,c,label,e,a(k),b(k)
                error stop 'reference mismatch'
            end if
        end do
    end subroutine
    function run_fit(y,x,off,fw,vw,nt,start,pen,ct,fixed,stype,lags,groups,groups2,correction,kernel,student,dfcorrect) result(out)
        real(dp), intent(in) :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),start(:),pen(:)
        character(len=*), intent(in) :: ct
        real(dp), intent(in), optional :: fixed
        character(len=*), intent(in), optional :: stype,kernel
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correction,student,dfcorrect
        type(snapshot) :: out
        type(glm_regularized_results) :: fit
        type(glm_nb_regularized_results) :: nb
        type(glm_power_regularized_results) :: pw
        real(dp) :: grouped(size(y),2)
        select case(fam)
        case('binomial')
            if (any(nt/=1.0_dp)) then
                grouped(:,1)=anint(y*nt); grouped(:,2)=nt-grouped(:,1)
                fit=glm_binomial_fit_regularized(grouped,x,alpha_vector=pen,l1_wt=0.8_dp, &
                    start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                    tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            else
                fit=glm_binomial_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                    start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                    tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            end if
            out=pack_glm(fit)
        case('poisson')
            fit=glm_poisson_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            out=pack_glm(fit)
        case('negative_binomial')
            nb=glm_negative_binomial_fit_regularized(y,x,alpha=alpha,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            out=pack_nb(nb)
        case('tweedie')
            pw=glm_tweedie_fit_regularized(y,x,p,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            out=pack_power(pw)
        case('gaussian')
            pw=glm_gaussian_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
            out=pack_power(pw)
        case default
            pw=glm_power_fit_regularized(y,x,trim(fam),alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel, &
                    use_t=student,df_correction=dfcorrect)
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
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
        out%student=a%use_t; out%df=a%df_resid_inference
        if (a%use_t) then
            out%ci=a%conf_int()
            if (cj>0) then
                out%contrast=a%t_test(rvec,q=0.05_dp)
                out%joint=a%wald_test(reshape(rvec,[1,3]),[0.05_dp])
                out%terms=a%wald_test_terms([character(len=8)::'a','b','excluded'])
            end if
            if (ids(2)>0) then
                out%pred(1)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)))
                out%pred(2)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    statsmodels_compat=.false.)
                out%pred(3)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.)
                out%pred(4)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.,statsmodels_compat=.false.)
                out%pred(5)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    which='linear',statsmodels_compat=.false.)
            end if
        end if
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
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
        out%student=a%use_t; out%df=a%df_resid_inference
        if (a%use_t) then
            out%ci=a%conf_int()
            if (cj>0) then
                out%contrast=a%t_test(rvec,q=0.05_dp)
                out%joint=a%wald_test(reshape(rvec,[1,3]),[0.05_dp])
                out%terms=a%wald_test_terms([character(len=8)::'a','b','excluded'])
            end if
            if (ids(2)>0) then
                out%pred(1)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)))
                out%pred(2)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    statsmodels_compat=.false.)
                out%pred(3)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.)
                out%pred(4)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.,statsmodels_compat=.false.)
                out%pred(5)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    which='linear',statsmodels_compat=.false.)
            end if
        end if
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
        out%objective=a%regularization%objective; out%kkt=a%regularization%kkt_inf_norm
        out%student=a%use_t; out%df=a%df_resid_inference
        if (a%use_t) then
            out%ci=a%conf_int()
            if (cj>0) then
                out%contrast=a%t_test(rvec,q=0.05_dp)
                out%joint=a%wald_test(reshape(rvec,[1,3]),[0.05_dp])
                out%terms=a%wald_test_terms([character(len=8)::'a','b','excluded'])
            end if
            if (ids(2)>0) then
                out%pred(1)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)))
                out%pred(2)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    statsmodels_compat=.false.)
                out%pred(3)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.)
                out%pred(4)=a%get_prediction(design(ids,:),offset=off(ids),average=.true.,statsmodels_compat=.false.)
                out%pred(5)=a%get_prediction(design(ids(2):ids(2),:),offset=off(ids(2):ids(2)), &
                    which='linear',statsmodels_compat=.false.)
            end if
        end if
    end function pack_power
    subroutine edge_cases()
        real(dp) :: yy(12),xx(12,2),penalty(2)
        integer :: i,groups(12)
        do i=1,12
            yy(i)=real(mod(i,4),dp)
            xx(i,:)=[1.0_dp,real(i,dp)/12.0_dp]
            groups(i)=(i-1)/3
        end do
        penalty=[0.0_dp,0.001_dp]
        special=glm_poisson_fit_regularized(yy,xx,use_t=.true.)
        if (special%status==0) error stop 'Student-t without refit'
        special=glm_poisson_fit_regularized(yy,xx,refit=.false.,df_correction=.false.)
        if (special%status==0) error stop 'df correction without refit'
        powerfit=glm_gaussian_fit_regularized(yy,xx,estimate_scale=.true.,l1_wt=0.0_dp,use_t=.true.)
        if (powerfit%status==0) error stop 'estimated ridge inference without refit'
        special=glm_poisson_fit_regularized(yy,xx,alpha=1.0e4_dp,refit=.true.,use_t=.true.)
        if (special%status/=0.or.size(special%regularization%selected)/=0) error stop 'empty refit'
        if (.not.all(ieee_is_nan(special%pvalues))) error stop 'empty refit pvalues'
        call check([special%df_resid_inference],[12.0_dp],'empty model df')
        special=glm_poisson_fit_regularized(yy,xx,alpha_vector=penalty,refit=.true., &
            cov_type='cluster',groups=groups,use_t=.true.,use_correction=.false.)
        unadj=glm_poisson_fit_regularized(yy,xx,alpha_vector=penalty,refit=.true., &
            cov_type='cluster',groups=groups,use_t=.true.,use_correction=.false.,df_correction=.false.)
        normal=glm_poisson_fit_regularized(yy,xx,alpha_vector=penalty,refit=.true., &
            cov_type='cluster',groups=groups,use_t=.false.,use_correction=.false.)
        if (special%status/=0.or.unadj%status/=0.or.normal%status/=0) error stop 'cluster correction independence'
        call check([special%df_resid_inference,unadj%df_resid_inference,normal%df_resid_inference], &
            [3.0_dp,unadj%df_resid,3.0_dp],'independent df corrections')
        call check(reshape(special%cov_params,[4]),reshape(unadj%cov_params,[4]),'unchanged uncorrected covariance')
        call check(reshape(special%cov_params,[4]),reshape(normal%cov_params,[4]),'normal covariance unchanged')
        if (normal%use_t) error stop 'explicit normal inference'
        powerfit=glm_power_fit_regularized(yy,xx,'gaussian',alpha_vector=penalty,refit=.true.,use_t=.true.)
        if (powerfit%status/=0.or..not.powerfit%use_t) error stop 'Gaussian generic forwarding'
    end subroutine
end program test_glm_refit_t
