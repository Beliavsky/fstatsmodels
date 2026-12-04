! SPDX-License-Identifier: MIT
program test_glm_refit_inference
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
        real(dp) :: diag(7),objective,kkt
    end type snapshot
    type(snapshot) :: fit,legacy,alt
    type(glm_regularized_results) :: special
    type(glm_power_regularized_results) :: powerfit
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),mu(:),fixed,lp
    integer, allocatable :: g1(:),g2(:),idx(:)
    character(len=:), allocatable :: scale_type
    character(len=24) :: fam,link
    character(len=12), parameter :: cov_names(6)=[character(len=12)::'nonrobust','HC0','HAC','HAC','cluster','cluster']
    real(dp), parameter :: pen(3)=[0.0_dp,0.001_dp,10000.0_dp],alpha=0.7_dp
    real(dp) :: p,start(3),beta(3),diag(7),covs(3,3,6),maxerr,expected,variance(1),tol
    integer :: n,nc,mode,u,ic,i,j,c,checks,replications,negdiag,aliases
    checks=0; maxerr=0.0_dp; replications=0; negdiag=0; aliases=0
    open(newunit=u,file='test/fixtures/glm_refit_inference_reference.dat',status='old',action='read')
    read(u,*) nc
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
            g1(i)=(i-1)/6; g2(i)=mod(i-1,7)
        end do
        select case(mode)
        case(0); fixed=0.37_dp
        case(1); scale_type='X2'
        case(2); scale_type='dev'
        end select
        legacy=run_fit(y,x,off,fw,vw,nt,start,pen,'nonrobust')
        call good(legacy,'legacy')
        do c=1,6
            select case(c)
            case(1,2)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,trim(cov_names(c)),fixed,scale_type)
            case(3)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'HAC',fixed,scale_type,lags=3,correction=.true.)
            case(4)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'HAC',fixed,scale_type,lags=2, &
                    correction=.false.,kernel='uniform')
            case(5)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'cluster',fixed,scale_type,groups=g1)
            case(6)
                fit=run_fit(y,x,off,fw,vw,nt,start,pen,'cluster',fixed,scale_type,groups=g1,groups2=g2)
            end select
            call good(fit,'refit')
            if (fit%cov_type/=cov_names(c)) error stop 'covariance label'
            if (c==3.and.fit%hac_lags/=3) error stop 'HAC lags'
            if (c==4.and.fit%hac_lags/=2) error stop 'HAC lags'
            if (c==5.and.fit%n_clusters/=12) error stop 'one-way group count'
            if (c==6.and.fit%n_clusters/=7) error stop 'two-way group count'
            call check(fit%params,beta,'refit params')
            call check(fit%mu,mu,'refit means')
            call check(fit%diag,diag,'refit diagnostics')
            call check(reshape(fit%cov,[9]),reshape(covs(:,:,c),[9]),'refit covariance')
            if (maxval(abs(fit%cov-covs(:,:,c)))>2.0e-6_dp*max(1.0e-8_dp,maxval(abs(covs(:,:,c))))) &
                error stop 'relative covariance accuracy'
            call check(reshape(fit%solver_cov,[9]),reshape(fit%cov,[9]),'nested covariance consistency')
            call check(fit%penalized,legacy%penalized,'penalty solution unchanged')
            call check([fit%objective,fit%kkt],[legacy%objective,legacy%kkt],'penalty diagnostics unchanged')
            if (any(fit%cov(3,:)/=0.0_dp).or.any(fit%cov(:,3)/=0.0_dp)) error stop 'excluded covariance'
            if (fit%bse(3)/=0.0_dp.or..not.ieee_is_nan(fit%z(3)).or..not.ieee_is_nan(fit%pv(3))) &
                error stop 'excluded inference'
            do j=1,2
                if (covs(j,j,c)<0.0_dp) then
                    if (.not.ieee_is_nan(fit%bse(j)).or..not.ieee_is_nan(fit%z(j)).or. &
                        .not.ieee_is_nan(fit%pv(j))) error stop 'undefined robust inference'
                    negdiag=negdiag+1
                else
                    expected=sqrt(covs(j,j,c))
                    call check([fit%bse(j)],[expected],'standard errors')
                    if (expected>0.0_dp) then
                        call check([fit%z(j)],[beta(j)/expected],'z statistic')
                        call check([fit%pv(j)],[erfc(abs(beta(j)/expected)/sqrt(2.0_dp))],'pvalue')
                    end if
                end if
            end do
            select case(fam)
            case('binomial')
                call check(fit%var,diag(1)*mu*(1.0_dp-mu)/(vw*nt),'binomial variance')
            case('poisson')
                call check(fit%var,diag(1)*mu/vw,'Poisson variance')
            case('negative_binomial')
                call check(fit%var,diag(1)*mu*(1.0_dp+alpha*mu),'NB2 variance')
            case('gaussian')
                call check(fit%var,diag(1)/vw,'Gaussian variance')
            case('gamma')
                call check(fit%var,diag(1)*mu**2/vw,'Gamma variance')
            case('inverse_gaussian')
                call check(fit%var,diag(1)*mu**3/vw,'IG variance')
            case('tweedie')
                call check(fit%var,diag(1)*mu**p/vw,'Tweedie variance')
            end select
            if (c==2) then
                alt=run_fit(y,x,off,fw,vw,nt,start,pen,'HC3',fixed,scale_type)
                call good(alt,'HC3 alias')
                call check(reshape(alt%cov,[9]),reshape(fit%cov,[9]),'HC3 equivalence')
                aliases=aliases+1
                if (mode==2) then
                    ! Replicate integer-frequency rows; rescale penalty by physical row count.
                    allocate(idx(sum(nint(fw))))
                    j=0
                    do i=1,n
                        idx(j+1:j+nint(fw(i)))=i; j=j+nint(fw(i))
                    end do
                    alt=run_fit(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),nt(idx),start, &
                        pen*real(n,dp)/real(size(idx),dp),'HC0',fixed,scale_type)
                    call good(alt,'replicated')
                    call check(alt%diag,fit%diag,'replicated diagnostics')
                    call check(alt%params,fit%params,'replicated coefficients')
                    call check(reshape(alt%cov,[9]),reshape(fit%cov,[9]),'replicated HC0')
                    replications=replications+1; deallocate(idx)
                end if
            end if
        end do
        deallocate(y,x,off,fw,vw,nt,mu,g1,g2)
        if (allocated(fixed)) deallocate(fixed)
        if (allocated(scale_type)) deallocate(scale_type)
        if (allocated(lp)) deallocate(lp)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',nc,' datasets; ',6*nc,' covariance cases; ', &
        aliases,' HC3 aliases; ',replications,' replications; ',checks,' checks; max scaled error ',maxerr
    print '(a,i0)', 'Negative covariance diagonal checks: ',negdiag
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
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) then
            print *,ic,fam,link,mode,c,label,a,b
            error stop 'nonfinite reference comparison'
        end if
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        checks=checks+size(a); maxerr=max(e,maxerr)
        if (e>2.0e-6_dp) then
            print *,ic,fam,link,mode,c,label,e
            print *,a; print *,b
            error stop 'reference mismatch'
        end if
    end subroutine check
    function run_fit(y,x,off,fw,vw,nt,start,pen,ct,fixed,stype,lags,groups,groups2,correction,kernel) result(out)
        real(dp), intent(in) :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),start(:),pen(:)
        character(len=*), intent(in) :: ct
        real(dp), intent(in), optional :: fixed
        character(len=*), intent(in), optional :: stype,kernel
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correction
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
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            else
                fit=glm_binomial_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                    start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                    tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                    groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            end if
            out=pack_glm(fit)
        case('poisson')
            fit=glm_poisson_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            out=pack_glm(fit)
        case('negative_binomial')
            nb=glm_negative_binomial_fit_regularized(y,x,alpha=alpha,alpha_vector=pen,l1_wt=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            out=pack_nb(nb)
        case('tweedie')
            pw=glm_tweedie_fit_regularized(y,x,p,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                link_power=lp,tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            out=pack_power(pw)
        case('gaussian')
            pw=glm_gaussian_fit_regularized(y,x,alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
            out=pack_power(pw)
        case default
            pw=glm_power_fit_regularized(y,x,trim(fam),alpha_vector=pen,l1_wt=0.8_dp,scale=0.8_dp, &
                start_params=start,refit=.true.,link=trim(link),offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-10_dp,refit_scale=fixed,refit_scale_type=stype,cov_type=ct,hac_lags=lags, &
                groups=groups,groups2=groups2,use_correction=correction,kernel=kernel)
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
    end function pack_power
    subroutine edge_cases()
        real(dp) :: yy(12),xx(12,1),gg(12),oo(12)
        integer :: i
        do i=1,12
            yy(i)=real(mod(i,4),dp); xx(i,1)=real(i,dp)/12.0_dp
        end do
        oo=0.0_dp
        special=glm_poisson_fit_regularized(yy,xx,alpha=1.0e4_dp,refit=.true.,refit_scale=0.4_dp)
        if (special%status/=0.or.size(special%regularization%selected)/=0) error stop 'empty model refit'
        call check([special%scale,special%df_resid],[0.4_dp,12.0_dp],'empty model scale and df')
        if (any(special%cov_params/=0.0_dp)) error stop 'empty model covariance'
        special=glm_poisson_fit_regularized(yy,xx,alpha=1.0e4_dp,refit=.true.,cov_type='HC0')
        if (special%status==0.or.special%converged) error stop 'empty robust model not rejected'
        special=glm_poisson_fit_regularized(yy,xx,cov_type='HC0')
        if (special%status==0) error stop 'covariance without refit not rejected'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,refit_scale=-1.0_dp)
        if (special%status==0) error stop 'negative scale not rejected'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,refit_scale=1.0_dp,refit_scale_type='dev')
        if (special%status==0) error stop 'conflicting scales not rejected'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,cov_type='cluster')
        if (special%status==0) error stop 'missing cluster groups not rejected'
        special=glm_poisson_fit_regularized(yy,xx,refit=.true.,cov_type='HAC',hac_lags=12)
        if (special%status==0) error stop 'invalid HAC lag not rejected'
        powerfit=glm_gaussian_fit_regularized(yy,xx,refit_scale_type='dev',estimate_scale=.true.,l1_wt=0.0_dp)
        if (powerfit%status==0) error stop 'estimated-scale ridge refit options not rejected'
        powerfit=glm_power_fit_regularized(yy,xx,'gaussian',add_intercept=.true.,refit=.true., &
            refit_scale=0.4_dp,cov_type='HC0')
        if (powerfit%status/=0.or.powerfit%cov_type/='HC0') error stop 'Gaussian generic wrapper'
        call check([powerfit%scale],[0.4_dp],'Gaussian generic scale')
    end subroutine edge_cases
end program test_glm_refit_inference
