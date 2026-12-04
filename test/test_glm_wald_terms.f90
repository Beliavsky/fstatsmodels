! SPDX-License-Identifier: MIT
program test_glm_wald_terms
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_wald_term_results, glm_wald_constraint, glm_wald_test_terms, &
        glm_results, glm_binomial, glm_poisson, glm_power_results, glm_gamma, glm_inverse_gaussian, &
        glm_gaussian, glm_tweedie, glm_negative_binomial_results, glm_negative_binomial, &
        glm_general_constrained_results, glm_fit_constrained_general
    implicit none
    type(glm_wald_term_results) :: terms, skipped, single, bad
    type(glm_wald_constraint) :: extra(1), malformed(1)
    type(glm_results) :: fit,invalid
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    type(glm_general_constrained_results) :: con
    real(dp), allocatable :: y(:),x(:,:),beta(:),off(:),fw(:),fw0(:),vw(:),nt(:),counts(:,:), &
        fix(:,:),target(:),lp_opt
    integer, allocatable :: g(:),g2(:)
    real(dp) :: phi,vp,lp,a,discard(2),maxerr,eye(3,3),param(3),zero_cov(0,0),zero_basis(3,0)
    integer :: u,v,nc,nconfig,ic,n,k,m,mode,i,j,checks,configs,conchecks
    character(len=24) :: fam,link,ff,ll
    character(len=12) :: ct
    character(len=12), parameter :: covtypes(7)=[character(len=12)::'nonrobust','HC0','HAC', &
        'cluster','cluster','cluster','cluster']
    character(len=12), parameter :: names(3)=[character(len=12)::'intercept','block','block']
    character(len=12), parameter :: cname(2)=[character(len=12)::'block','c']
    logical :: uset,dfcorr,corr
    extra(1)%name='sum'; allocate(extra(1)%r(1,3)); extra(1)%r(1,:)=[0.0_dp,1.0_dp,1.0_dp]
    checks=0; configs=0; conchecks=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_wald_terms_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i,nconfig
    if(i/=nc.or.nconfig/=7) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),beta(k),off(n),fw(n),fw0(n),vw(n),nt(n),counts(n,2),g(n))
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
            select case(fam)
            case('binomial','poisson')
                terms=fit%wald_test_terms(names,combine_terms=cname,extra_constraints=extra)
                skipped=fit%wald_test_terms(names,skip_single=.true.,combine_terms=cname,extra_constraints=extra)
                single=fit%wald_test_terms()
            case('negative_binomial')
                terms=nf%wald_test_terms(names,combine_terms=cname,extra_constraints=extra)
                skipped=nf%wald_test_terms(names,skip_single=.true.,combine_terms=cname,extra_constraints=extra)
                single=nf%wald_test_terms()
            case default
                terms=pf%wald_test_terms(names,combine_terms=cname,extra_constraints=extra)
                skipped=pf%wald_test_terms(names,skip_single=.true.,combine_terms=cname,extra_constraints=extra)
                single=pf%wald_test_terms()
            end select
            call compare(terms,[character(len=12)::'intercept','block','block','c','sum'])
            call compare(skipped,[character(len=12)::'block','block','c','sum'])
            call compare(single,[character(len=12)::'x1','x2','x3'])
            configs=configs+1
            if(allocated(g2)) deallocate(g2)
        end do
        if(mode==0) then
            allocate(fix(1,k),target(1)); fix=0.0_dp; fix(1,k)=1.0_dp; target=beta(k)
            if(link=='power') lp_opt=lp
            con=glm_fit_constrained_general(y,x,fix,target,fam,link,offset=off,variance_power=vp, &
                link_power=lp_opt,nb_alpha=a,start_params=beta,fixed_scale=phi,freq_weights=fw,var_weights=vw, &
                cov_type='cluster',groups=g,use_t=.true.,use_correction=.false.,lr_test=.false.)
            uset=.true.
            extra(1)%r(1,:)=[0.0_dp,1.0_dp,0.0_dp]
            ! Label the fixed coefficient separately. Compare stochastic rows in the
            ! same order as the equivalent two-column upstream model.
            terms=con%wald_test_terms([character(len=12)::'intercept','block','frozen'], &
                combine_terms=cname,extra_constraints=extra)
            if(terms%status/=0.or.size(terms%rows)/=6) error stop 'constrained table'
            if(terms%rows(3)%test%status==0.or..not.ieee_is_nan(terms%rows(3)%test%statistic)) &
                error stop 'fixed row must be undefined'
            terms%rows=terms%rows([1,2,4,5,6])
            call compare(terms,[character(len=12)::'intercept','block','block','c','sum'])
            skipped=con%wald_test_terms([character(len=12)::'intercept','block','frozen'], &
                skip_single=.true.,combine_terms=cname,extra_constraints=extra)
            call compare(skipped,[character(len=12)::'block','c','sum'])
            single=con%wald_test_terms()
            if(single%status/=0.or.size(single%rows)/=3.or.single%rows(3)%test%status==0) &
                error stop 'fixed single'
            single%rows=single%rows(:2)
            call compare(single,[character(len=12)::'x1','x2'])
            extra(1)%r(1,:)=[0.0_dp,1.0_dp,1.0_dp]
            conchecks=conchecks+1
            deallocate(fix,target)
            if(allocated(lp_opt)) deallocate(lp_opt)
        end if
        deallocate(y,x,beta,off,fw,fw0,vw,nt,counts,g)
    end do
    close(u); close(v)
    eye=0.0_dp
    do i=1,3
        eye(i,i)=1.0_dp
    end do
    param=[1.0_dp,2.0_dp,3.0_dp]
    terms=glm_wald_test_terms(param,eye,[character(len=8)::'group','other','group'], &
        skip_single=.true.,combine_terms=['group'])
    if(terms%status/=0.or.size(terms%rows)/=2) error stop 'noncontiguous term'
    if(abs(terms%rows(1)%test%statistic-10.0_dp)>1.0e-12_dp) error stop 'noncontiguous statistic'
    terms=glm_wald_test_terms(param,eye,skip_single=.true.)
    if(terms%status/=0.or.size(terms%rows)/=0) error stop 'empty table'
    bad=glm_wald_test_terms(param,eye,combine_terms=['missing'])
    if(bad%status==0) error stop 'unmatched pattern'
    bad=glm_wald_test_terms(param,eye,['x'])
    if(bad%status==0) error stop 'bad names'
    bad=glm_wald_test_terms(param,eye,[character(len=1)::'a',' ','c'])
    if(bad%status==0) error stop 'blank name'
    bad=invalid%wald_test_terms()
    if(bad%status==0) error stop 'unfitted'
    extra(1)%r=reshape([1.0_dp,2.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp],[2,3])
    extra(1)%q=[1.0_dp,2.0_dp]
    terms=glm_wald_test_terms(param,eye,skip_single=.true.,extra_constraints=extra,use_f=.true.,df=7.5_dp)
    if(terms%status/=0.or.size(terms%rows)/=1) error stop 'extra table'
    if(terms%rows(1)%test%status/=0.or.terms%rows(1)%test%df_num/=1.or. &
        terms%rows(1)%test%n_restrictions/=2.or.terms%rows(1)%test%df_denom/=7.5_dp) error stop 'extra rank or df'
    if(abs(terms%rows(1)%test%statistic)>1.0e-12_dp) error stop 'extra nonzero q'
    extra(1)%q=[1.0_dp,3.0_dp]
    terms=glm_wald_test_terms(param,eye,skip_single=.true.,extra_constraints=extra)
    if(terms%rows(1)%test%status==0.or..not.ieee_is_nan(terms%rows(1)%test%pvalue)) error stop 'inconsistent q'
    bad=glm_wald_test_terms(param,eye,extra_constraints=malformed)
    if(bad%status==0) error stop 'unallocated constraint'
    bad=glm_wald_test_terms(param,eye,use_f=.true.,df=0.0_dp)
    if(bad%status==0) error stop 'invalid reference df'
    terms=glm_wald_test_terms(param,zero_cov,basis=zero_basis)
    if(terms%status/=0.or.size(terms%rows)/=3) error stop 'fully fixed table'
    do i=1,3
        if(terms%rows(i)%test%status==0.or..not.ieee_is_nan(terms%rows(i)%test%pvalue)) &
            error stop 'fully fixed term inference'
    end do
    ! The optional F override supersedes the fit's stored reference distribution.
    fit%params=param; fit%cov_params=eye; fit%status=0; fit%use_t=.true.; fit%df_resid_inference=7.5_dp
    terms=fit%wald_test_terms(use_f=.false.)
    if(terms%status/=0.or.terms%distribution/='chi2'.or.terms%rows(1)%test%distribution/='chi2') &
        error stop 'override distribution'
    print *, 'PASS: datasets, ordinary configurations, constrained configurations, checks:' ,nc,configs,conchecks,checks
    print *, 'Maximum scaled error:',maxerr
contains
    subroutine compare(table,expected)
        type(glm_wald_term_results), intent(in) :: table
        character(*), intent(in) :: expected(:)
        integer :: nn,ii,rank
        real(dp) :: stat,pval,df,err
        read(v,*) nn
        if(table%status/=0) then
            print *,table%message; error stop 'table status'
        end if
        if(size(table%rows)/=nn.or.size(expected)/=nn) error stop 'row count'
        do ii=1,nn
            read(v,*) stat,pval,rank,df
            if(table%rows(ii)%name/=expected(ii)) error stop 'row name'
            associate(w=>table%rows(ii)%test)
                if(w%status/=0.or.w%df_num/=rank.or.w%n_restrictions/=rank) then
                    print *,fam,link,mode,j,ii,w%message; error stop 'row status or rank'
                end if
                if(uset.and.w%distribution/='F') error stop 'F'
                if(.not.uset.and.w%distribution/='chi2') error stop 'chi2'
                err=maxval(abs([w%statistic-stat,w%pvalue-pval,w%df_denom-df])/ &
                    (1.0_dp+abs([stat,pval,df])))
                if(.not.ieee_is_finite(err).or.err>2.0e-6_dp) then
                    print *,fam,link,mode,j,ii,err,w%statistic,stat; error stop 'numeric comparison'
                end if
                maxerr=max(maxerr,err); checks=checks+3
            end associate
        end do
    end subroutine
end program test_glm_wald_terms
