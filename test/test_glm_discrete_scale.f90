! SPDX-License-Identifier: MIT
program test_glm_discrete_scale
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_binomial, glm_poisson, glm_results, glm_negative_binomial, &
        glm_negative_binomial_log, glm_negative_binomial_results, glm_fit_constrained_general, &
        glm_general_constrained_results
    implicit none
    type :: snapshot
        integer :: status
        character(len=180) :: message
        real(dp), allocatable :: beta(:), cov(:,:), mu(:), variance(:), bse(:), z(:), pv(:)
        real(dp) :: stats(7)
    end type snapshot
    type(snapshot) :: fit, rob, alt, base
    type(glm_general_constrained_results) :: cf, cr
    type(glm_negative_binomial_results) :: legacy
    type(glm_results) :: bfit, pfit, punit
    type(glm_negative_binomial_results) :: nbunit, nbfit
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),nt(:),trials(:),mu(:),rmu(:),fixed,lp
    integer, allocatable :: idx(:),g1(:),g2(:)
    character(len=:), allocatable :: stype
    character(len=24) :: fam,link
    real(dp), parameter :: alpha=0.7_dp
    real(dp) :: p,start(3),beta(3),cov(3,3),hc(3,3),hac(3,3),cl(3,3),diag(7),q(1),r(1,3)
    real(dp) :: rb(3),rc(3,3),rhc(3,3),rd(7),maxerr,prevbeta(3),prevhc(3,3),prevrc(3,3),var_expected
    integer :: n,mode,scode,u,nc,ic,i,j,jj,checks,nrep,nbase,nlr,ngroup,nalias
    checks=0; maxerr=0.0_dp; nrep=0; nbase=0; nlr=0; ngroup=0; nalias=0
    r(1,:)=[0.0_dp,0.0_dp,1.0_dp]
    open(newunit=u,file='test/fixtures/glm_discrete_scale_reference.dat',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) fam,link,mode,scode,n,p
        if (link=='power') lp=p
        allocate(y(n),x(n,3),off(n),fw(n),vw(n),nt(n),mu(n),rmu(n),g1(n),g2(n))
        read(u,*) y; read(u,*) x; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt; read(u,*) start
        read(u,*) beta; read(u,*) cov; read(u,*) hc; read(u,*) hac; read(u,*) cl; read(u,*) mu; read(u,*) diag
        read(u,*) q; read(u,*) rb; read(u,*) rc; read(u,*) rhc; read(u,*) rmu; read(u,*) rd
        if (fam=='binomial'.and.mode/=0) trials=nt
        do i=1,n
            g1(i)=(i-1)/5; g2(i)=mod(i-1,7)
        end do
        select case(scode)
        case(1); stype='X2'
        case(2); stype='dev'
        case(3); fixed=0.37_dp
        case default; error stop 'invalid scale code'
        end select
        fit=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',fixed,stype)
        call good(fit,'ordinary')
        call check(fit%beta,beta,'params')
        call check(reshape(fit%cov,[9]),reshape(cov,[9]),'model covariance')
        call check(fit%mu,mu,'means')
        call check(fit%stats,diag,'diagnostics')
        call check(fit%bse,sqrt([(cov(j,j),j=1,3)]),'standard errors')
        call check(fit%z,beta/sqrt([(cov(j,j),j=1,3)]),'zvalues')
        call check(fit%pv,erfc(abs(fit%z)/sqrt(2.0_dp)),'pvalues')
        select case(fam)
        case('binomial')
            call check(fit%variance,diag(1)*mu*(1.0_dp-mu)/(vw*nt),'binomial variance')
        case('poisson')
            call check(fit%variance,diag(1)*mu/vw,'poisson variance')
        case('negative_binomial')
            call check(fit%variance,diag(1)*mu*(1.0_dp+alpha*mu),'NB variance')
        end select
        rob=ordinary(y,x,off,fw,vw,nt,start,'HC0',fixed,stype)
        call good(rob,'HC0')
        call check(reshape(rob%cov,[9]),reshape(hc,[9]),'HC0')
        call check(rob%stats,diag,'HC0 diagnostics')
        alt=ordinary(y,x,off,fw,vw,nt,start,'HAC',fixed,stype)
        call good(alt,'HAC')
        call check(reshape(alt%cov,[9]),reshape(hac,[9]),'uniform HAC')
        alt=ordinary(y,x,off,fw,vw,nt,start,'cluster',fixed,stype,g1,g2)
        call good(alt,'cluster')
        call check(reshape(alt%cov,[9]),reshape(cl,[9]),'two-way cluster')
        if (scode==1) then
            prevbeta=fit%beta; prevhc=rob%cov
        else
            call check(fit%beta,prevbeta,'scale-invariant coefficients')
            call check(reshape(rob%cov,[9]),reshape(prevhc,[9]),'scale-invariant sandwich')
        end if
        if (fam=='binomial'.and.allocated(trials).and.scode==1) then
            ! Grouped-binomial upstream Pearson scale omits trials.
            var_expected=sum(fw*vw*(y-fit%mu)**2/(fit%mu*(1.0_dp-fit%mu)))/fit%stats(2)
            call check([fit%stats(1)],[var_expected],'grouped Pearson scale')
            if (abs(fit%stats(1)-fit%stats(4)/fit%stats(2))<1.0e-5_dp) error stop 'missing grouped distinction'
            ngroup=ngroup+1
        end if
        cf=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,nb_alpha=alpha,link_power=lp,start_params=start, &
            fixed_scale=fixed,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
        if (cf%status/=0) then
            print *,ic,fam,link,' constrained ',cf%message
            error stop 'constrained fit'
        end if
        call check(cf%params,rb,'restricted params')
        call check(reshape(cf%cov_params,[9]),reshape(rc,[9]),'restricted covariance')
        call check(cf%fittedvalues,rmu,'restricted means')
        call check([cf%scale,cf%df_resid,cf%deviance,cf%pearson_chi2,cf%llf,cf%aic,cf%bic_llf],rd,'restricted stats')
        if (cf%constraint_rank/=1.or.cf%df_free/=2.or..not.cf%fixed_params(3)) error stop 'restriction structure'
        if (diag(5)>=rd(5)-1.0e-8_dp*(1+abs(rd(5)))) then
            if (.not.cf%lr_available.or..not.cf%lr_approximate.or.cf%lr_df/=1) error stop 'scaled LR metadata'
            call check([cf%unrestricted_llf,cf%lr_statistic],[diag(5),max(0.0_dp,2*(diag(5)-rd(5)))],'scaled LR')
            nlr=nlr+1
        else
            if (cf%lr_available) error stop 'negative likelihood difference'
        end if
        cr=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,nb_alpha=alpha,link_power=lp,start_params=start, &
            fixed_scale=fixed,scale_type=stype,cov_type='HC0',lr_test=.false.,tol=1.0e-12_dp,max_iter=500)
        if (cr%status/=0) then
            print *,ic,fam,link,' robust constrained ',cr%message
            error stop 'robust constrained fit'
        end if
        call check(reshape(cr%cov_params,[9]),reshape(rhc,[9]),'restricted HC0')
        if (scode==1) then
            prevrc=cr%cov_params
        else
            call check(reshape(cr%cov_params,[9]),reshape(prevrc,[9]),'restricted scale-invariant HC0')
        end if
        if (scode==3) then
            base=ordinary(y,x,off,fw,vw,nt,start,'nonrobust')
            call good(base,'default scale')
            call check([base%stats(1)],[1.0_dp],'default scale')
            call check(base%beta,fit%beta,'default coefficients')
            call check(reshape(fit%cov,[9]),0.37_dp*reshape(base%cov,[9]),'default covariance')
            if (fam=='binomial') then
                call check([base%stats(5)],[fit%stats(5)],'binomial scale-invariant likelihood')
            else
                call check([base%stats(5)],[0.37_dp*fit%stats(5)],'count scaled likelihood')
            end if
            nbase=nbase+1
        end if
        if (fam=='negative_binomial'.and.link=='log') then
            legacy=glm_negative_binomial_log(y,x,alpha=alpha,offset=off,freq_weights=fw,var_weights=vw, &
                fixed_scale=fixed,scale_type=stype,start_params=start,tol=1.0e-12_dp,max_iter=500)
            if (legacy%status/=0) error stop 'legacy NB API'
            call check(legacy%params,fit%beta,'legacy NB parameters')
            call check([legacy%scale,legacy%llf],[fit%stats(1),fit%stats(5)],'legacy NB scale and likelihood')
            nalias=nalias+1
        end if
        if (mode==2) then
            allocate(idx(sum(nint(fw))))
            jj=0
            do i=1,n
                do j=1,nint(fw(i))
                    jj=jj+1; idx(jj)=i
                end do
            end do
            alt=ordinary(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),nt(idx),start,'nonrobust',fixed,stype)
            call good(alt,'replicated')
            call check(alt%beta,fit%beta,'replicated params')
            call check(alt%stats,diag,'replicated diagnostics')
            call check(reshape(alt%cov,[9]),reshape(cov,[9]),'replicated covariance')
            alt=ordinary(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),nt(idx),start,'HC0',fixed,stype)
            call good(alt,'replicated HC0')
            call check(reshape(alt%cov,[9]),reshape(hc,[9]),'replicated HC0')
            deallocate(idx); nrep=nrep+1
        end if
        if (allocated(fixed)) deallocate(fixed)
        if (allocated(stype)) deallocate(stype)
        if (allocated(trials)) deallocate(trials)
        if (allocated(lp)) deallocate(lp)
        deallocate(y,x,off,fw,vw,nt,mu,rmu,g1,g2)
    end do
    close(u)
    n=24; mode=0; link='log'; p=1.0_dp
    allocate(y(n),x(n,3),off(n),fw(n),vw(n),nt(n))
    x(:,1)=1.0_dp; x(:,2)=[(real(i,dp)/n,i=1,n)]; x(:,3)=x(:,2)**2
    off=0.0_dp; fw=1.0_dp; vw=1.0_dp; nt=1.0_dp
    do i=1,3
        select case(i)
        case(1); fam='binomial'; link='logit'; y=0.4_dp+0.04_dp*sin(8*x(:,2)); start=[-0.4_dp,0.0_dp,0.0_dp]
        case(2); fam='poisson'; link='log'; y=2.0_dp+0.4_dp*sin(8*x(:,2)); start=[0.7_dp,0.0_dp,0.0_dp]
        case(3); fam='negative_binomial'; link='log'; y=2.0_dp+0.4_dp*sin(8*x(:,2)); start=[0.7_dp,0.0_dp,0.0_dp]
        end select
        alt=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',0.4_dp,'dev')
        if (alt%status==0) error stop 'conflicting scale'
        alt=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',-1.0_dp)
        if (alt%status==0) error stop 'negative scale'
        alt=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',0.0_dp)
        if (alt%status==0) error stop 'zero scale'
        alt=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',ieee_value(0.0_dp,ieee_quiet_nan))
        if (alt%status==0) error stop 'nonfinite scale'
        alt=ordinary(y,x,off,fw,vw,nt,start,'nonrobust',st='unknown')
        if (alt%status==0) error stop 'invalid scale type'
    end do
    ! Actual Bernoulli and count responses; omitted weights and log exposure.
    y=[(merge(1.0_dp,0.0_dp,mod(i,3)==0.or.mod(i,5)==0),i=1,n)]
    bfit=glm_binomial(y,x,scale_type='dev')
    if (bfit%status/=0) error stop 'Bernoulli deviance fit'
    call check([bfit%scale],[bfit%deviance/bfit%df_resid],'Bernoulli deviance scale')
    y=[(real(mod(i,5)+1,dp),i=1,n)]
    off=0.5_dp+x(:,2)
    punit=glm_poisson(y,x,exposure=off)
    pfit=glm_poisson(y,x,exposure=off,scale_type='x2')
    if (punit%status/=0.or.pfit%status/=0) error stop 'Poisson count exposure'
    call check([pfit%scale],[punit%pearson_chi2/punit%df_resid],'count Pearson scale')
    call check(pfit%params,punit%params,'count scale invariant exposure')
    call check(reshape(pfit%cov_params,[9]),pfit%scale*reshape(punit%cov_params,[9]),'count scaled covariance')
    nbunit=glm_negative_binomial(y,x,alpha=alpha,exposure=off)
    nbfit=glm_negative_binomial(y,x,alpha=alpha,exposure=off,scale_type='dev')
    if (nbunit%status/=0.or.nbfit%status/=0) error stop 'NB2 count exposure'
    call check([nbfit%scale],[nbunit%deviance/nbunit%df_resid],'NB count deviance scale')
    call check(nbfit%params,nbunit%params,'NB scale invariant exposure')
    call check(nbfit%zero_probability,nbunit%zero_probability,'unit-scale NB zero probability')
    call check(nbfit%resid_pearson,nbunit%resid_pearson,'NB unscaled Pearson residuals')
    call check(nbfit%resid_deviance,nbunit%resid_deviance,'NB unscaled deviance residuals')
    print *, 'PASS discrete scale:',nc,' ordinary and constrained datasets;',checks,' numerical checks'
    print *, 'replication/default/grouped X2/legacy/LR:',nrep,nbase,ngroup,nalias,nlr
    print *, 'maximum scaled error:',maxerr
contains
    function ordinary(y0,x0,o,f,v,nt0,b,ct,fs,st,gg1,gg2) result(s)
        real(dp), intent(in) :: y0(:),x0(:,:),o(:),f(:),v(:),nt0(:),b(:)
        character(len=*), intent(in) :: ct
        real(dp), intent(in), optional :: fs
        character(len=*), intent(in), optional :: st
        integer, intent(in), optional :: gg1(:),gg2(:)
        type(snapshot) :: s
        type(glm_results) :: a
        type(glm_negative_binomial_results) :: nb
        real(dp), allocatable :: counts(:,:)
        logical :: correction
        correction=ct=='HAC'
        select case(fam)
        case('binomial')
            if (any(nt0/=1.0_dp)) then
                allocate(counts(size(y0),2)); counts(:,1)=anint(y0*nt0); counts(:,2)=nt0-counts(:,1)
                a=glm_binomial(counts,x0,offset=o,freq_weights=f,var_weights=v,link=trim(link),start_params=b, &
                    fixed_scale=fs,scale_type=st,cov_type=ct,hac_lags=3,kernel='uniform', &
                    groups=gg1,groups2=gg2,use_correction=correction,tol=1.0e-12_dp,max_iter=500)
            else
                a=glm_binomial(y0,x0,offset=o,freq_weights=f,var_weights=v,link=trim(link),start_params=b, &
                    fixed_scale=fs,scale_type=st,cov_type=ct,hac_lags=3,kernel='uniform', &
                    groups=gg1,groups2=gg2,use_correction=correction,tol=1.0e-12_dp,max_iter=500)
            end if
        case('poisson')
            a=glm_poisson(y0,x0,offset=o,freq_weights=f,var_weights=v,link=trim(link),start_params=b, &
                fixed_scale=fs,scale_type=st,cov_type=ct,hac_lags=3,kernel='uniform', &
                groups=gg1,groups2=gg2,use_correction=correction,tol=1.0e-12_dp,max_iter=500)
        case('negative_binomial')
            nb=glm_negative_binomial(y0,x0,alpha=alpha,offset=o,freq_weights=f,var_weights=v, &
                link=trim(link),link_power=lp,start_params=b,fixed_scale=fs,scale_type=st,cov_type=ct, &
                hac_lags=3,kernel='uniform',groups=gg1,groups2=gg2,use_correction=correction,tol=1.0e-12_dp,max_iter=500)
            s%status=nb%status; s%message=nb%message
            if (nb%status/=0) return
            s%beta=nb%params; s%cov=nb%cov_params; s%mu=nb%fittedvalues; s%variance=nb%fitted_variance
            s%bse=nb%bse; s%z=nb%zvalues; s%pv=nb%pvalues
            s%stats=[nb%scale,nb%df_resid,nb%deviance,nb%pearson_chi2,nb%llf,nb%aic,nb%bic_llf]
            return
        end select
        s%status=a%status; s%message=a%message
        if (a%status/=0) return
        s%beta=a%params; s%cov=a%cov_params; s%mu=a%fittedvalues; s%variance=a%fitted_variance
        s%bse=a%bse; s%z=a%zvalues; s%pv=a%pvalues
        s%stats=[a%scale,a%df_resid,a%deviance,a%pearson_chi2,a%llf,a%aic,a%bic_llf]
    end function ordinary
    subroutine good(s,label)
        type(snapshot), intent(in) :: s
        character(len=*), intent(in) :: label
        if (s%status/=0) then
            print *,ic,trim(fam),' ',trim(link),' ',label,': ',s%message
            error stop 'fit failed'
        end if
    end subroutine good
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'nonfinite comparison'
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (e>2.0e-7_dp) then
            print *,ic,trim(fam),' ',trim(link),' ',label,e
            print *,a; print *,b
            error stop 'reference mismatch'
        end if
        checks=checks+size(a); maxerr=max(maxerr,e)
    end subroutine check
end program test_glm_discrete_scale
