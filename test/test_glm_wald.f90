! SPDX-License-Identifier: MIT
program test_glm_wald
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_contrast_results, glm_wald_results, glm_t_test, glm_wald_test, &
        glm_results, glm_binomial, glm_poisson, glm_power_results, glm_gamma, glm_inverse_gaussian, &
        glm_gaussian, glm_tweedie, glm_negative_binomial_results, glm_negative_binomial, &
        glm_general_constrained_results, glm_fit_constrained_general
    implicit none
    type(glm_contrast_results) :: t1,t2,t3
    type(glm_wald_results) :: w1,w2,w3,w4,w5,w6
    type(glm_results) :: fit,invalid
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    type(glm_general_constrained_results) :: con
    real(dp), allocatable :: y(:),x(:,:),beta(:),off(:),fw(:),fw0(:),vw(:),nt(:),counts(:,:), &
        r(:,:),q(:),rr(:,:),qq(:),fix(:,:),target(:),lp_opt
    integer, allocatable :: g(:),g2(:)
    real(dp) :: phi,vp,lp,a,dfref,discard(2),maxerr,ref1(2,6),ref2(2,6),refw(2),reff(2)
    real(dp) :: cov(2,2),param(2),eye(2,2),dup(3,2),tar(3)
    integer :: u,v,nc,nconfig,ic,n,k,m,mode,i,j,checks,configs,conchecks
    character(len=24) :: fam,link,ff,ll
    character(len=12) :: ct
    character(len=12), parameter :: covtypes(7)=[character(len=12)::'nonrobust','HC0','HAC', &
        'cluster','cluster','cluster','cluster']
    logical :: uset,dfcorr,corr
    checks=0; configs=0; conchecks=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_wald_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i,nconfig
    if(i/=nc.or.nconfig/=7) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),beta(k),off(n),fw(n),fw0(n),vw(n),nt(n),counts(n,2),g(n),r(2,k),q(2),rr(3,k),qq(3))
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
            r=0.0_dp; r(1,2)=1.0_dp; r(1,3)=0.2_dp; r(2,1)=1.0_dp; r(2,2)=-0.3_dp
            q=matmul(r,beta)+[0.025_dp,-0.03_dp]
            call duplicate()
            select case(fam)
            case('binomial','poisson')
                if(fit%status/=0) error stop "fit failed"
                t1=fit%t_test(r,q,alpha=0.10_dp)
                t2=fit%t_test(r,q,use_t=.not.uset,alpha=0.10_dp)
                t3=fit%t_test(r(1,:),q(1),alpha=0.10_dp)
                w1=fit%wald_test(r,q)
                w2=fit%wald_test(r,q,use_f=.false.)
                w3=fit%f_test(r,q)
                w4=fit%wald_test(rr,qq,use_f=.false.)
                w5=fit%f_test(rr,qq)
                w6=fit%wald_test(rr*spread([1.0e150_dp,1.0e-150_dp,-2.0_dp],2,k), &
                    qq*[1.0e150_dp,1.0e-150_dp,-2.0_dp],use_f=.false.)
            case('negative_binomial')
                if(nf%status/=0) error stop "fit failed"
                t1=nf%t_test(r,q,alpha=0.10_dp)
                t2=nf%t_test(r,q,use_t=.not.uset,alpha=0.10_dp)
                t3=nf%t_test(r(1,:),q(1),alpha=0.10_dp)
                w1=nf%wald_test(r,q)
                w2=nf%wald_test(r,q,use_f=.false.)
                w3=nf%f_test(r,q)
                w4=nf%wald_test(rr,qq,use_f=.false.)
                w5=nf%f_test(rr,qq)
                w6=nf%wald_test(rr*spread([1.0e150_dp,1.0e-150_dp,-2.0_dp],2,k), &
                    qq*[1.0e150_dp,1.0e-150_dp,-2.0_dp],use_f=.false.)
            case default
                if(pf%status/=0) error stop "fit failed"
                t1=pf%t_test(r,q,alpha=0.10_dp)
                t2=pf%t_test(r,q,use_t=.not.uset,alpha=0.10_dp)
                t3=pf%t_test(r(1,:),q(1),alpha=0.10_dp)
                w1=pf%wald_test(r,q)
                w2=pf%wald_test(r,q,use_f=.false.)
                w3=pf%f_test(r,q)
                w4=pf%wald_test(rr,qq,use_f=.false.)
                w5=pf%f_test(rr,qq)
                w6=pf%wald_test(rr*spread([1.0e150_dp,1.0e-150_dp,-2.0_dp],2,k), &
                    qq*[1.0e150_dp,1.0e-150_dp,-2.0_dp],use_f=.false.)
            end select
            call compare_tests()
            configs=configs+1
            if(allocated(g2)) deallocate(g2)
        end do
        if(mode==0) then
            allocate(fix(1,k),target(1)); fix=0.0_dp; fix(1,k)=1.0_dp; target=beta(k)
            if(link=='power') lp_opt=lp
            con=glm_fit_constrained_general(y,x,fix,target,fam,link,offset=off,variance_power=vp, &
                link_power=lp_opt,nb_alpha=a,start_params=beta,fixed_scale=phi,freq_weights=fw,var_weights=vw, &
                cov_type='cluster',groups=g,use_t=.true.,use_correction=.false.,lr_test=.false.)
            r(1,k)=0.7_dp; r(2,k)=-0.4_dp
            q=matmul(r,beta)+[0.025_dp,-0.03_dp]
            uset=.true.
            call duplicate()
            if(con%status/=0) error stop "fit failed"
            t1=con%t_test(r,q,alpha=0.10_dp)
            t2=con%t_test(r,q,use_t=.not.uset,alpha=0.10_dp)
            t3=con%t_test(r(1,:),q(1),alpha=0.10_dp)
            w1=con%wald_test(r,q)
            w2=con%wald_test(r,q,use_f=.false.)
            w3=con%f_test(r,q)
            w4=con%wald_test(rr,qq,use_f=.false.)
            w5=con%f_test(rr,qq)
            w6=con%wald_test(rr*spread([1.0e150_dp,1.0e-150_dp,-2.0_dp],2,k), &
                qq*[1.0e150_dp,1.0e-150_dp,-2.0_dp],use_f=.false.)
            call compare_tests()
            rr(:2,:)=r; rr(3,:)=fix(1,:); qq(:2)=q; qq(3)=target(1)
            w4=con%wald_test(rr,qq,use_f=.false.)
            call check_joint(w4,refw,2,.false.)
            qq(3)=qq(3)+0.1_dp
            w4=con%wald_test(rr,qq,use_f=.false.)
            if(w4%status==0) error stop 'Inconsistent fixed target accepted'
            t3=con%t_test(fix(1,:),target(1))
            if(t3%status/=0.or.t3%defined(1).or.t3%sd(1)/=0.0_dp.or..not.ieee_is_nan(t3%pvalue(1))) &
                error stop 'Fixed contrast must have undefined statistic'
            conchecks=conchecks+1; deallocate(fix,target)
            allocate(fix(k,k),target(k)); fix=0.0_dp
            do i=1,k
                fix(i,i)=1.0_dp
            end do
            target=beta
            con=glm_fit_constrained_general(y,x,fix,target,fam,link,offset=off,variance_power=vp, &
                link_power=lp_opt,nb_alpha=a,start_params=beta,fixed_scale=phi,freq_weights=fw,var_weights=vw, &
                lr_test=.false.)
            if(con%status/=0) error stop 'fully fixed fit'
            t1=con%t_test(fix,target)
            if(t1%status/=0.or.any(t1%defined).or.any(t1%sd/=0.0_dp)) error stop 'fully fixed contrast'
            w1=con%wald_test(fix,target)
            if(w1%status==0) error stop 'fully fixed Wald statistic'
            deallocate(fix,target)
            if(allocated(lp_opt)) deallocate(lp_opt)
        end if
        deallocate(y,x,beta,off,fw,fw0,vw,nt,counts,g,r,q,rr,qq)
    end do
    close(u); close(v)
    eye=0.0_dp; eye(1,1)=1.0_dp; eye(2,2)=1.0_dp
    cov=eye; param=[2.0_dp,3.0_dp]
    t1=glm_t_test(param,cov,eye,use_t=.true.,df=7.5_dp)
    if(t1%status/=0.or.t1%df_denom/=7.5_dp) error stop 'fractional df'
    w1=glm_wald_test(param,cov,eye,use_f=.true.,df=7.5_dp)
    if(w1%status/=0.or.w1%df_denom/=7.5_dp) error stop 'fractional F df'
    call check([w1%statistic],[6.5_dp])
    dup(:2,:)=eye; dup(3,:)=[1.0_dp,1.0_dp]; tar=0.0_dp
    w2=glm_wald_test(param,cov,dup,tar)
    if(w2%status/=0.or.w2%df_num/=2) error stop 'rank'
    call check([w2%statistic],[13.0_dp])
    tar(3)=1.0_dp; w2=glm_wald_test(param,cov,dup,tar)
    if(w2%status==0) error stop 'inconsistent redundant targets'
    cov(1,2)=2.0_dp; cov(2,1)=2.0_dp
    w2=glm_wald_test(param,cov,eye)
    if(w2%status==0) error stop 'indefinite covariance accepted'
    cov=0.0_dp
    w2=glm_wald_test(param,cov,eye,param)
    if(w2%status==0) error stop 'all fixed hypothesis accepted'
    t1=glm_t_test(param,cov,eye,param)
    if(t1%status/=0.or.any(t1%defined).or.any(t1%sd/=0.0_dp)) error stop 'fixed contrasts'
    t1=invalid%t_test([1.0_dp])
    if(t1%status==0) error stop 'unfitted model'
    w2=glm_wald_test(param,eye,eye,use_f=.true.,df=0.0_dp)
    if(w2%status==0) error stop 'invalid df'
    t1=glm_t_test(param,eye,eye,use_t=.true.,df=0.0_dp)
    if(t1%status==0) error stop 'invalid df t'
    t1=glm_t_test(param,eye,eye,alpha=1.0_dp)
    if(t1%status==0) error stop 'invalid alpha'
    w2=glm_wald_test(param,eye,eye,q=[0.0_dp])
    if(w2%status==0) error stop 'invalid shape'
    print *, 'PASS: datasets, ordinary configurations, constrained configurations, checks:',nc,configs,conchecks,checks
    print *, 'Maximum scaled error:',maxerr
contains
    subroutine duplicate()
        rr(:2,:)=r; rr(3,:)=2.0_dp*r(1,:)-r(2,:)
        qq(:2)=q; qq(3)=2.0_dp*q(1)-q(2)
    end subroutine
    subroutine compare_tests()
        integer :: ii
        read(v,*) dfref
        do ii=1,2
            read(v,*) ref1(ii,:)
        end do
        do ii=1,2
            read(v,*) ref2(ii,:)
        end do
        read(v,*) refw; read(v,*) reff
        call check_t(t1,ref1,uset); call check_t(t2,ref2,.not.uset)
        call check_t(t3,ref1(:1,:),uset)
        if(uset) then
            call check_joint(w1,reff,2,.true.)
        else
            call check_joint(w1,refw,2,.false.)
        end if
        call check_joint(w2,refw,2,.false.)
        call check_joint(w3,reff,2,.true.)
        call check_joint(w4,refw,2,.false.)
        call check_joint(w5,reff,2,.true.)
        call check_joint(w6,refw,2,.false.)
    end subroutine
    subroutine check_t(t,ref,student)
        type(glm_contrast_results), intent(in) :: t
        real(dp), intent(in) :: ref(:,:)
        logical, intent(in) :: student
        if(t%status/=0) then
            print *,fam,link,mode,j,t%message; error stop 't test status'
        end if
        if(.not.all(t%defined)) error stop 'undefined contrast'
        if(student) then
            if(t%distribution/='t') error stop 't reference'
            call check([t%df_denom],[dfref])
        else
            if(t%distribution/='normal') error stop 'normal reference'
        end if
        call check(t%effect,ref(:,1)); call check(t%sd,ref(:,2)); call check(t%statistic,ref(:,3))
        call check(t%pvalue,ref(:,4)); call check(t%conf_int(:,1),ref(:,5)); call check(t%conf_int(:,2),ref(:,6))
    end subroutine
    subroutine check_joint(w,ref,rank,ftest)
        type(glm_wald_results), intent(in) :: w
        real(dp), intent(in) :: ref(:)
        integer, intent(in) :: rank
        logical, intent(in) :: ftest
        if(w%status/=0.or.w%df_num/=rank) then
            print *,fam,link,mode,j,w%message,w%df_num; error stop 'joint test status'
        end if
        if(ftest) then
            if(w%distribution/='F') error stop 'F reference'
            call check([w%df_denom],[dfref])
        else
            if(w%distribution/='chi2') error stop 'chi-square reference'
        end if
        call check([w%statistic,w%pvalue],ref)
    end subroutine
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
