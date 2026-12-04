! SPDX-License-Identifier: MIT
program test_glm_fully_constrained
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results, &
        glm_score_test_from_eta, glm_score_test_result
    implicit none
    type(glm_general_constrained_results) :: fit,alt
    type(glm_score_test_result) :: score
    integer :: u,nc,ic,n,k,mode,avail,i,j,checks,nlr,nscores,nrep,ndel,neql,iextra,eql_flag
    integer, allocatable :: idx(:)
    character(len=24) :: fam,link
    character(len=:), allocatable :: scale_arg
    real(dp) :: vp,lp,alpha,maxerr,err,diag(11)
    real(dp), allocatable :: y(:),x(:,:),r(:,:),q(:),off(:),fw(:),vw(:),nt(:),beta(:),mu(:)
    real(dp), allocatable :: powerarg,phi,trials(:),rr(:,:),qq(:),ntrep(:)
    logical :: eql
    checks=0; maxerr=0.0_dp; nlr=0; nscores=0; nrep=0; ndel=0; neql=0; iextra=0
    open(newunit=u,file='test/fixtures/glm_fully_constrained_reference.dat',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,vp,lp,alpha,eql_flag,avail
        eql=eql_flag==1
        allocate(y(n),x(n,k),r(k,k),q(k),off(n),fw(n),vw(n),nt(n),beta(k),mu(n),rr(k+2,k),qq(k+2))
        read(u,*) y; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt; read(u,*) beta
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,k
            read(u,*) r(i,:)
        end do
        read(u,*) q; read(u,*) mu; read(u,*) diag
        if (link=='power') powerarg=lp
        if (fam=='binomial'.and.mode/=0) trials=nt
        if (mode==1) phi=0.15_dp
        if (mode==2) scale_arg='X2'
        if (mode==3) scale_arg='dev'
        fit=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,start_params=beta,fixed_scale=phi,scale_type=scale_arg,eql=eql, &
            tol=1.0e-10_dp,max_iter=500)
        call good(fit)
        if (fit%constraint_rank/=k.or.fit%df_free/=0.or.fit%iterations/=0) error stop 'rank/iteration count'
        if (size(fit%free_params)/=0.or.any(shape(fit%null_basis)/=[k,0])) error stop 'empty free design'
        if (.not.all(fit%fixed_params).or.any(fit%cov_params/=0.0_dp).or.any(fit%bse/=0.0_dp)) error stop 'fixed covariance'
        if (.not.all(ieee_is_nan(fit%zvalues)).or..not.all(ieee_is_nan(fit%pvalues))) error stop 'fixed Wald tests'
        call check(fit%params,beta,'parameters')
        call check(fit%particular_params,beta,'particular solution')
        call check(matmul(r,fit%params),q,'restrictions')
        call check(fit%linear_predictor,matmul(x,beta)+off,'predictor')
        call check(fit%fittedvalues,mu,'means')
        call check([fit%scale,fit%df_resid,fit%deviance,fit%pearson_chi2],diag(:4),'diagnostics')
        call check([fit%nobs_effective],diag(2:2),'effective observations')
        call check([fit%llf,fit%aic,fit%bic_llf],diag([5,6,6]),'likelihood and criteria')
        if (fit%lr_available.neqv.(avail==1)) then
            print *, ic,trim(fam),' ',trim(link),mode,fit%llf,fit%unrestricted_llf,fit%unrestricted_status,diag(5),diag(9)
            error stop 'LR availability'
        end if
        if (avail==1) then
            if (fit%lr_df/=k) error stop 'LR degrees of freedom'
            call check([fit%unrestricted_llf,fit%lr_statistic,fit%lr_pvalue],diag(9:11),'LR')
            nlr=nlr+1
        end if
        if (eql) neql=neql+1
        score=glm_score_test_from_eta(y,fit%linear_predictor,matmul(x,fit%null_basis),x,trim(fam),trim(link), &
            fit%scale,freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,observed=.false.)
        if (score%status/=0.or.score%df/=k) then
            print *, ic,trim(score%message)
            error stop 'score test'
        end if
        call check([score%statistic,score%pvalue],diag(7:8),'score test')
        nscores=nscores+1
        ! Dense redundant, rescaled restrictions; exercise omitted start and inserted intercept.
        rr(:k,:)=r; qq(:k)=q; rr(k+1,:)=-1.0e8_dp*r(1,:); qq(k+1)=-1.0e8_dp*q(1)
        rr(k+2,:)=0.0_dp; qq(k+2)=0.0_dp
        alt=glm_fit_constrained_general(y,x(:,2:),rr,qq,trim(fam),trim(link),add_intercept=.true.,offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,fixed_scale=phi,scale_type=scale_arg,eql=eql,lr_test=.false.)
        call good(alt)
        if (.not.alt%inserted_intercept.or.alt%lr_available.or.alt%iterations/=0) error stop 'redundant model metadata'
        call check(alt%params,beta,'redundant constraints')
        call check(alt%fittedvalues,mu,'automatic fixed predictor')
        if (link=='log'.and.fam/='binomial') then
            alt=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),exposure=exp(off), &
                freq_weights=fw,var_weights=vw,variance_power=vp,nb_alpha=alpha, &
                fixed_scale=phi,scale_type=scale_arg,eql=eql,lr_test=.false.)
            call good(alt); call check(alt%fittedvalues,mu,'exposure'); iextra=iextra+1
        end if
        if (mode==1.or.mode==3) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i; j=j+nint(fw(i))
            end do
            nrep=nrep+1
        else if (mode==2) then
            idx=pack([(i,i=1,n)],fw>0.0_dp)
            ndel=ndel+1
        end if
        if (allocated(idx)) then
            if (allocated(trials)) ntrep=nt(idx)
            if (mode==2) then
                alt=glm_fit_constrained_general(y(idx),x(idx,:),r,q,trim(fam),trim(link),offset=off(idx), &
                    freq_weights=fw(idx),var_weights=vw(idx),n_trials=ntrep,variance_power=vp,link_power=powerarg, &
                    nb_alpha=alpha,fixed_scale=phi,scale_type=scale_arg,eql=eql,lr_test=.false.)
            else
                alt=glm_fit_constrained_general(y(idx),x(idx,:),r,q,trim(fam),trim(link),offset=off(idx), &
                    var_weights=vw(idx),n_trials=ntrep,variance_power=vp,link_power=powerarg, &
                    nb_alpha=alpha,fixed_scale=phi,scale_type=scale_arg,eql=eql,lr_test=.false.)
            end if
            call good(alt)
            call check([alt%scale,alt%df_resid,alt%deviance,alt%pearson_chi2,alt%llf],diag(:5),'replication/deletion')
            deallocate(idx)
            if (allocated(ntrep)) deallocate(ntrep)
        end if
        deallocate(y,x,r,q,off,fw,vw,nt,beta,mu,rr,qq)
        if (allocated(trials)) deallocate(trials)
        if (allocated(powerarg)) deallocate(powerarg)
        if (allocated(phi)) deallocate(phi)
        if (allocated(scale_arg)) deallocate(scale_arg)
    end do
    close(u)
    call edges()
    print *, 'PASS fully constrained datasets=',nc,' score tests=',nscores,' LR tests=',nlr
    print *, 'Replications=',nrep,' zero-row deletion=',ndel,' exposure=',iextra,' EQL=',neql
    print *, 'Numerical comparisons=',checks,' maximum scaled error=',maxerr
contains
    subroutine good(f)
        type(glm_general_constrained_results), intent(in) :: f
        if (f%status/=0.or..not.f%converged) then
            print *, ic,trim(fam),' ',trim(link),mode,f%status,trim(f%message)
            error stop 'fully constrained fit failed'
        end if
    end subroutine
    subroutine check(a,b,tag)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: tag
        integer :: l
        if (size(a)/=size(b)) error stop 'shape mismatch'
        do l=1,size(a)
            if (ieee_is_nan(b(l))) then
                if (.not.ieee_is_nan(a(l))) error stop 'expected NaN'
                cycle
            end if
            err=abs(a(l)-b(l))/(1.0_dp+abs(b(l)))
            if (.not.ieee_is_finite(err).or.err>3.0e-6_dp) then
                print *, ic,trim(fam),' ',trim(link),mode,tag,l,a(l),b(l),err
                error stop 'comparison failed'
            end if
            maxerr=max(maxerr,err); checks=checks+1
        end do
    end subroutine
    subroutine edges()
        type(glm_general_constrained_results) :: a
        real(dp) :: xx(8,2),yy(8),rr0(2,2),q0(2),off0(8)
        integer :: l
        xx(:,1)=1.0_dp; xx(:,2)=[(real(l-4,dp),l=1,8)]
        rr0=0.0_dp; rr0(1,1)=1.0_dp; rr0(2,2)=1.0_dp
        q0=[0.2_dp,0.1_dp]; yy=0.0_dp
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'negative_binomial','log',lr_test=.false.)
        call good(a)
        if (any(a%fittedvalues<=0.0_dp)) error stop 'zero response fixed NB2'
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'poisson','log',lr_test=.false.)
        call good(a)
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'tweedie','log',variance_power=1.5_dp, &
            fixed_scale=0.5_dp,lr_test=.false.)
        call good(a)
        call check([a%llf],[-4.0_dp*sum(sqrt(exp(matmul(xx,q0))))],'Tweedie all-zero mass')
        a=glm_fit_constrained_general(yy,xx,rr0,[1.0_dp,0.1_dp],'tweedie','identity',variance_power=1.5_dp, &
            fixed_scale=0.5_dp,lr_test=.false.)
        call good(a)
        call check([a%llf],[-4.0_dp*sum(sqrt(matmul(xx,[1.0_dp,0.1_dp])))],'Tweedie all-zero nonlog mass')
        a=glm_fit_constrained_general(yy,xx,rr0,[1.0_dp,0.1_dp],'tweedie','inverse',variance_power=1.5_dp, &
            fixed_scale=0.5_dp,lr_test=.false.)
        call good(a)
        call check([a%llf],[-4.0_dp*sum(sqrt(1.0_dp/matmul(xx,[1.0_dp,0.1_dp])))],'Tweedie all-zero inverse mass')
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'binomial','logit',lr_test=.false.)
        call good(a)
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'binomial','logit',cov_type='HC0')
        if (a%status==0) error stop 'fully fixed robust covariance accepted'
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'poisson','log',hac_lags=1)
        if (a%status==0) error stop 'fully fixed stray HAC option accepted'
        a=glm_fit_constrained_general(yy,xx,rr0,[-1.0_dp,0.0_dp],'poisson','identity')
        if (a%status==0) error stop 'invalid fixed mean accepted'
        yy=1.0_dp
        a=glm_fit_constrained_general(yy,xx,rr0,[0.0_dp,0.0_dp],'gamma','inverse')
        if (a%status==0) error stop 'invalid inverse predictor accepted'
        ! Mixed-sign Gaussian inverse predictors supplied entirely by the restrictions.
        off0=0.05_dp
        q0=[-0.2_dp,1.0_dp]
        yy=1.0_dp/(matmul(xx,q0)+off0)+0.1_dp
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'gaussian','inverse',offset=off0,lr_test=.false.)
        call good(a)
        call check(a%fittedvalues,1.0_dp/(matmul(xx,q0)+off0),'mixed-sign inverse')
        a=glm_fit_constrained_general(yy,xx,rr0,q0,'gaussian','inverse',offset=off0,fixed_scale=-1.0_dp)
        if (a%status==0) error stop 'invalid scale accepted'
    end subroutine
end program
