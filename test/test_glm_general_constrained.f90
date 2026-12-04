! SPDX-License-Identifier: MIT
program test_glm_general_constrained
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results, &
        glm_score_test_from_eta, glm_score_test_result
    implicit none
    type(glm_general_constrained_results) :: fit,alt
    type(glm_score_test_result) :: score
    integer :: u,nc,ic,n,k,m,mode,avail,i,checks,ndup,nlr,nrob,jcov
    character(len=24) :: fam,link,ct
    real(dp) :: vp,lp,alpha,maxerr,err,diag(10),tolerance
    real(dp), allocatable :: y(:),x(:,:),r(:,:),q(:),off(:),fw(:),vw(:),nt(:),start(:),beta(:),cov(:,:),mu(:)
    real(dp), allocatable :: extra_cov(:,:,: )
    integer, allocatable :: g1(:),g2(:)
    real(dp), allocatable :: powerarg,scale_arg,trials(:),rr(:,:),qq(:)
    checks=0; maxerr=0.0_dp; ndup=0; nlr=0; nrob=0
    tolerance=3.0e-6_dp
    open(newunit=u,file='test/fixtures/glm_general_constrained_reference.dat',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,vp,lp,alpha,avail,ct
        allocate(y(n),x(n,k),r(m,k),q(m),off(n),fw(n),vw(n),nt(n),start(k),beta(k),cov(k,k),mu(n))
        read(u,*) y; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt; read(u,*) start
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,m
            read(u,*) r(i,:)
        end do
        read(u,*) q; read(u,*) beta
        do i=1,k
            read(u,*) cov(i,:)
        end do
        read(u,*) mu; read(u,*) diag
        if (mode==1) then
            allocate(extra_cov(k,k,5),g1(n),g2(n))
            do jcov=1,5
                do i=1,k
                    read(u,*) extra_cov(i,:,jcov)
                end do
            end do
            g1=[((i-1)/4,i=1,n)]; g2=[(mod(i-1,6),i=1,n)]
        end if
        if (link=='power') powerarg=lp
        if (fam=='binomial'.and.mode/=0) trials=nt
        if (fam=='tweedie'.and.mode==1) scale_arg=0.25_dp
        fit=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,cov_type=trim(ct),start_params=start,fixed_scale=scale_arg,tol=1.0e-10_dp,max_iter=500)
        call good(fit)
        if (fit%constraint_rank/=m.or.fit%df_free/=k-m) error stop 'rank'
        call check(fit%params,beta,'params')
        call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'covariance')
        call check(fit%fittedvalues,mu,'means')
        call check([fit%scale,fit%df_resid,fit%deviance,fit%pearson_chi2],diag(:4),'dispersion and fit diagnostics')
        call check([fit%llf,fit%aic,fit%bic_llf],diag(5:7),'likelihood criteria')
        if (ieee_is_finite(diag(8))) call check([fit%unrestricted_llf],diag(8:8),'unrestricted llf')
        if (fit%lr_available.neqv.(avail==1)) then
            print *, ic,trim(fam),' ',trim(link),mode,fit%lr_available,avail,fit%unrestricted_status
            print *, fit%llf,fit%unrestricted_llf,diag(5),diag(8)
            error stop 'LR availability'
        end if
        if (avail==1) then
            if (fit%lr_df/=m) error stop 'LR df'
            call check([fit%lr_statistic,fit%lr_pvalue],diag(9:10),'LR')
            nlr=nlr+1
        end if
        call check(matmul(r,fit%params),q,'equality')
        call check(reshape(matmul(r,fit%cov_params),[m*k]),spread(0.0_dp,1,m*k),'zero covariance in fixed directions')
        call check(fit%linear_predictor,matmul(x,fit%params)+off,'predictor')
        if (mode/=0) then
            if (.not.fit%fixed_params(k).or.fit%bse(k)/=0.0_dp.or..not.ieee_is_nan(fit%zvalues(k))) error stop 'fixed coordinate'
        end if
        ! Redundant and rescaled restrictions are the same fit. Exercise intercept insertion as well.
        allocate(rr(m+2,k),qq(m+2))
        rr(:m,:)=r; qq(:m)=q; rr(m+1,:)=-1.0e8_dp*r(1,:); qq(m+1)=-1.0e8_dp*q(1)
        rr(m+2,:)=0.0_dp; qq(m+2)=0.0_dp
        alt=glm_fit_constrained_general(y,x(:,2:),rr,qq,trim(fam),trim(link),add_intercept=.true.,offset=off, &
            freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,cov_type=trim(ct),start_params=start,fixed_scale=scale_arg,lr_test=.false., &
            tol=1.0e-10_dp,max_iter=500)
        call good(alt)
        if (alt%constraint_rank/=m.or..not.alt%inserted_intercept.or.alt%lr_available) error stop 'redundancy/intercept'
        call check(alt%params,fit%params,'redundant restriction coefficients')
        call check(reshape(alt%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'redundant restriction covariance')
        ndup=ndup+1
        if (mode==1) then
            do jcov=1,5
                select case(jcov)
                case(1)
                    alt=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
                        freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
                        nb_alpha=alpha,cov_type='HC3',start_params=start,fixed_scale=scale_arg,lr_test=.false.)
                case(2,3)
                    alt=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
                        freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
                        nb_alpha=alpha,cov_type='HAC',hac_lags=3,kernel=merge('bartlett','uniform ',jcov==2), &
                        use_correction=jcov==3,start_params=start,fixed_scale=scale_arg,lr_test=.false.)
                case(4)
                    alt=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
                        freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
                        nb_alpha=alpha,cov_type='cluster',groups=g1,use_correction=.true., &
                        start_params=start,fixed_scale=scale_arg,lr_test=.false.)
                case(5)
                    alt=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
                        freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
                        nb_alpha=alpha,cov_type='cluster',groups=g1,groups2=g2,use_correction=.false., &
                        start_params=start,fixed_scale=scale_arg,lr_test=.false.)
                end select
                call good(alt)
                call check(reshape(alt%cov_params,[k*k]),reshape(extra_cov(:,:,jcov),[k*k]),'additional robust covariance')
                nrob=nrob+1
            end do
            deallocate(extra_cov,g1,g2)
        end if
        ! Feed reconstructed predictor and null-space design directly to the previous release's score test.
        score=glm_score_test_from_eta(y,fit%linear_predictor,matmul(x,fit%null_basis),x,trim(fam),trim(link), &
            fit%scale,freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
            nb_alpha=alpha,observed=.false.)
        if (score%status/=0.or.score%df/=m) then
            print *, ic,trim(fam),' ',trim(link),score%message,score%df
            error stop 'score interoperability'
        end if
        deallocate(y,x,r,q,off,fw,vw,nt,start,beta,cov,mu,rr,qq)
        if (allocated(trials)) deallocate(trials)
        if (allocated(powerarg)) deallocate(powerarg)
        if (allocated(scale_arg)) deallocate(scale_arg)
    end do
    close(u)
    call edges()
    print *, 'PASS datasets',nc,' redundant fits',ndup,' LR tests',nlr, &
        ' additional robust covariance cases',nrob,' numerical checks',checks
    print *, 'Maximum scaled error',maxerr
contains
    subroutine good(f)
        type(glm_general_constrained_results), intent(in) :: f
        if (f%status/=0.or..not.f%converged) then
            print *, ic,trim(fam),' ',trim(link),mode,f%status,trim(f%message)
            error stop 'constrained fit failed'
        end if
    end subroutine
    subroutine check(a,b,tag)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: tag
        integer :: j
        if (size(a)/=size(b)) error stop 'shape mismatch'
        do j=1,size(a)
            if (ieee_is_nan(b(j))) then
                if (.not.ieee_is_nan(a(j))) error stop 'expected NaN'
                cycle
            end if
            err=abs(a(j)-b(j))/(1.0_dp+abs(b(j)))
            if (.not.ieee_is_finite(err).or.err>tolerance) then
                print *, ic,trim(fam),' ',trim(link),mode,tag,j,a(j),b(j),err
                error stop 'comparison failed'
            end if
            maxerr=max(maxerr,err); checks=checks+1
        end do
    end subroutine
    subroutine edges()
        type(glm_general_constrained_results) :: a,b
        real(dp) :: xx(12,3),yy(12),off0(12),ex(12),rr0(2,3),q0(2),r0(1,3),q1(1),no_r(0,3),no_q(0)
        integer :: j
        xx(:,1)=1.0_dp
        do j=1,12
            xx(j,2)=real(j-6,dp)/6.0_dp; xx(j,3)=sin(real(j,dp))
        end do
        off0=0.02_dp*xx(:,3); ex=exp(off0)
        yy=exp(matmul(xx,[0.6_dp,0.1_dp,0.04_dp])+off0)+0.08_dp*cos(real([(j,j=1,12)],dp))
        r0(1,:)=[0.0_dp,1.0_dp,-1.0_dp]; q1=[0.05_dp]
        a=glm_fit_constrained_general(yy,xx,r0,q1,'gamma','log',offset=off0)
        call good(a)
        b=glm_fit_constrained_general(yy,xx,r0,q1,'gamma','log',exposure=ex)
        call good(b); call check(a%params,b%params,'offset-exposure')
        a=glm_fit_constrained_general(yy,xx,no_r,no_q,'gaussian','identity')
        call good(a)
        if (a%constraint_rank/=0.or.a%lr_available.or.a%df_free/=3) error stop 'empty restrictions'
        rr0(1,:)=r0(1,:); rr0(2,:)=r0(1,:); q0=[0.05_dp,0.07_dp]
        b=glm_fit_constrained_general(yy,xx,rr0,q0,'gamma','log')
        if (b%status/=2) error stop 'inconsistent restrictions accepted'
        b=glm_fit_constrained_general(yy,xx,r0,q1,'gamma','inverse',exposure=ex)
        if (b%status==0) error stop 'exposure invalid link'
        b=glm_fit_constrained_general(yy,xx,r0,q1,'tweedie','log',variance_power=1.5_dp,eql=.true.)
        call good(b)
        if (b%lr_available.or..not.ieee_is_finite(b%llf)) error stop 'EQL LR'
    end subroutine
end program
