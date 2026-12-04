! SPDX-License-Identifier: MIT
program test_glm_constrained_influence
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use statsmodels, only: glm_fit_constrained_general,glm_general_constrained_results, &
        glm_constrained_influence_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_constrained_influence_results) :: inf, alt
    integer :: u,v,pass,nc,nref,ic,n,k,m,mode,avail,eql_flag,i,j,checks,ncase,obs,expected_status,nreject
    character(len=24) :: fam,link,ct
    character(len=:),allocatable :: scale_type
    real(dp) :: vp,lp,nb,maxerr,diag(11),xx(7,1),yy(7),rr(1,2),qq(1)
    real(dp), allocatable :: y(:),off(:),fw(:),vw(:),nt(:),start(:),x(:,:),r(:,:),q(:),beta(:),cov(:,:),mu(:), &
        extra(:,:),ref(:,:),powerarg,phi,trials(:)
    logical :: eql
    checks=0; maxerr=0.0_dp; ncase=0; nreject=0
    open(newunit=v,file='test/fixtures/glm_constrained_influence_reference.dat',status='old',action='read')
    do pass=1,2
        if (pass==1) then
            open(newunit=u,file='test/fixtures/glm_general_constrained_reference.dat',status='old',action='read')
        else
            open(newunit=u,file='test/fixtures/glm_fully_constrained_reference.dat',status='old',action='read')
        end if
        read(u,*) nc; read(v,*) nref
        if (nc/=nref) error stop 'reference count'
        do ic=1,nc
            eql=.false.
            if (pass==1) then
                read(u,*) fam,link,mode,n,k,m,vp,lp,nb,avail,ct
            else
                read(u,*) fam,link,mode,n,k,vp,lp,nb,eql_flag,avail
                eql=eql_flag==1; m=k; ct='nonrobust'
            end if
            allocate(y(n),off(n),fw(n),vw(n),nt(n),start(k),x(n,k),r(m,k),q(m),beta(k),cov(k,k),mu(n), &
                extra(k,k),ref(n,10+3*k))
            read(u,*) y; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt; read(u,*) start
            do i=1,n
                read(u,*) x(i,:)
            end do
            do i=1,m
                read(u,*) r(i,:)
            end do
            read(u,*) q
            if (pass==1) then
                read(u,*) beta
                do i=1,k
                    read(u,*) cov(i,:)
                end do
                read(u,*) mu; read(u,*) diag(:10)
                if (mode==1) then
                    do j=1,5
                        do i=1,k
                            read(u,*) extra(i,:)
                        end do
                    end do
                end if
                if (fam=='tweedie'.and.mode==1) phi=0.25_dp
            else
                beta=start; cov=0.0_dp
                read(u,*) mu; read(u,*) diag
                if (mode==1) phi=0.15_dp
                if (mode==2) scale_type='X2'
                if (mode==3) scale_type='dev'
            end if
            if (link=='power') powerarg=lp
            if (fam=='binomial'.and.mode/=0) trials=nt
            fit=glm_fit_constrained_general(y,x(:,2:),r,q,trim(fam),trim(link),add_intercept=.true., &
                offset=off,freq_weights=fw,var_weights=vw,n_trials=trials,variance_power=vp,link_power=powerarg, &
                nb_alpha=nb,cov_type=trim(ct),start_params=start,fixed_scale=phi,scale_type=scale_type, &
                eql=eql,lr_test=.false.,tol=1.0e-10_dp,max_iter=500)
            if (fit%status/=0) then
                print *,pass,ic,trim(fam),' ',trim(link),fit%message
                error stop 'fit'
            end if
            do obs=0,1
                read(v,*) expected_status
                inf=fit%get_influence(observed=obs==1)
                if (inf%status/=expected_status) then
                    print *,pass,ic,trim(fam),' ',trim(link),obs,inf%message
                    error stop 'influence status'
                end if
                if (expected_status/=0) then
                    nreject=nreject+1; cycle
                end if
                do i=1,n
                    read(v,*) ref(i,:)
                end do
                if (inf%k_vars/=fit%df_free.or.inf%k_full/=k.or.inf%free%k_vars/=fit%df_free) &
                    error stop 'coordinate dimensions'
                if (abs(inf%df_resid-fit%df_resid)>1.0e-10_dp) error stop 'residual degrees of freedom'
                if (any(inf%fixed_params.neqv.fit%fixed_params)) error stop 'fixed coefficient flags'
                call check(inf%fitted_mean,ref(:,1),'mean')
                call check(inf%weights,ref(:,2),'weights')
                call check(inf%hat_matrix_diag,ref(:,3),'leverage')
                call check(inf%resid_studentized,ref(:,4),'residual')
                call check(inf%cooks_distance,ref(:,5),'Cook distance')
                call check(inf%cooks_pvalue,ref(:,6),'Cook pvalue')
                call check(inf%d_linpred,ref(:,7),'linear change')
                call check(inf%d_linpred_scaled,ref(:,8),'scaled linear change')
                call check(inf%d_fittedvalues,ref(:,9),'mean change')
                call check(inf%d_fittedvalues_scaled,ref(:,10),'scaled mean change')
                do j=1,k
                    call check(inf%d_params(:,j),ref(:,10+j),'parameter change')
                    call check(inf%dfbetas(:,j),ref(:,10+k+j),'DFBETAS')
                    call check(inf%params_one(:,j),ref(:,10+2*k+j),'deleted parameters')
                end do
                if (abs(sum(inf%hat_matrix_diag)-real(fit%df_free,dp))>1.0e-8_dp) error stop 'trace leverage'
                do i=1,n
                    call check(matmul(r,inf%params_one(i,:)),q,'deletion restrictions')
                    if (fw(i)==0.0_dp) then
                        if (inf%hat_matrix_diag(i)/=0.0_dp.or.any(inf%d_params(i,:)/=0.0_dp)) &
                            error stop 'zero frequency influence'
                    end if
                end do
                if (pass==2) then
                    if (.not.all(inf%fixed_predictions).or..not.all(ieee_is_nan(inf%dfbetas))) &
                        error stop 'fully fixed flags'
                end if
                ncase=ncase+1
            end do
            deallocate(y,off,fw,vw,nt,start,x,r,q,beta,cov,mu,extra,ref)
            if (allocated(powerarg)) deallocate(powerarg)
            if (allocated(phi)) deallocate(phi)
            if (allocated(trials)) deallocate(trials)
            if (allocated(scale_type)) deallocate(scale_type)
        end do
        close(u)
    end do
    close(v)
    ! Fixed intercept and a design row whose predictor is entirely fixed.
    xx(:,1)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    yy=2.0_dp+0.4_dp*xx(:,1)+[0.1_dp,-0.1_dp,0.2_dp,0.1_dp,-0.2_dp,0.0_dp,0.1_dp]
    rr(1,:)=[1.0_dp,0.0_dp]; qq=[2.0_dp]
    fit=glm_fit_constrained_general(yy,xx,rr,qq,'gaussian','identity',add_intercept=.true.,lr_test=.false.)
    if (fit%status/=0) error stop 'fixed intercept fit'
    inf=fit%get_influence()
    if (inf%status/=0) error stop 'fixed intercept influence'
    if (.not.inf%fixed_predictions(3).or.count(inf%fixed_predictions)/=1) error stop 'fixed prediction flags'
    if (inf%hat_matrix_diag(3)/=0.0_dp.or.inf%d_linpred(3)/=0.0_dp.or. &
        .not.ieee_is_nan(inf%d_linpred_scaled(3)).or..not.ieee_is_nan(inf%d_fittedvalues_scaled(3))) &
        error stop 'fixed prediction diagnostics'
    if (.not.all(ieee_is_nan(inf%dfbetas(:,1))).or.any(inf%params_one(:,1)/=2.0_dp)) error stop 'fixed intercept'
    ! Identity-link Gaussian one-step deletion is exact for the coefficients.
    block
        real(dp) :: xd(6,1),yd(6)
        type(glm_general_constrained_results) :: deleted
        integer :: ii,jj,l
        do ii=1,7
            l=0
            do jj=1,7
                if (ii==jj) cycle
                l=l+1; xd(l,:)=xx(jj,:); yd(l)=yy(jj)
            end do
            deleted=glm_fit_constrained_general(yd,xd,rr,qq,'gaussian','identity', &
                add_intercept=.true.,lr_test=.false.)
            if (deleted%status/=0) error stop 'deleted fit'
            call check(inf%params_one(ii,:),deleted%params,'literal Gaussian deletion')
        end do
    end block
    fit=glm_fit_constrained_general(yy,xx,-100.0_dp*rr,-100.0_dp*qq,'gaussian','identity', &
        add_intercept=.true.,lr_test=.false.)
    alt=fit%get_influence()
    if (alt%status/=0) error stop 'rescaled restrictions'
    call check(alt%hat_matrix_diag,inf%hat_matrix_diag,'rescaled leverage')
    call check(alt%d_params(:,2),inf%d_params(:,2),'rescaled deletion')
    fit=glm_general_constrained_results()
    alt=fit%get_influence()
    if (alt%status==0) error stop 'unfitted result accepted'
    print *, 'PASS constrained influence:',ncase,' configurations,',nreject,' rejected,',checks,' comparisons'
    print *, 'Maximum scaled error:',maxerr
contains
    subroutine check(a,b,label)
        real(dp),intent(in) :: a(:),b(:)
        character(len=*),intent(in) :: label
        real(dp) :: err
        integer :: j
        if (size(a)/=size(b)) error stop 'comparison shape'
        do j=1,size(a)
            if (ieee_is_nan(b(j))) then
                if (.not.ieee_is_nan(a(j))) then
                    print *,label,j,a(j),b(j); error stop 'expected undefined diagnostic'
                end if
            else
                if (.not.ieee_is_finite(a(j))) then
                    print *,label,j,a(j),b(j); error stop 'nonfinite diagnostic'
                end if
                err=abs(a(j)-b(j))/(1.0_dp+abs(b(j)))
                maxerr=max(maxerr,err)
                if (err>2.0e-6_dp) then
                    print *,pass,ic,trim(fam),trim(link),obs,label,j,a(j),b(j),err
                    error stop 'reference mismatch'
                end if
            end if
            checks=checks+1
        end do
    end subroutine
end program
