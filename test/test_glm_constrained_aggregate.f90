! SPDX-License-Identifier: MIT
program test_glm_constrained_aggregate
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use scifort_student_t, only: t_isf
    use statsmodels, only: glm_fit_constrained_general,glm_general_constrained_results, &
        glm_constrained_prediction_results,glm_prediction_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_constrained_prediction_results) :: pred
    type(glm_prediction_results) :: got,student
    type(glm_general_constrained_results) :: copy
    real(dp), parameter :: w(5)=[0.2_dp,0.8_dp,1.2_dp,2.0_dp,0.5_dp]
    character(len=16), parameter :: whiches(3)=[character(len=16)::"mean","linear","var_unscaled"]
    character(len=24) :: ff,ll
    integer :: which,form,nn,configs,student_count
    real(dp), allocatable :: ref(:,:),redjac(:,:)
    real(dp) :: tcrit

    integer :: u,v,pass,nc,nref,ic,n,k,m,mode,avail,eql_flag,i,j,checks
    character(len=24) :: fam,link,ct
    character(len=:),allocatable :: scale_type
    real(dp) :: vp,lp,nb,maxerr,diag(11)
    real(dp), allocatable :: y(:),off(:),fw(:),vw(:),nt(:),start(:),x(:,:),r(:,:),q(:),beta(:),cov(:,:),mu(:), &
        newx(:,:),newoff(:),extra(:,:),powerarg,phi,trials(:)
    logical :: eql
    checks=0; maxerr=0.0_dp
    configs=0; student_count=0
    open(newunit=v,file='test/fixtures/glm_constrained_aggregate_reference.dat',status='old',action='read')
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
                extra(k,k))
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
            read(v,*) ff,ll
            if (ff/=fam.or.ll/=link) error stop 'fixture mismatch'
            newx=x(:5,:); newx(:,2:)=0.8_dp*newx(:,2:); newoff=off(:5)+0.005_dp
            copy=fit
            copy%use_t=.true.; copy%df_resid_inference=6.0_dp
            tcrit=t_isf(0.05_dp,6.0_dp)
            do which=1,3
                do form=0,2
                    nn=1; if (form==0) nn=5
                    allocate(ref(nn,4+k))
                    do i=1,nn
                        read(v,*) ref(i,:)
                    end do
                    select case(form)
                    case(0)
                        got=fit%get_prediction_statistic(newx(:,2:),offset=newoff,which=whiches(which),alpha=0.10_dp)
                        student=copy%get_prediction_statistic(newx,offset=newoff,which=whiches(which), &
                            alpha=0.10_dp,statsmodels_compat=.false.)
                    case(1)
                        got=fit%get_prediction_statistic(newx,offset=newoff,which=whiches(which), &
                            alpha=0.10_dp,average=.true.)
                        student=copy%get_prediction_statistic(newx,offset=newoff,which=whiches(which), &
                            alpha=0.10_dp,average=.true.,statsmodels_compat=.false.)
                    case(2)
                        got=fit%get_prediction_statistic(newx,offset=newoff,which=whiches(which), &
                            alpha=0.10_dp,average=.true.,agg_weights=w)
                        student=copy%get_prediction_statistic(newx,offset=newoff,which=whiches(which), &
                            alpha=0.10_dp,average=.true.,agg_weights=w,statsmodels_compat=.false.)
                    end select
                    if (got%status/=0.or.student%status/=0) then
                        print *,pass,ic,fam,link,which,form,got%message,student%message
                        error stop 'prediction'
                    end if
                    if (got%average.neqv.(form/=0)) error stop 'average flag'
                    call check(got%predicted,ref(:,1),'prediction')
                    call check(got%se,ref(:,2),'se')
                    call check(got%delta_lower,ref(:,3),'delta lower')
                    call check(got%delta_upper,ref(:,4),'delta upper')
                    redjac=matmul(ref(:,5:),fit%null_basis)
                    call check(reshape(got%jacobian,[size(redjac)]),reshape(redjac,[size(redjac)]),'free Jacobian')
                    call check(student%predicted,got%predicted,'student prediction')
                    call check(student%se,got%se,'student se')
                    call check(student%delta_lower,got%predicted-tcrit*got%se,'student lower')
                    call check(student%delta_upper,got%predicted+tcrit*got%se,'student upper')
                    if (.not.student%use_t.or.student%df_resid_inference/=6.0_dp) error stop 'student metadata'
                    if (pass==2) then
                        if (any(got%se/=0.0_dp).or.size(got%jacobian,2)/=0) error stop 'fully fixed se'
                    end if
                    if (which==1.and.form==0) then
                        pred=fit%get_prediction(newx,offset=newoff,alpha=0.10_dp)
                        if (pred%status/=0) error stop 'legacy prediction'
                        call check(got%predicted,pred%mean,'legacy mean')
                        call check(got%se,pred%mean_se,'legacy se')
                        if (any(got%endpoint_valid.neqv.pred%endpoint_valid)) error stop 'legacy endpoints'
                        if (all(got%endpoint_valid)) then
                            call check(got%lower,pred%lower,'endpoint lower')
                            call check(got%upper,pred%upper,'endpoint upper')
                        end if
                    end if
                    configs=configs+1; student_count=student_count+1
                    deallocate(ref)
                end do
            end do
            got=fit%get_prediction_statistic()
            if (got%status/=0) error stop 'training prediction'
            call check(got%predicted,fit%fittedvalues,'training fitted values')
            got=fit%get_prediction_statistic(newx,offset=newoff,average=.true.,agg_weights=w(:4))
            if (got%status==0) error stop 'invalid weight length'
            got=fit%get_prediction_statistic(newx,offset=newoff,agg_weights=w)
            if (got%status==0) error stop 'weights without average'
            if (link=='log'.and.fam/='binomial') then
                got=fit%get_prediction_statistic(newx,offset=newoff,average=.true.)
                student=fit%get_prediction_statistic(newx,exposure=exp(newoff),average=.true.)
                if (got%status/=0.or.student%status/=0) error stop 'exposure'
                call check(student%predicted,got%predicted,'exposure equivalence')
                call check(student%se,got%se,'exposure se')
            end if
            deallocate(y,off,fw,vw,nt,start,x,r,q,beta,cov,mu,extra)
            if (allocated(powerarg)) deallocate(powerarg)
            if (allocated(phi)) deallocate(phi)
            if (allocated(trials)) deallocate(trials)
            if (allocated(scale_type)) deallocate(scale_type)
        end do
        close(u)
    end do
    close(v)
    call edge_cases()
    print *, 'PASS constrained aggregation:',configs,' configurations;',student_count,' Student-t configurations;', &
        checks,' numerical checks; maximum scaled error=',maxerr
contains
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'shape'
        if (size(a)==0) return
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'nonfinite'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maxerr=max(maxerr,e); checks=checks+size(a)
        if (e>2.0e-6_dp) then
            print *,pass,ic,fam,link,label,e,a,b
            error stop 'reference discrepancy'
        end if
    end subroutine
    subroutine edge_cases()
        type(glm_general_constrained_results) :: f
        type(glm_prediction_results) :: p
        real(dp) :: xx(6,2),yy(6),rr(1,2),qq(1),new(2,2)
        xx(:,1)=1.0_dp; xx(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp]
        yy=[1.0_dp,2.0_dp,1.0_dp,3.0_dp,2.0_dp,4.0_dp]
        rr(1,:)=[1.0_dp,0.0_dp]; qq=1.5_dp
        f=glm_fit_constrained_general(yy,xx,rr,qq,'gaussian','identity',lr_test=.false.)
        if(f%status/=0) error stop 'edge fit'
        new(:,1)=1.0_dp; new(:,2)=[-2.0_dp,2.0_dp]
        p=f%get_prediction_statistic(new,which='linear',average=.true.)
        if(p%status/=0) error stop 'edge prediction'
        if(any(p%se/=0.0_dp)) error stop 'fixed aggregate uncertainty'
        call check(p%predicted,qq,'fixed aggregate mean')
        p=f%get_prediction_statistic(new,which='var_unscaled',average=.true.)
        if(p%status/=0.or.any(p%se/=0.0_dp)) error stop 'constant variance'
        p=f%get_prediction_statistic(new,which='invalid')
        if(p%status==0) error stop 'invalid statistic'
        p=f%get_prediction_statistic(new,exposure=[1.0_dp,1.0_dp])
        if(p%status==0) error stop 'invalid exposure'
        f%use_t=.true.; f%df_resid_inference=3.0_dp
        p=f%get_prediction_statistic(new,average=.true.)
        if(p%status/=0.or.p%use_t) error stop 'compat normal aggregate'
        p=f%get_prediction_statistic(new,which='linear')
        if(p%status/=0.or..not.p%use_t.or.p%df_resid_inference/=f%df_resid) error stop 'compat residual df'
    end subroutine
end program test_glm_constrained_aggregate
