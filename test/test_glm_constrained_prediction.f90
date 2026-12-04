! SPDX-License-Identifier: MIT
program test_glm_constrained_prediction
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use statsmodels, only: glm_fit_constrained_general,glm_general_constrained_results, &
        glm_constrained_prediction_results,binary_marginal_effects_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_constrained_prediction_results) :: pred
    type(binary_marginal_effects_results) :: margins
    integer :: u,v,pass,nc,nref,ic,n,k,m,mode,avail,eql_flag,i,j,nmethods,checks,ncase,nmarg,nep,nexp
    character(len=24) :: fam,link,ct
    character(len=4) :: meth
    character(len=:),allocatable :: scale_type
    real(dp) :: vp,lp,nb,maxerr,diag(11),expected(5,10)
    real(dp), allocatable :: y(:),off(:),fw(:),vw(:),nt(:),start(:),x(:,:),r(:,:),q(:),beta(:),cov(:,:),mu(:), &
        newx(:,:),newoff(:),eta(:),extra(:,:),a(:),jref(:,:),vref(:,:),se(:),mref(:),powerarg,phi,trials(:)
    logical :: ok,eql
    checks=0; maxerr=0.0_dp; ncase=0; nmarg=0; nep=0; nexp=0
    open(newunit=v,file='test/fixtures/glm_constrained_prediction_reference.dat',status='old',action='read')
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
                extra(k,k),mref(k-1),jref(k-1,k),vref(k-1,k-1),se(k-1))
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
            a=fit%predict(valid=ok); if (.not.ok) error stop 'training prediction'
            call check(a,mu,'training mean')
            a=fit%predict(linear=.true.); call check(a,matmul(x,beta)+off,'training linear')
            a=fit%predict(x); call check(a,fit%predict(x(:,2:)),'full and raw input design')
            newx=x(:5,:); newx(:,2:)=0.8_dp*newx(:,2:); newoff=off(:5)+0.005_dp
            do i=1,5
                read(v,*) expected(i,:)
            end do
            pred=fit%get_prediction(newx(:,2:),offset=newoff,alpha=0.10_dp)
            if (pred%status/=0) then
                print *,pass,ic,trim(fam),' ',trim(link),pred%message
                error stop 'prediction inference'
            end if
            call check(pred%linear,expected(:,1),'linear')
            call check(pred%mean,expected(:,2),'mean')
            call check(pred%linear_se,expected(:,3),'linear se')
            call check(pred%mean_se,expected(:,4),'mean se')
            call check(pred%linear_lower,expected(:,5),'linear lower')
            call check(pred%linear_upper,expected(:,6),'linear upper')
            call check(pred%delta_lower,expected(:,7),'delta lower')
            call check(pred%delta_upper,expected(:,8),'delta upper')
            if (.not.all(pred%endpoint_valid)) then
                print *, pass,ic,trim(fam),' ',trim(link),pred%linear_lower,pred%linear_upper
                error stop 'expected valid endpoint intervals'
            end if
            call check(pred%lower,expected(:,9),'endpoint lower')
            call check(pred%upper,expected(:,10),'endpoint upper')
            nep=nep+5
            if (pass==2) then
                if (any(pred%mean_se/=0.0_dp).or.any(pred%linear_se/=0.0_dp)) error stop 'fully fixed prediction se'
            end if
            if (link=='log'.and.fam/='binomial') then
                pred=fit%get_prediction(newx,exposure=exp(newoff),alpha=0.10_dp)
                if (pred%status/=0) error stop 'exposure prediction'
                call check(pred%mean,expected(:,2),'exposure mean'); nexp=nexp+1
            end if
            read(v,*) nmethods
            do j=1,nmethods
                read(v,*) meth; read(v,*) mref
                do i=1,k-1
                    read(v,*) jref(i,:)
                end do
                do i=1,k-1
                    read(v,*) vref(i,:)
                end do
                read(v,*) se
                margins=fit%get_margeff(method=meth)
                if (margins%status/=0.or..not.margins%has_inference) then
                    print *,pass,ic,trim(fam),' ',trim(link),' ',meth,' ',margins%message
                    error stop 'margins'
                end if
                call check(margins%margeff,mref,'marginal effect')
                call check(reshape(margins%jacobian,[(k-1)*k]),reshape(jref,[(k-1)*k]),'marginal Jacobian')
                call check(reshape(margins%margeff_cov,[(k-1)**2]),reshape(vref,[(k-1)**2]),'marginal covariance')
                call check(margins%margeff_se,se,'marginal se')
                if (pass==2) then
                    if (any(margins%margeff_se/=0.0_dp).or..not.all(ieee_is_nan(margins%zvalues))) &
                        error stop 'fully fixed marginal inference'
                end if
                margins=fit%get_margeff(method=meth,at='all')
                if (margins%status/=0.or.margins%has_inference) error stop 'observation effects'
                call check(sum(margins%margeff_obs,dim=1)/real(n,dp),mref,'observation effect average')
                nmarg=nmarg+1
            end do
            ncase=ncase+1
            deallocate(y,off,fw,vw,nt,start,x,r,q,beta,cov,mu,extra,mref,jref,vref,se)
            if (allocated(powerarg)) deallocate(powerarg)
            if (allocated(phi)) deallocate(phi)
            if (allocated(scale_type)) deallocate(scale_type)
            if (allocated(trials)) deallocate(trials)
        end do
        close(u)
    end do
    close(v)
    call edge_cases()
    print *, 'PASS constrained prediction cases=',ncase,' marginal configurations=',nmarg
    print *, 'Endpoint intervals=',nep,' exposure=',nexp,' comparisons=',checks,' max scaled error=',maxerr
contains
    subroutine check(actual,target,tag)
        real(dp), intent(in) :: actual(:),target(:)
        character(len=*),intent(in) :: tag
        real(dp) :: err
        if (size(actual)/=size(target)) error stop 'shape'
        if (.not.all(ieee_is_finite(actual)).or..not.all(ieee_is_finite(target))) error stop 'nonfinite comparison'
        err=maxval(abs(actual-target)/(1.0_dp+abs(target)))
        checks=checks+size(actual); maxerr=max(maxerr,err)
        if (err>2.0e-6_dp) then
            print *, pass,ic,trim(fam),' ',trim(link),' ',tag,err
            print *, actual
            print *, target
            error stop 'comparison'
        end if
    end subroutine
    subroutine edge_cases()
        type(glm_general_constrained_results) :: f,g
        type(glm_constrained_prediction_results) :: p
        type(binary_marginal_effects_results) :: ma
        real(dp) :: xx(16,3),yy(16),rr(1,3),qq(1),row(1,3),testoff(1)
        real(dp), allocatable :: z(:)
        logical :: good
        integer :: i
        do i=1,16
            xx(i,:)=[1.0_dp,real(mod(i,2),dp),real(mod(i,4),dp)]
            yy(i)=1.4_dp+0.2_dp*xx(i,2)+0.1_dp*xx(i,3)+0.08_dp*sin(real(i,dp))
        end do
        rr(1,:)=[0.0_dp,1.0_dp,-1.0_dp]; qq=0.1_dp
        f=glm_fit_constrained_general(yy,xx,rr,qq,'gaussian','ident',fixed_scale=0.1_dp,lr_test=.false.)
        if (f%status/=0.or.f%link/='identity') error stop 'identity alias'
        p=f%get_prediction(rr)
        if (p%status/=0.or.any(p%linear_se/=0.0_dp)) error stop 'fixed contrast variance'
        call check(p%mean,qq,'fixed contrast prediction')
        ma=f%get_margeff(dummy=.true.,count=.true.)
        if (ma%status/=0.or..not.ma%has_inference) error stop 'dummy and count'
        call check(ma%margeff,f%params(2:),'Gaussian discrete effects')
        if (any(ma%regressor_type/=[1,2])) error stop 'regressor classification'
        ma=f%get_margeff(at='mean',atexog=xx(:4,:))
        if (ma%status/=0) error stop 'alternate design'
        call check(ma%margeff,f%params(2:),'mean evaluation')
        ! Malformed prediction inputs return failure rather than terminating the program.
        z=f%predict(xx(:,:2),valid=good); if (good.or.size(z)/=0) error stop 'bad design'
        p=f%get_prediction(alpha=1.0_dp); if (p%status==0) error stop 'bad alpha'
        p=f%get_prediction(offset=[0.0_dp]); if (p%status==0) error stop 'bad offset'
        p=f%get_prediction(exposure=exp(yy)); if (p%status==0) error stop 'bad exposure link'
        ! A confidence interval may cross an invalid inverse-link boundary even when its mean is valid.
        f=glm_fit_constrained_general(1.0_dp/yy,xx,rr,[0.0_dp],'gaussian','inverse', &
            fixed_scale=0.25_dp,start_params=[1.4_dp,0.15_dp,0.15_dp],lr_test=.false.)
        if (f%status/=0) error stop 'inverse fit'
        row(1,:)=[1.0_dp,0.2_dp,0.3_dp]; testoff=1.0e-6_dp-matmul(row,f%params)
        p=f%get_prediction(row,offset=testoff)
        if (p%status/=0.or.any(p%endpoint_valid).or..not.all(ieee_is_nan(p%lower))) error stop 'inverse pole'
        ! Identity-binomial endpoint outside the probability domain, with a valid mean.
        yy=0.25_dp+0.1_dp*xx(:,2)+0.02_dp*xx(:,3)+0.01_dp*sin([(real(i,dp),i=1,16)])
        g=glm_fit_constrained_general(yy,xx,rr,[0.0_dp],'binomial','identity',lr_test=.false.)
        if (g%status/=0) error stop 'identity binomial fit'
        testoff=1.0e-6_dp-matmul(row,g%params)
        p=g%get_prediction(row,offset=testoff)
        if (p%status/=0.or.any(p%endpoint_valid)) error stop 'probability boundary'
        p=g%get_prediction(row,offset=-1.0_dp-matmul(row,g%params))
        if (p%status==0) error stop 'invalid mean'
    end subroutine
end program
