program test_count_mean_marginal_effects
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_poisson, glm_results, negative_binomial_fit, discrete_results, &
        negative_binomial_p_fit, negative_binomial_p_results, glm_negative_binomial_log, &
        glm_negative_binomial_results, count_mean_marginal_effects, count_mean_marginal_effects_results
    implicit none
    character(len=8), parameter :: modes(5)=[character(len=8)::'overall','mean','median','zero','all']
    character(len=4), parameter :: methods(4)=['dydx','eydx','dyex','eyex']
    type(glm_results) :: pois
    type(discrete_results) :: legacy
    type(negative_binomial_p_results) :: nbp
    type(glm_negative_binomial_results) :: nbglm
    type(count_mean_marginal_effects_results) :: me, other, exact
    character(len=512) :: path
    integer :: u,nds,ds,cas,n,k,m,model,added,ncases,i,ia,im,id,ic,nn,r,ne,ncases_total,checks,ios
    integer, allocatable :: cols(:), kinds(:)
    real(dp), allocatable :: y(:),x(:,:),raw(:,:),b(:),vc(:,:),off(:),expo(:),fixed(:), &
        new(:,:),newraw(:,:),no(:),nex(:),eff(:),obs(:,:),jac(:,:),cov(:,:),se(:),z(:),pv(:),lo(:),hi(:)
    real(dp) :: alpha,maxerr,referr,tol,a,nan
    logical :: dummy,count
    path='test/fixtures/count_mean_marginal_effects_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing count mean margins reference fixture'
    read(u,*) nds
    checks=0; ncases_total=0; maxerr=0.0_dp; referr=0.0_dp
    do ds=1,nds
        cas=0
        read(u,*) n,k,m,model,added,ncases,a
        allocate(y(n),x(n,k),b(m),vc(m,m),off(n),expo(n))
        do i=1,n
            read(u,*) y(i),off(i),expo(i),x(i,:)
        end do
        read(u,*) b; read(u,*) vc
        raw=x(:,added+1:); fixed=off+log(expo)
        tol=1.0e-5_dp
        select case(model)
        case(1)
            pois=glm_poisson(y,raw,add_intercept=added==1,offset=fixed)
            call check(pois%status==0,'Poisson fit: '//trim(pois%message))
            call compare(pois%params,b,tol,'Poisson params')
            call compare(reshape(pois%cov_params,[m*m]),reshape(vc,[m*m]),tol,'Poisson covariance')
        case(2)
            legacy=negative_binomial_fit(y,raw,add_intercept=added==1,tol=5.0e-5_dp,max_iter=1000)
            call check(legacy%status==0,'legacy NB2 fit: '//trim(legacy%message))
            call compare(legacy%params,b,tol,'legacy NB2 params')
            call compare(reshape(legacy%cov_params,[m*m]),reshape(vc,[m*m]),tol,'legacy NB2 covariance')
        case(3,4)
            nbp=negative_binomial_p_fit(nint(y),raw,p=model-2,offset=off,exposure=expo,add_intercept=added==1)
            call check(nbp%status==0,'NB-P fit: '//trim(nbp%message))
            call compare(nbp%params,b,tol,'NB-P params')
            call compare(reshape(nbp%cov_params,[m*m]),reshape(vc,[m*m]),tol,'NB-P covariance')
        case(5)
            nbglm=glm_negative_binomial_log(y,raw,alpha=a,offset=off,exposure=expo,add_intercept=added==1)
            call check(nbglm%status==0,'fixed-alpha NB GLM fit: '//trim(nbglm%message))
            call compare(nbglm%params,b,tol,'fixed NB2 params')
            call compare(reshape(nbglm%cov_params,[m*m]),reshape(vc,[m*m]),tol,'fixed NB2 covariance')
        end select
        do cas=1,ncases
            read(u,*) ia,im,id,ic,nn,r,ne,alpha
            allocate(cols(r),kinds(r)); read(u,*) cols; read(u,*) kinds
            dummy=id==1; count=ic==1
            if (nn>0) then
                allocate(new(nn,k),no(nn),nex(nn)); read(u,*) new;read(u,*) no;read(u,*) nex
                newraw=new(:,added+1:)
            end if
            select case(model)
            case(1)
                me=pois%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                    atexog=newraw,alpha=alpha,offset=no,exposure=nex)
            case(2)
                me=legacy%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                    atexog=newraw,alpha=alpha)
            case(3,4)
                me=nbp%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                    atexog=newraw,alpha=alpha,offset=no,exposure=nex)
            case(5)
                me=nbglm%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                    atexog=newraw,alpha=alpha,offset=no,exposure=nex)
            end select
            if (nn>0) then
                exact=count_mean_marginal_effects(b,x,vc,at=trim(modes(ia)),method=methods(im), &
                    dummy=dummy,count=count,atexog=new,alpha=alpha,offset=no,exposure=nex,n_exog=k)
                deallocate(new,newraw,no,nex)
            else
                exact=count_mean_marginal_effects(b,x,vc,at=trim(modes(ia)),method=methods(im), &
                    dummy=dummy,count=count,alpha=alpha,offset=off,exposure=expo,n_exog=k)
            end if
            call check(me%status==0,'fitted margins: '//trim(me%message))
            call check(exact%status==0,'reference coefficient margins: '//trim(exact%message))
            call check(me%n_eval==ne.and.exact%n_eval==ne,'evaluation count')
            call check(all(me%regressor_index==cols).and.all(me%regressor_type==kinds),'regressor classification')
            if (ia==5) then
                allocate(obs(ne,r));read(u,*) obs
                call check(.not.me%has_inference.and..not.allocated(me%jacobian),'all has no inference')
                call compare(reshape(me%margeff_obs,[ne*r]),reshape(obs,[ne*r]),tol,'fitted obs')
                call compare(reshape(exact%margeff_obs,[ne*r]),reshape(obs,[ne*r]),2.0e-12_dp,'exact obs',.true.)
                deallocate(obs)
            else
                allocate(eff(r),jac(r,m),cov(r,r),se(r),z(r),pv(r),lo(r),hi(r))
                read(u,*) eff;read(u,*) jac;read(u,*) cov;read(u,*) se;read(u,*) z;read(u,*) pv;read(u,*) lo;read(u,*) hi
                call check(me%has_inference.and.exact%has_inference,'delta inference')
                call compare(me%margeff,eff,tol,'fitted effect')
                call compare(reshape(me%jacobian,[r*m]),reshape(jac,[r*m]),tol,'fitted Jacobian')
                call compare(reshape(me%margeff_cov,[r*r]),reshape(cov,[r*r]),tol,'fitted covariance')
                call compare(me%margeff_se,se,tol,'fitted SE')
                call compare(me%zvalues,z,tol,'fitted z')
                call compare(me%pvalues,pv,tol,'fitted p')
                call compare(me%lower,lo,tol,'fitted lower')
                call compare(me%upper,hi,tol,'fitted upper')
                call compare(exact%margeff,eff,2.0e-12_dp,'exact effect',.true.)
                call compare(reshape(exact%jacobian,[r*m]),reshape(jac,[r*m]),2.0e-12_dp,'exact Jacobian',.true.)
                call compare(reshape(exact%margeff_cov,[r*r]),reshape(cov,[r*r]),2.0e-12_dp,'exact covariance',.true.)
                call compare(exact%margeff_se,se,2.0e-12_dp,'exact SE',.true.)
                call compare(exact%zvalues,z,2.0e-12_dp,'exact z',.true.)
                call compare(exact%pvalues,pv,2.0e-12_dp,'exact p',.true.)
                call compare(exact%lower,lo,2.0e-12_dp,'exact lower',.true.)
                call compare(exact%upper,hi,2.0e-12_dp,'exact upper',.true.)
                if (m>k) call check(all(me%jacobian(:,k+1:)==0.0_dp),'ancillary derivatives zero')
                deallocate(eff,jac,cov,se,z,pv,lo,hi)
            end if
            ncases_total=ncases_total+1
            deallocate(cols,kinds)
        end do
        me=count_mean_marginal_effects(b,x,vc,n_exog=k,offset=fixed,dummy=.true.,count=.true.)
        other=count_mean_marginal_effects(b,x(n:1:-1,:),vc,n_exog=k,offset=fixed(n:1:-1),dummy=.true.,count=.true.)
        call compare(me%margeff,other%margeff,1.0e-13_dp,'permutation invariance')
        print '(a,i0,a,i0,a)', 'Dataset ',ds,': ',ncases,' cases passed'
        deallocate(y,x,raw,b,vc,off,expo,fixed)
    end do
    close(u)
    ! Tiny binary coefficient, large log mean: avoid cancellation in the discrete difference.
    x=reshape([1.0_dp,1.0_dp,0.0_dp,1.0_dp],[2,2])
    me=count_mean_marginal_effects([30.0_dp,1.0e-15_dp],x,dummy=.true.)
    call check(me%status==0.and..not.me%has_inference,'point-only result')
    call check(abs(me%margeff(1)/(exp(30.0_dp)*1.0e-15_dp)-1.0_dp)<1.0e-13_dp,'relative tiny contrast')
    me=count_mean_marginal_effects([1000.0_dp,2.0_dp],x,method='eydx',dummy=.true.)
    call check(me%status==0,'log mean gradient beyond exp range')
    call compare(me%margeff,[2.0_dp],1.0e-14_dp,'log mean contrast')
    me=count_mean_marginal_effects([-1000.0_dp,2.0_dp],x,method='eydx')
    call compare(me%margeff,[2.0_dp],1.0e-14_dp,'log mean derivative underflow')
    me=count_mean_marginal_effects([1000.0_dp,2.0_dp],x)
    call check(me%status/=0,'unrepresentable count mean')
    me=count_mean_marginal_effects([0.0_dp,2.0_dp],x,exposure=[1.0_dp,0.0_dp])
    call check(me%status/=0,'zero exposure rejected')
    me=count_mean_marginal_effects([0.0_dp,2.0_dp],x,offset=[0.0_dp])
    call check(me%status/=0,'wrong offset size rejected')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    me=count_mean_marginal_effects([0.0_dp,2.0_dp],x,offset=[0.0_dp,nan])
    call check(me%status/=0,'nonfinite offset rejected')
    me=count_mean_marginal_effects([0.0_dp,2.0_dp],x,n_exog=3)
    call check(me%status/=0,'invalid number of mean coefficients')
    me=count_mean_marginal_effects([0.0_dp,2.0_dp,1.0_dp],x,n_exog=2)
    call check(me%status==0.and.size(me%jacobian,2)==3.and.all(me%jacobian(:,3)==0.0_dp), &
        'full-width Jacobian without covariance')
    print '(a,i0,a,i0,a,es13.5,a,es13.5)', 'PASS: ',ncases_total,' cases; ',checks, &
        ' checks; max fitted/general scaled error ',maxerr,'; exact-coefficient error ',referr
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL dataset/case ',ds,cas,': ',label
            error stop 1
        end if
    end subroutine check
    subroutine compare(a,b,tol,label,reference)
        real(dp), intent(in) :: a(:),b(:),tol
        character(len=*), intent(in) :: label
        logical, intent(in), optional :: reference
        real(dp) :: err
        call check(size(a)==size(b),label//' shape')
        call check(all(ieee_is_nan(a).eqv.ieee_is_nan(b)),label//' undefined values')
        call check(all(ieee_is_finite(a).or.ieee_is_nan(a)),label//' finite or undefined')
        err=maxval(abs(pack(a,.not.ieee_is_nan(b))-pack(b,.not.ieee_is_nan(b)))/ &
            (1.0_dp+abs(pack(b,.not.ieee_is_nan(b)))))
        err=max(0.0_dp,err)
        if (present(reference)) then
            if (reference) referr=max(referr,err)
        else
            maxerr=max(maxerr,err)
        end if
        if (.not.(err<=tol)) print *, 'error, tolerance: ',err,tol
        call check(err<=tol,label)
        checks=checks+size(a)
    end subroutine compare
end program test_count_mean_marginal_effects
