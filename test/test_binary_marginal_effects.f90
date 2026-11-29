program test_binary_marginal_effects
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_binomial, glm_results, probit_fit, discrete_results, &
        binary_marginal_effects, binary_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64
    character(len=8), parameter :: modes(5)=[character(len=8)::'overall','mean','median','zero','all']
    character(len=4), parameter :: methods(4)=['dydx','eydx','dyex','eyex']
    character(len=6), parameter :: links(2)=[character(len=6)::'logit','probit']
    type(glm_results) :: logit, manual
    type(discrete_results) :: probit
    type(binary_marginal_effects_results) :: me, other, exact
    character(len=512) :: path
    integer :: u,nds,ds,cas,n,k,link,added,ncases,i,ia,im,id,ic,nn,r,ne,ncases_total,checks,ios
    integer, allocatable :: cols(:), kinds(:)
    real(dp), allocatable :: y(:),x(:,:),raw(:,:),b(:),vc(:,:),new(:,:),newraw(:,:), &
        eff(:),obs(:,:),jac(:,:),cov(:,:),se(:),z(:),pv(:),lo(:),hi(:)
    real(dp) :: alpha,maxerr,nan,referr,tol
    logical :: dummy,count
    path='test/fixtures/binary_marginal_effects_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing binary margins reference fixture'
    read(u,*) nds
    checks=0; ncases_total=0; maxerr=0.0_dp; referr=0.0_dp
    do ds=1,nds
        cas=0
        read(u,*) n,k,link,added,ncases
        allocate(y(n),x(n,k),b(k),vc(k,k))
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        read(u,*) b; read(u,*) vc
        raw=x(:,added+1:)
        if (link==1) then
            logit=glm_binomial(y,raw,add_intercept=added==1)
            call check(logit%status==0,'logit fit: '//trim(logit%message))
            call compare(logit%params,b,1.0e-7_dp,'logit params')
            call compare(reshape(logit%cov_params,[k*k]),reshape(vc,[k*k]),1.0e-7_dp,'logit covariance')
        else
            probit=probit_fit(y,raw,add_intercept=added==1)
            call check(probit%status==0,'probit fit: '//trim(probit%message))
            call compare(probit%params,b,1.0e-7_dp,'probit params')
            call compare(reshape(probit%cov_params,[k*k]),reshape(vc,[k*k]),1.0e-7_dp,'probit covariance')
        end if
        do cas=1,ncases
            read(u,*) ia,im,id,ic,nn,r,ne,alpha
            allocate(cols(r),kinds(r)); read(u,*) cols; read(u,*) kinds
            dummy=id==1; count=ic==1
            if (nn>0) then
                allocate(new(nn,k)); read(u,*) new; newraw=new(:,added+1:)
                if (link==1) then
                    me=logit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                        atexog=newraw,alpha=alpha)
                else
                    me=probit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                        atexog=newraw,alpha=alpha)
                end if
                exact=binary_marginal_effects(b,x,trim(links(link)),vc,at=trim(modes(ia)),method=methods(im), &
                    dummy=dummy,count=count,atexog=new,alpha=alpha)
                deallocate(new,newraw)
            else
                if (link==1) then
                    me=logit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count,alpha=alpha)
                else
                    me=probit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count,alpha=alpha)
                end if
                exact=binary_marginal_effects(b,x,trim(links(link)),vc,at=trim(modes(ia)),method=methods(im), &
                    dummy=dummy,count=count,alpha=alpha)
            end if
            call check(me%status==0,'fitted margins: '//trim(me%message))
            call check(exact%status==0,'reference coefficient margins: '//trim(exact%message))
            call check(me%n_eval==ne.and.exact%n_eval==ne,'evaluation count')
            call check(all(me%regressor_index==cols).and.all(me%regressor_type==kinds),'regressor classification')
            tol=2.0e-6_dp ! includes separate fitter and probit finite-difference information errors
            if (ia==5) then
                allocate(obs(ne,r));read(u,*) obs
                call check(.not.me%has_inference.and..not.allocated(me%jacobian),'all has no inference')
                call compare(reshape(me%margeff_obs,[ne*r]),reshape(obs,[ne*r]),tol,'fitted obs')
                call compare(reshape(exact%margeff_obs,[ne*r]),reshape(obs,[ne*r]),2.0e-12_dp,'exact obs',.true.)
                deallocate(obs)
            else
                allocate(eff(r),jac(r,k),cov(r,r),se(r),z(r),pv(r),lo(r),hi(r))
                read(u,*) eff;read(u,*) jac;read(u,*) cov;read(u,*) se;read(u,*) z;read(u,*) pv;read(u,*) lo;read(u,*) hi
                call check(me%has_inference.and.exact%has_inference,'delta inference')
                call compare(me%margeff,eff,tol,'fitted effect')
                call compare(reshape(me%jacobian,[r*k]),reshape(jac,[r*k]),tol,'fitted Jacobian')
                call compare(reshape(me%margeff_cov,[r*r]),reshape(cov,[r*r]),tol,'fitted covariance')
                call compare(me%margeff_se,se,tol,'fitted SE')
                call compare(me%zvalues,z,tol,'fitted z')
                call compare(me%pvalues,pv,tol,'fitted p')
                call compare(me%lower,lo,tol,'fitted lower')
                call compare(me%upper,hi,tol,'fitted upper')
                call compare(exact%margeff,eff,2.0e-12_dp,'exact effect',.true.)
                call compare(reshape(exact%jacobian,[r*k]),reshape(jac,[r*k]),2.0e-12_dp,'exact Jacobian',.true.)
                call compare(reshape(exact%margeff_cov,[r*r]),reshape(cov,[r*r]),2.0e-12_dp,'exact covariance',.true.)
                call compare(exact%margeff_se,se,2.0e-12_dp,'exact SE',.true.)
                call compare(exact%zvalues,z,2.0e-12_dp,'exact z',.true.)
                call compare(exact%pvalues,pv,2.0e-12_dp,'exact p',.true.)
                call compare(exact%lower,lo,2.0e-12_dp,'exact lower',.true.)
                call compare(exact%upper,hi,2.0e-12_dp,'exact upper',.true.)
                deallocate(eff,jac,cov,se,z,pv,lo,hi)
            end if
            ncases_total=ncases_total+1
            deallocate(cols,kinds)
        end do
        me=binary_marginal_effects(b,x,trim(links(link)),vc,dummy=.true.,count=.true.)
        other=binary_marginal_effects(b,x(n:1:-1,:),trim(links(link)),vc,dummy=.true.,count=.true.)
        call compare(me%margeff,other%margeff,1.0e-13_dp,'permutation invariance')
        print '(a,i0,a,i0,a)', 'Dataset ',ds,': ',ncases,' cases passed'
        deallocate(y,x,raw,b,vc)
    end do
    close(u)
    ! Manually supplied coefficients, no covariance, non-unit constant, extreme tails.
    manual%status=0;manual%family='binomial'
    manual%params=[-500.0_dp,2.0_dp];manual%exog=reshape([2.0_dp,2.0_dp,-1.0_dp,1.0_dp],[2,2])
    me=manual%get_margeff(at='zero',method='eydx')
    call check(me%status==0.and..not.me%has_inference,'manual point-only logit')
    call compare(me%margeff,[2.0_dp],1.0e-14_dp,'underflow logit elasticity')
    me=binary_marginal_effects(manual%params,manual%exog,'probit',at='zero',method='eydx')
    call check(me%status==0.and.all(ieee_is_finite(me%jacobian)),'extreme probit log gradient')
    call compare(me%margeff,[2000.00199999600002_dp],1.0e-13_dp,'extreme inverse Mills')
    call compare(me%jacobian(:,1),[-3.999996000024_dp],1.0e-13_dp,'extreme inverse Mills curvature')
    me=binary_marginal_effects([40.0_dp,1.0_dp],reshape([1.0_dp,1.0_dp,0.0_dp,1.0_dp],[2,2]), &
        'logit',dummy=.true.)
    call check(me%status==0,'stable upper-tail binary contrast')
    call check(abs(me%margeff(1)/(exp(-40.0_dp)-exp(-41.0_dp))-1.0_dp)<1.0e-13_dp,'relative tail accuracy')
    me=manual%get_margeff(at='bogus');call check(me%status/=0,'invalid at')
    me=manual%get_margeff(method='bogus');call check(me%status/=0,'invalid method')
    me=manual%get_margeff(at='median',dummy=.true.);call check(me%status/=0,'invalid discrete median')
    me=manual%get_margeff(method='eyex',count=.true.);call check(me%status/=0,'invalid discrete elasticity')
    me=manual%get_margeff(alpha=0.0_dp);call check(me%status/=0,'invalid alpha')
    me=manual%get_margeff(x=reshape([1.0_dp,2.0_dp],[2,1]));call check(me%status/=0,'invalid design shape')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    me=manual%get_margeff(atexog=reshape([1.0_dp,nan],[1,2]));call check(me%status/=0,'nonfinite design')
    me=manual%get_margeff(x=reshape([1.0_dp,1.0_dp,2.0_dp,2.0_dp],[2,2]));call check(me%status/=0,'no slopes')
    manual%params=[0.4_dp,0.7_dp]
    me=manual%get_margeff(at='zero');call compare(me%margeff,[0.7_dp*exp(-0.8_dp)/(1.0_dp+exp(-0.8_dp))**2], &
        1.0e-14_dp,'non-unit constant')
    manual%cov_params=reshape([-1.0_dp,0.0_dp,0.0_dp,-1.0_dp],[2,2])
    me=manual%get_margeff();call check(me%status/=0,'negative variance')
    manual%family='poisson';me=manual%get_margeff();call check(me%status/=0,'negative Poisson delta variance')
    deallocate(manual%cov_params)
    me=manual%get_margeff(at='zero',method='eydx')
    call check(me%status==0.and.me%link=='log','Poisson dispatch')
    call compare(me%margeff,[0.7_dp],1.0e-14_dp,'Poisson log mean derivative')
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
end program test_binary_marginal_effects
