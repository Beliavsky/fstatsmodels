! SPDX-License-Identifier: MIT
program test_glm_mean_margins
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: glm_mean_marginal_effects, glm_mean_marginal_effects_results, &
        glm_power_results, glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, &
        glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    type(glm_power_results) :: fit
    type(glm_power_regularized_results) :: regularized
    type(glm_mean_marginal_effects_results) :: me, other
    character(len=16), parameter :: links(*)=[character(len=16):: &
        'log','identity','inverse','inverse_squared','sqrt','logit','probit']
    character(len=8), parameter :: modes(*)=[character(len=8)::'overall','mean','median','zero','all']
    character(len=4), parameter :: methods(*)=['dydx','eydx','dyex','eyex']
    integer :: u, nd, ds, nc, c, fam, il, n, k, add, has, ia, im, id, ic, nn, ne, r, checks, cases, wrapped, i
    real(dp) :: p, a, maxerr, wraperr
    real(dp), allocatable :: d(:,:), raw(:,:), off(:), expo(:), y(:), b(:), v(:,:), &
        xnew(:,:), newraw(:,:), no(:), nx(:), fixed(:), ee(:,:), jac(:,:), cov(:,:), &
        se(:), z(:), pv(:), lo(:), hi(:), large(:,:)
    character(len=512) :: file
    logical :: dummy,count
    file='test/fixtures/glm_mean_margins_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) nd
    checks=0; cases=0; wrapped=0; maxerr=0.0_dp; wraperr=0.0_dp
    do ds=1,nd
        read(u,*) fam,il,n,k,add,has,p,nc
        r=k-1
        allocate(d(n,k),off(n),expo(n),y(n),b(k),v(k,k))
        read(u,*) d;read(u,*) off;read(u,*) expo;read(u,*) y;read(u,*) b;read(u,*) v
        raw=d(:,add+1:); fixed=off+log(expo)
        if (fam/=0) then
            select case(fam)
            case(1)
                fit=glm_gamma_log(y,raw,add_intercept=add==1,offset=off,exposure=expo)
            case(2)
                fit=glm_inverse_gaussian_log(y,raw,add_intercept=add==1,offset=off,exposure=expo)
            case(3)
                fit=glm_tweedie_log(y,raw,p,add_intercept=add==1,offset=off,exposure=expo)
            end select
            call check(fit%status==0,'family fit: '//trim(fit%message))
            call compare(reshape(fit%exog,[n*k]),reshape(d,[n*k]),1e-14_dp,'stored design',.true.)
            call compare(fit%offset,fixed,1e-14_dp,'stored offset',.true.)
            call compare(fit%params,b,2e-6_dp,'fit coefficients',.true.)
            call compare(reshape(fit%cov_params,[k*k]),reshape(v,[k*k]),2e-6_dp,'fit covariance',.true.)
        end if
        do c=1,nc
            read(u,*) ia,im,id,ic,nn,ne,a
            dummy=id==1;count=ic==1
            if (nn>0) then
                allocate(xnew(nn,k),no(nn),nx(nn))
                read(u,*) xnew;read(u,*) no;read(u,*) nx
                newraw=xnew(:,add+1:)
                me=glm_mean_marginal_effects(b,raw,trim(links(il)),v,add==1,trim(modes(ia)), &
                    methods(im),dummy,count,atexog=newraw,alpha=a,offset=no+log(nx))
                if (fam/=0) other=fit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                    atexog=newraw,alpha=a,offset=no,exposure=nx)
            else
                me=glm_mean_marginal_effects(b,raw,trim(links(il)),v,add==1,trim(modes(ia)), &
                    methods(im),dummy,count,alpha=a,offset=fixed)
                if (fam/=0) other=fit%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count,alpha=a)
            end if
            if (ia==5) then
                allocate(ee(ne,r));read(u,*) ee
            else
                allocate(ee(1,r),jac(r,k),cov(r,r),se(r),z(r),pv(r),lo(r),hi(r))
                read(u,*) ee;read(u,*) jac;read(u,*) cov;read(u,*) se;read(u,*) z;read(u,*) pv;read(u,*) lo;read(u,*) hi
            end if
            call compare_result(me,2e-11_dp,.false.)
            if (fam/=0) then
                call compare_result(other,2e-5_dp,.true.)
                wrapped=wrapped+1
            end if
            if (nn>0) deallocate(xnew,newraw,no,nx)
            deallocate(ee)
            if (ia/=5) deallocate(jac,cov,se,z,pv,lo,hi)
            cases=cases+1
        end do
        deallocate(d,raw,off,expo,y,b,v,fixed)
    end do
    close(u)
    ! A regularized result without a refit must not return ordinary inference.
    allocate(d(90,2),y(90),off(90),expo(90))
    do i=1,90
        d(i,:)=[1.0_dp,real(i,dp)/90.0_dp]
        off(i)=0.1_dp*sin(real(i,dp));expo(i)=1.1_dp
        y(i)=exp(0.5_dp+0.3_dp*d(i,2)+off(i)+log(expo(i)))*(1.0_dp+0.1_dp*cos(real(i,dp)*1.2_dp))
    end do
    regularized=glm_power_fit_regularized(y,d,'gamma',alpha=0.01_dp,offset=off,exposure=expo,refit=.false.)
    call check(regularized%status==0,'regularized fit')
    me=regularized%get_margeff()
    call check(me%status==0.and..not.me%has_inference,'penalized point estimates only')
    call check(.not.allocated(me%margeff_cov),'no penalized covariance')
    other=glm_mean_marginal_effects(regularized%params,d,'log',offset=off+log(expo))
    call compare(me%margeff,other%margeff,1e-14_dp,'regularized stored offsets',.false.)
    regularized=glm_power_fit_regularized(y,d,'gamma',alpha=0.0001_dp,offset=off,exposure=expo,refit=.true.)
    call check(regularized%status==0.and.regularized%regularization%refitted,'regularized selected refit')
    me=regularized%get_margeff()
    call check(me%status==0.and.me%has_inference,'conditional selected-model inference')
    other=glm_mean_marginal_effects(regularized%params,d,'log',regularized%cov_params,offset=off+log(expo))
    call compare(me%margeff_cov(:,1),other%margeff_cov(:,1),1e-14_dp,'refit covariance',.false.)
    me=glm_mean_marginal_effects([0.0_dp,-1.0_dp],d,'identity')
    call check(me%status==0,'negative identity means valid for dydx')
    call compare(me%margeff,[-1.0_dp],1e-13_dp,'identity slope',.false.)
    me=glm_mean_marginal_effects([0.0_dp,-1.0_dp],d,'identity',method='eydx')
    call check(me%status/=0,'reject log of negative identity mean')
    me=glm_mean_marginal_effects([0.0_dp,-1.0_dp],d,'inverse')
    call check(me%status/=0,'reject nonpositive reciprocal predictor')
    me=glm_mean_marginal_effects([0.0_dp,-1.0_dp],d,'sqrt')
    call check(me%status/=0,'reject negative sqrt predictor')
    me=glm_mean_marginal_effects([0.0_dp,0.0_dp],d,'sqrt')
    call check(me%status==0,'sqrt zero valid for untransformed effect')
    me=glm_mean_marginal_effects([0.0_dp,0.0_dp],d,'sqrt',method='eydx')
    call check(me%status/=0,'log of zero sqrt mean invalid')
    me=glm_mean_marginal_effects([1.0_dp,0.2_dp],d,'unknown')
    call check(me%status/=0,'unknown link')
    me=glm_mean_marginal_effects([1.0_dp,0.2_dp],d,'inverse',exposure=expo)
    call check(me%status/=0,'exposure only for log link')
    me=glm_mean_marginal_effects([1.0_dp,0.2_dp],d,'identity',cov_params=reshape([1.0_dp],[1,1]))
    call check(me%status/=0,'invalid covariance')
    allocate(large(100000,2));large(:,1)=1.0_dp
    do i=1,size(large,1)
        large(i,2)=real(i,dp)/real(size(large,1),dp)
    end do
    me=glm_mean_marginal_effects([0.2_dp,0.7_dp],large,'log',method='eydx')
    call check(me%status==0.and.me%n_eval==size(large,1),'large sample')
    call compare(me%margeff,[0.7_dp],2e-12_dp,'large log semi-elasticity',.false.)
    print '(a,i0,a,i0,a,i0,a,i0)', 'PASS: ',nd,' datasets, ',cases,' exact reference cases, ',wrapped, &
        ' fitted-result cases, ',checks
    print '(a,es12.4,a,es12.4)', 'Maximum scaled reference discrepancy ',maxerr,', fitted-result discrepancy ',wraperr
contains
    subroutine check(ok,label)
        logical,intent(in)::ok
        character(len=*),intent(in)::label
        checks=checks+1
        if (.not.ok) then
            print *, 'Dataset/case',ds,c,': ',label
            error stop 'GLM mean margins check failed'
        end if
    end subroutine
    subroutine compare(actual,expected,tol,label,wrap)
        real(dp),intent(in)::actual(:),expected(:),tol
        character(len=*),intent(in)::label
        logical,intent(in)::wrap
        real(dp)::err
        call check(size(actual)==size(expected),'shape '//label)
        call check(all(ieee_is_nan(actual).eqv.ieee_is_nan(expected)),'NaN pattern '//label)
        call check(all(ieee_is_finite(actual).eqv.ieee_is_finite(expected)),'finite pattern '//label)
        err=0.0_dp
        if (any(ieee_is_finite(expected))) err=maxval(abs(pack(actual,ieee_is_finite(expected))- &
            pack(expected,ieee_is_finite(expected)))/max(1.0_dp,abs(pack(expected,ieee_is_finite(expected)))))
        if (wrap) then
            wraperr=max(wraperr,err)
        else
            maxerr=max(maxerr,err)
        end if
        checks=checks+size(actual)
        if (.not.(err<=tol)) then
            print *,ds,c,label,' error=',err,' tolerance=',tol
            error stop 'GLM mean margins numerical mismatch'
        end if
    end subroutine
    subroutine compare_result(result,tol,wrap)
        type(glm_mean_marginal_effects_results),intent(in)::result
        real(dp),intent(in)::tol
        logical,intent(in)::wrap
        call check(result%status==0,'margins: '//trim(result%message))
        call check(result%n_eval==ne,'evaluation count')
        call check(all(result%regressor_index==[2,3,4]),'nonconstant columns')
        call check(all(result%regressor_type==[0,id,2*ic]),'classification')
        if (ia==5) then
            call check(.not.result%has_inference,'per observation inference absent')
            call compare(reshape(result%margeff_obs,[ne*r]),reshape(ee,[ne*r]),tol,'individual effects',wrap)
        else
            call check(result%has_inference,'inference')
            call compare(result%margeff,ee(1,:),tol,'effects',wrap)
            call compare(reshape(result%jacobian,[r*k]),reshape(jac,[r*k]),tol,'jacobian',wrap)
            call compare(reshape(result%margeff_cov,[r*r]),reshape(cov,[r*r]),tol,'covariance',wrap)
            call compare(result%margeff_se,se,tol,'standard errors',wrap)
            call compare(result%zvalues,z,tol,'z',wrap)
            call compare(result%pvalues,pv,tol,'p',wrap)
            call compare(result%lower,lo,tol,'lower',wrap)
            call compare(result%upper,hi,tol,'upper',wrap)
        end if
    end subroutine
end program
