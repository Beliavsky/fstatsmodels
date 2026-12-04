! SPDX-License-Identifier: MIT
program test_glm_all_link_margins
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_binomial, glm_results, glm_negative_binomial, glm_negative_binomial_results, &
        glm_mean_marginal_effects, glm_mean_marginal_effects_results, glm_binomial_fit_regularized, &
        glm_regularized_results, glm_negative_binomial_fit_regularized, glm_nb_regularized_results
    implicit none
    type(glm_results) :: bin
    type(glm_negative_binomial_results) :: nb
    type(glm_regularized_results) :: binreg
    type(glm_nb_regularized_results) :: nbreg
    type(glm_mean_marginal_effects_results) :: me, other
    character(len=20), parameter :: links(*)=[character(len=20):: &
        'logit','probit','cloglog','loglog','cauchit','identity','log','logc','negative_binomial','power']
    character(len=8), parameter :: modes(*)=[character(len=8)::'overall','mean','median','zero','all']
    character(len=4), parameter :: methods(*)=['dydx','eydx','dyex','eyex']
    integer :: u,nd,ds,nc,c,fam,il,n,k,add,has,robust,ia,im,id,ic,nn,ne,r,checks,cases,wrapped,i
    real(dp) :: p,a,level,maxerr,wraperr
    real(dp), allocatable :: d(:,:),raw(:,:),off(:),y(:),b(:),v(:,:),xnew(:,:),newraw(:,:),no(:), &
        ee(:,:),jac(:,:),cov(:,:),se(:),z(:),pv(:),lo(:),hi(:)
    character(len=512) :: file
    character(len=12) :: ct
    logical :: dummy,count
    file='test/fixtures/glm_all_link_margins_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) nd
    checks=0;cases=0;wrapped=0;maxerr=0.0_dp;wraperr=0.0_dp
    do ds=1,nd
        read(u,*) fam,il,n,k,add,has,robust,a,p,nc
        r=k-1
        allocate(d(n,k),off(n),y(n),b(k),v(k,k))
        read(u,*) d;read(u,*) off;read(u,*) y;read(u,*) b;read(u,*) v
        raw=d(:,add+1:)
        ct='nonrobust'
        if (robust==1) ct='HC0'
        if (fam==1) then
            bin=glm_binomial(y,raw,add_intercept=add==1,link=trim(links(il)),offset=off, &
                cov_type=ct,start_params=b,max_iter=300,tol=1e-11_dp)
            call check(bin%status==0,'binomial fit: '//trim(bin%message))
            call compare(bin%params,b,2e-8_dp,'fit coefficients',.true.)
            call compare(reshape(bin%cov_params,[k*k]),reshape(v,[k*k]),2e-7_dp,'fit covariance',.true.)
        else
            if (il==10) then
                nb=glm_negative_binomial(y,raw,a,add_intercept=add==1,link=trim(links(il)),link_power=p, &
                    offset=off,cov_type=ct,start_params=b,max_iter=300,tol=1e-11_dp)
            else
                nb=glm_negative_binomial(y,raw,a,add_intercept=add==1,link=trim(links(il)), &
                    offset=off,cov_type=ct,start_params=b,max_iter=300,tol=1e-11_dp)
            end if
            call check(nb%status==0,'NB2 fit: '//trim(nb%message))
            call compare(nb%params,b,2e-8_dp,'fit coefficients',.true.)
            call compare(reshape(nb%cov_params,[k*k]),reshape(v,[k*k]),2e-7_dp,'fit covariance',.true.)
        end if
        do c=1,nc
            read(u,*) ia,im,id,ic,nn,ne,level
            dummy=id==1;count=ic==1
            if (nn>0) then
                allocate(xnew(nn,k),no(nn));read(u,*) xnew;read(u,*) no
                newraw=xnew(:,add+1:)
                me=glm_mean_marginal_effects(b,raw,trim(links(il)),v,add==1,trim(modes(ia)), &
                    methods(im),dummy,count,atexog=newraw,alpha=level,offset=no, &
                    probability_mean=fam==1,positive_mean=fam==2,nb_alpha=a,link_power=p)
                if (fam==1) then
                    other=bin%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                        atexog=newraw,alpha=level,offset=no)
                else
                    other=nb%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count, &
                        atexog=newraw,alpha=level,offset=no)
                end if
            else
                me=glm_mean_marginal_effects(b,raw,trim(links(il)),v,add==1,trim(modes(ia)), &
                    methods(im),dummy,count,alpha=level,offset=off, &
                    probability_mean=fam==1,positive_mean=fam==2,nb_alpha=a,link_power=p)
                if (fam==1) then
                    other=bin%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count,alpha=level)
                else
                    other=nb%get_margeff(at=trim(modes(ia)),method=methods(im),dummy=dummy,count=count,alpha=level)
                end if
            end if
            if (ia==5) then
                allocate(ee(ne,r));read(u,*) ee
            else
                allocate(ee(1,r),jac(r,k),cov(r,r),se(r),z(r),pv(r),lo(r),hi(r))
                read(u,*) ee;read(u,*) jac;read(u,*) cov;read(u,*) se;read(u,*) z;read(u,*) pv;read(u,*) lo;read(u,*) hi
            end if
            call compare_result(me,5e-11_dp,.false.)
            call compare_result(other,2e-7_dp,.true.)
            if (nn>0) deallocate(xnew,newraw,no)
            deallocate(ee)
            if (ia/=5) deallocate(jac,cov,se,z,pv,lo,hi)
            cases=cases+1;wrapped=wrapped+1
        end do
        deallocate(d,raw,off,y,b,v)
    end do
    close(u)
    ! Domain errors must also be detected for dummy/count counterfactuals.
    allocate(d(60,2),y(60),off(60))
    d(:,1)=1.0_dp
    do i=1,60
        d(i,2)=real(mod(i,2),dp)
        off(i)=0.02_dp*sin(real(i,dp))
    end do
    me=glm_mean_marginal_effects([0.6_dp,0.8_dp],d,'identity',probability_mean=.true.)
    call check(me%status/=0,'invalid identity probability')
    me=glm_mean_marginal_effects([-0.2_dp,0.3_dp],d,'log',probability_mean=.true.)
    call check(me%status/=0,'invalid log probability')
    me=glm_mean_marginal_effects([-0.2_dp,0.3_dp],d,'logc')
    call check(me%status/=0,'invalid logc probability')
    me=glm_mean_marginal_effects([0.1_dp,0.3_dp],d,'negative_binomial')
    call check(me%status/=0,'invalid canonical NB2 predictor')
    me=glm_mean_marginal_effects([1.0_dp,0.3_dp],d,'power',link_power=0.0_dp)
    call check(me%status/=0,'zero power exponent rejected')
    me=glm_mean_marginal_effects([-1.0_dp,0.3_dp],d,'negative_binomial',nb_alpha=0.0_dp)
    call check(me%status/=0,'zero dispersion rejected')
    me=glm_mean_marginal_effects([0.4_dp,0.8_dp],d,'identity',probability_mean=.true., &
        atexog=reshape([1.0_dp,0.5_dp],[1,2]),dummy=.true.)
    call check(me%status/=0,'invalid dummy counterfactual')
    me=glm_mean_marginal_effects([1.0_dp,0.3_dp],d,'power',exposure=spread(1.0_dp,1,60))
    call check(me%status/=0,'exposure rejected for power link')
    ! Point-only and refitted margins for both regularized result classes.
    y=0.4_dp+0.15_dp*d(:,2)+off
    binreg=glm_binomial_fit_regularized(y,d,link='identity',offset=off, &
        alpha_vector=[0.0_dp,0.001_dp],l1_wt=1.0_dp)
    call check(binreg%status==0,'binomial regularized fit')
    me=binreg%get_margeff(dummy=.true.)
    call check(me%status==0.and..not.me%has_inference,'binomial penalized point only')
    binreg=glm_binomial_fit_regularized(y,d,link='identity',offset=off, &
        alpha_vector=[0.0_dp,0.001_dp],l1_wt=1.0_dp,refit=.true.)
    call check(binreg%status==0,'binomial regularized refit')
    me=binreg%get_margeff(dummy=.true.)
    call check(me%status==0.and.me%has_inference,'binomial refit inference')
    y=(1.5_dp+0.2_dp*d(:,2)+off)**2
    nbreg=glm_negative_binomial_fit_regularized(y,d,alpha=0.6_dp,link='power',link_power=0.5_dp, &
        offset=off,alpha_vector=[0.0_dp,0.001_dp],l1_wt=1.0_dp)
    call check(nbreg%status==0,'NB regularized fit')
    me=nbreg%get_margeff(dummy=.true.)
    call check(me%status==0.and..not.me%has_inference,'NB penalized point only')
    nbreg=glm_negative_binomial_fit_regularized(y,d,alpha=0.6_dp,link='power',link_power=0.5_dp, &
        offset=off,alpha_vector=[0.0_dp,0.001_dp],l1_wt=1.0_dp,refit=.true.)
    call check(nbreg%status==0,'NB regularized refit')
    me=nbreg%get_margeff(dummy=.true.)
    call check(me%status==0.and.me%has_inference,'NB refit inference')
    print '(a,i0,a,i0,a,i0,a,i0)', 'PASS: ',nd,' datasets, ',cases,' standalone configurations, ',wrapped, &
        ' fitted-result configurations, ',checks
    print '(a,es12.4,a,es12.4)', 'Maximum scaled reference discrepancy ',maxerr,', fitted-result discrepancy ',wraperr
contains
    subroutine check(ok,label)
        logical,intent(in)::ok
        character(len=*),intent(in)::label
        checks=checks+1
        if (.not.ok) then
            print *, 'Dataset/case',ds,c,': ',label
            error stop 'GLM all-link margins check failed'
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
            error stop 'GLM all-link margins numerical mismatch'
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
