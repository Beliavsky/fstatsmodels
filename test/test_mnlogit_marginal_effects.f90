! SPDX-License-Identifier: MIT
! Independent softmax effects and complex-step delta-method references.
program test_mnlogit_marginal_effects
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: mnlogit_fit, mnlogit_fit_regularized, mnlogit_results, &
        mnlogit_marginal_effects_results, mnlogit_marginal_effects
    implicit none
    integer, parameter :: dp=real64
    character(len=8), parameter :: ats(5)=[character(len=8)::'overall','mean','median','zero','all']
    character(len=4), parameter :: methods(4)=['dydx','eydx','dyex','eyex']
    type(mnlogit_results) :: fit, pen, manual
    type(mnlogit_marginal_effects_results) :: me, other
    integer :: nsets,ds,n,k,j,added,ncases,cas,u,i,ac,mc,du,co,new_n,r,ne,m,d,checks,ncase_total
    integer, allocatable :: y(:),cols(:),kinds(:)
    real(dp), allocatable :: x(:,:), raw(:,:), new(:,:), beta(:,:), vc(:,:), effects(:,:), &
        eo(:,:,:), jac(:,:), cv(:,:), se(:,:), z(:,:), pv(:,:), lo(:,:), hi(:,:)
    real(dp) :: alpha, maxerr, nan
    character(len=512) :: path
    path='test/fixtures/mnlogit_marginal_effects_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nsets
    checks=0; maxerr=0.0_dp; ncase_total=0
    do ds=1,nsets
        read(u,*) n,k,j,added,ncases
        m=k*(j-1)
        allocate(y(n),x(n,k),beta(k,j-1),vc(m,m))
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        read(u,*) beta
        read(u,*) vc
        raw=x
        if (added==1) raw=x(:,2:)
        fit=mnlogit_fit(y,raw,add_intercept=added==1,tol=1.0e-11_dp)
        call check(fit%status==0,trim(fit%message))
        call compare(reshape(fit%params,[m]),reshape(beta,[m]),2.0e-7_dp,'coefficients')
        call compare(reshape(fit%cov_params,[m*m]),reshape(vc,[m*m]),2.0e-7_dp,'parameter covariance')
        call compare(reshape(fit%exog,[n*k]),reshape(x,[n*k]),1.0e-15_dp,'saved design')
        do cas=1,ncases
            read(u,*) ac,mc,du,co,new_n,r,ne,alpha
            d=r*j; allocate(cols(r),kinds(r))
            read(u,*) cols
            read(u,*) kinds
            if (new_n>0) then
                allocate(new(new_n,k)); read(u,*) new
                if (added==1) new=new(:,2:)
                me=fit%get_margeff(at=trim(ats(ac)),method=methods(mc),dummy=du==1,count=co==1, &
                    atexog=new,alpha=alpha)
                deallocate(new)
            else
                me=fit%get_margeff(at=trim(ats(ac)),method=methods(mc),dummy=du==1,count=co==1,alpha=alpha)
            end if
            call check(me%status==0,trim(me%message))
            call check(me%n_eval==ne.and.me%n_categories==j,'evaluation dimensions')
            call check(all(me%regressor_index==cols).and.all(me%regressor_type==kinds),'variable metadata')
            if (ac==5) then
                allocate(eo(ne,r,j)); read(u,*) eo
                call check(.not.me%has_inference.and..not.allocated(me%margeff_cov),'at=all no inference')
                call compare(reshape(me%margeff_obs,[ne*d]),reshape(eo,[ne*d]),2.0e-7_dp,'observation effects')
                if (mc==1.or.mc==3) call check(maxval(abs(sum(me%margeff_obs,dim=3)))<1.0e-12_dp,'sum to zero')
                deallocate(eo)
            else
                allocate(effects(r,j),jac(d,m),cv(d,d),se(r,j),z(r,j),pv(r,j),lo(r,j),hi(r,j))
                read(u,*) effects
                read(u,*) jac
                read(u,*) cv
                read(u,*) se
                read(u,*) z
                read(u,*) pv
                read(u,*) lo
                read(u,*) hi
                call check(me%has_inference,'inference available')
                call compare(reshape(me%margeff,[d]),reshape(effects,[d]),2.0e-7_dp,'effects')
                call compare(reshape(me%jacobian,[d*m]),reshape(jac,[d*m]),2.0e-7_dp,'analytic Jacobian')
                call compare(reshape(me%margeff_cov,[d*d]),reshape(cv,[d*d]),2.0e-7_dp,'delta covariance')
                call compare(reshape(me%margeff_se,[d]),reshape(se,[d]),2.0e-7_dp,'SE')
                call compare(reshape(me%zvalues,[d]),reshape(z,[d]),3.0e-6_dp,'z statistics')
                call compare(reshape(me%pvalues,[d]),reshape(pv,[d]),3.0e-6_dp,'p values')
                call compare(reshape(me%lower,[d]),reshape(lo,[d]),2.0e-7_dp,'lower confidence limits')
                call compare(reshape(me%upper,[d]),reshape(hi,[d]),2.0e-7_dp,'upper confidence limits')
                if (mc==1.or.mc==3) then
                    call check(maxval(abs(sum(me%margeff,dim=2)))<1.0e-12_dp,'zero-sum effects')
                    do i=1,r
                        call check(maxval(abs(sum(me%jacobian(i:d:r,:),dim=1)))<1.0e-12_dp,'zero-sum Jacobian')
                    end do
                end if
                deallocate(effects,jac,cv,se,z,pv,lo,hi)
            end if
            ncase_total=ncase_total+1
            deallocate(cols,kinds)
        end do
        ! Check explicit-design API and observation order invariance.
        me=fit%get_margeff(dummy=.true.,count=.true.)
        other=mnlogit_marginal_effects(fit,x=raw(n:1:-1,:),dummy=.true.,count=.true.)
        d=size(me%margeff)
        call check(other%status==0,'reversed design')
        call compare(reshape(me%margeff,[d]),reshape(other%margeff,[d]),1.0e-13_dp,'permutation invariance')
        call compare(reshape(me%jacobian,[d*m]),reshape(other%jacobian,[d*m]),1.0e-13_dp,'Jacobian invariance')
        if (ds==1) then
            pen=mnlogit_fit_regularized(y,raw,alpha=0.01_dp,l1_wt=0.0_dp,add_intercept=added==1)
            call check(pen%status==0,'ridge fit')
            me=pen%get_margeff()
            call check(me%status==0.and..not.me%has_inference,'point-only ridge margins')
            call check(allocated(me%jacobian).and..not.allocated(me%margeff_cov),'no naive covariance')
            pen=mnlogit_fit_regularized(y,raw,alpha=0.01_dp,l1_wt=1.0_dp,add_intercept=added==1,refit=.true.)
            call check(pen%status==0,'LASSO refit')
            me=pen%get_margeff()
            call check(me%status==0.and.me%has_inference,'selected-model delta inference')
        end if
        print '(a,i0,a,i0,a)', 'Dataset ',ds,': ',ncases,' cases passed'
        deallocate(y,x,raw,beta,vc)
    end do
    close(u)
    ! Tail evaluation: p(reference) underflows, but its log derivative is finite.
    manual%status=0
    manual%params=reshape([1000.0_dp,2.0_dp,-1000.0_dp,-1.0_dp],[2,2])
    manual%exog=reshape([2.0_dp,2.0_dp,-1.0_dp,1.0_dp],[2,2])
    me=manual%get_margeff(at='zero',method='eydx')
    call check(me%status==0,'extreme log probability effects')
    call compare(me%margeff(1,:),[-2.0_dp,0.0_dp,-3.0_dp],1.0e-14_dp,'finite underflow-tail elasticities')
    me=manual%get_margeff(at='zero',method='dydx')
    call check(me%status==0,'extreme probabilities')
    call compare(me%margeff(1,:),[0.0_dp,0.0_dp,0.0_dp],1.0e-14_dp,'underflow probability derivatives')
    ! A non-unit intercept must be preserved for at=zero.
    manual%params=reshape([0.4_dp,0.7_dp],[2,1])
    me=manual%get_margeff(at='zero')
    call compare(me%margeff(1,:),[-1.0_dp,1.0_dp]*0.7_dp*exp(-0.8_dp)/(1.0_dp+exp(-0.8_dp))**2, &
        1.0e-14_dp,'nonunit constant')
    me=manual%get_margeff(at='bogus'); call check(me%status/=0,'invalid at')
    me=manual%get_margeff(method='bad'); call check(me%status/=0,'invalid transform')
    me=manual%get_margeff(at='median',dummy=.true.); call check(me%status/=0,'discrete at median')
    me=manual%get_margeff(method='eyex',count=.true.); call check(me%status/=0,'discrete elasticity')
    me=manual%get_margeff(alpha=0.0_dp); call check(me%status/=0,'invalid alpha')
    me=manual%get_margeff(x=reshape([1.0_dp,2.0_dp],[2,1])); call check(me%status/=0,'bad shape')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    me=manual%get_margeff(atexog=reshape([2.0_dp,nan],[1,2])); call check(me%status/=0,'nonfinite design')
    me=manual%get_margeff(x=reshape([2.0_dp,2.0_dp,0.0_dp,0.0_dp],[2,2]))
    call check(me%status/=0,'constant-only design')
    manual%cov_params=reshape([-1.0_dp,0.0_dp,0.0_dp,-1.0_dp],[2,2])
    me=manual%get_margeff(); call check(me%status/=0,'negative variance rejected')
    print '(a,i0,a,i0,a,es13.5)', 'PASS: ',ncase_total,' reference cases; ',checks,' checks; max scaled error ',maxerr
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
    subroutine compare(a,b,tol,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        integer :: q
        call check(size(a)==size(b),'comparison shapes')
        do q=1,size(a)
            if (ieee_is_nan(b(q))) then
                call check(ieee_is_nan(a(q)),label//' NaN')
                cycle
            end if
            call check(ieee_is_finite(a(q)),label//' finite')
            err=abs(a(q)-b(q))/(1.0_dp+abs(b(q)))
            maxerr=max(maxerr,err)
            if (err>tol) then
                print *, label,' index ',q,' got ',a(q),' expected ',b(q),' error ',err
                call check(.false.,label)
            end if
            checks=checks+1
        end do
    end subroutine compare
end program test_mnlogit_marginal_effects
