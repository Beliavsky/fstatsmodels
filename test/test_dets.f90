! SPDX-License-Identifier: MIT
program test_dets
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_robust_covariance, only: cov_det_s,cov_det_s_results,dets_tuning, &
        detcov_success,detcov_invalid,detcov_singular
    implicit none
    type(cov_det_s_results) :: fit, again
    real(dp), allocatable :: x(:,:),m(:),shape(:,:),c(:,:),d(:),w(:),sa(:),big(:),scale(:,:)
    real(dp) :: b,tol,tuning,s,err,maxerr,nan
    integer :: u,nc,k,n,p,hs,mi,ms,ns,i,j,checks,fail
    checks=0; fail=0; maxerr=0.0_dp
    open(newunit=u,file='test/data/dets_reference.txt',status='old',action='read')
    read(u,*) nc
    do k=1,nc
        read(u,*) n,p,hs,mi,ms,b,tol
        ns=22; if (p==1) ns=2
        allocate(x(n,p),m(p),shape(p,p),c(p,p),d(n),w(n),sa(ns),scale(p,p))
        read(u,*) x
        read(u,*) tuning
        read(u,*) s
        read(u,*) m
        read(u,*) shape
        read(u,*) c
        read(u,*) d
        read(u,*) sa
        read(u,*) w
        fit=cov_det_s(x,breakdown_point=b,h_start=hs,maxiter=mi,maxiter_step=ms,tol=tol)
        call require(fit%status==detcov_success,'fit status')
        if (fit%status/=detcov_success) then
            print *,k,trim(fit%message)
        else
            scale=spread(fit%tscale,1,p)*spread(fit%tscale,2,p)
            call compare([fit%tuning],[tuning],'tuning')
            call compare([fit%scale/s],[1.0_dp],'scale')
            call compare((fit%mean-m)/fit%tscale,spread(0.0_dp,1,p),'mean')
            call compare(reshape((fit%cov-c)/scale,[p*p]),spread(0.0_dp,1,p*p),'cov')
            call compare(reshape(fit%shape,[p*p]),reshape(shape,[p*p]),'shape')
            call compare(fit%mahalanobis,d,'distance')
            call compare(fit%weights,w,'weights')
            call compare([fit%rho_mean],[b],'scale equation')
            call compare(reshape((fit%shape*fit%scale**2-fit%cov)/scale,[p*p]), &
                spread(0.0_dp,1,p*p),'shape scale covariance identity')
            do i=1,ns
                call require(fit%start_valid(i).eqv.(sa(i)<1.0e299_dp),'candidate validity')
                if (.not.fit%start_valid(i).or.sa(i)>1.0e299_dp) cycle
                call compare([fit%scale_all(i)/sa(i)],[1.0_dp],'candidate scale')
            end do
            if (p==1) then
                again=cov_det_s(x(:,1),breakdown_point=b,h_start=hs,maxiter=mi,maxiter_step=ms,tol=tol)
                call require(again%status==detcov_success,'vector status')
                if (again%status==detcov_success) call compare([again%scale/fit%scale],[1.0_dp],'vector scale')
            end if
        end if
        deallocate(x,m,shape,c,d,w,sa,scale)
    end do
    close(u)
    k=nc+1
    fit=cov_det_s([1.0_dp,2.0_dp,3.0_dp],breakdown_point=0.6_dp)
    call require(fit%status==detcov_invalid,'invalid breakdown')
    fit=cov_det_s([1.0_dp,2.0_dp,3.0_dp],h_start=1)
    call require(fit%status==detcov_invalid,'invalid h')
    fit=cov_det_s([1.0_dp,1.0_dp,1.0_dp])
    call require(fit%status==detcov_singular,'constant')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=cov_det_s([1.0_dp,2.0_dp,nan])
    call require(fit%status==detcov_invalid,'nan input')
    call require(.not.ieee_is_finite(dets_tuning(0,0.5_dp)),'invalid tuning dimension')
    allocate(x(20,2))
    x(:,1)=[(real(i,dp),i=1,20)]; x(:,2)=2*x(:,1)
    fit=cov_det_s(x)
    call require(fit%status==detcov_singular,'collinear data')
    deallocate(x)
    n=100000; allocate(big(n))
    do i=1,n
        big(i)=real(i,dp)/n-0.5_dp
    end do
    big(90001:)=big(90001:)+20.0_dp
    fit=cov_det_s(big)
    call require(fit%status==detcov_success,'large vector')
    if (fit%status==detcov_success) then
        call require(all(fit%weights(90001:)==0.0_dp),'large vector outliers')
        call require(fit%converged,'large vector convergence')
        call compare([fit%rho_mean],[0.5_dp],'large vector scale equation')
    end if
    print *, 'DetS datasets',nc,'checks',checks,'failures',fail,'max scaled error',maxerr
    if (fail>0) error stop 1
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1; print *, 'FAIL case',k,trim(label)
        end if
    end subroutine
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: errs(size(a))
        errs=abs(a-b)/max(1.0_dp,abs(b)); checks=checks+size(a)
        err=maxval(errs); maxerr=max(maxerr,err)
        if (.not.all(ieee_is_finite(a)).or.err>3.0e-7_dp) then
            fail=fail+1; print *, 'FAIL case',k,trim(label),err
        end if
    end subroutine
end program
