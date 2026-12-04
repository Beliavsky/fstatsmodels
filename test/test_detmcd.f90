! SPDX-License-Identifier: MIT
program test_detmcd
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use statsmodels_robust_covariance, only: cov_det_mcd, cov_det_mcd_results, &
        detcov_success, detcov_invalid, detcov_singular, coef_normalize_cov_truncated
    implicit none
    type(cov_det_mcd_results) :: fit, again
    real(dp), allocatable :: x(:,:), m(:), c(:,:), m0(:), c0(:,:), d0(:), d(:), ldall(:), scale(:,:), big(:)
    integer, allocatable :: mask(:), sub(:)
    logical, allocatable :: chosen(:)
    integer :: u,nc,k,n,p,h,hs,rw,mi,ms,checks,fail,i,j,ns
    real(dp) :: beta,ld,err,maxerr,nan
    checks=0; fail=0; maxerr=0.0_dp
    open(newunit=u,file='test/data/detmcd_reference.txt',status='old',action='read')
    read(u,*) nc
    do k=1,nc
        read(u,*) n,p,h,hs,rw,beta,mi,ms
        ns=22; if (p==1) ns=2
        allocate(x(n,p),m(p),c(p,p),m0(p),c0(p,p),d0(n),d(n),mask(n),sub(n),ldall(ns),scale(p,p),chosen(n))
        read(u,*) x
        read(u,*) m
        read(u,*) c
        read(u,*) m0
        read(u,*) c0
        read(u,*) d0
        read(u,*) d
        read(u,*) mask
        read(u,*) ld
        read(u,*) ldall
        read(u,*) sub
        fit=cov_det_mcd(x,h=h,h_start=hs,reweight=rw==1,trim_frac=beta,maxiter=mi,maxiter_step=ms)
        call require(fit%status==detcov_success,'fit status')
        if (fit%status/=detcov_success) then
            print *, k,trim(fit%message)
        else
            scale=spread(fit%tscale,1,p)*spread(fit%tscale,2,p)
            call compare((fit%mean-m)/fit%tscale,spread(0.0_dp,1,p),'mean')
            call compare(reshape((fit%cov-c)/scale,[p*p]),spread(0.0_dp,1,p*p),'cov')
            call compare((fit%raw_mean-m0)/fit%tscale,spread(0.0_dp,1,p),'raw mean')
            call compare(reshape((fit%raw_cov-c0)/scale,[p*p]),spread(0.0_dp,1,p*p),'raw cov')
            call compare(fit%mahalanobis_raw,d0,'raw distance')
            call compare(fit%mahalanobis,d,'final distance')
            call compare([fit%logdet_subset],[ld],'logdet')
            call require(all(fit%inlier.eqv.(mask==1)),'reweight mask')
            chosen=.false.; chosen(fit%subset)=.true.
            call require(all(chosen.eqv.(sub==1)),'raw subset')
            call require(size(fit%subset)==h,'subset size')
            call require(fit%idx_best>=1.and.fit%idx_best<=ns,'best index')
            do i=1,ns
                call require(fit%start_valid(i).eqv.(ldall(i)<1.0e299_dp),'candidate validity')
                if (ldall(i)>1.0e299_dp.or..not.fit%start_valid(i)) cycle
                call compare([fit%logdet_all(i)],[ldall(i)],'candidate logdet')
            end do
            if (p==1) then
                again=cov_det_mcd(x(:,1),h=h,h_start=hs,reweight=rw==1,trim_frac=beta,maxiter=mi,maxiter_step=ms)
                call require(again%status==0,'vector status')
                call require(all(again%subset==fit%subset),'vector subset')
            end if
        end if
        deallocate(x,m,c,m0,c0,d0,d,mask,sub,ldall,scale,chosen)
    end do
    close(u)
    k=nc+1
    fit=cov_det_mcd([1.0_dp,2.0_dp,3.0_dp],h=1)
    call require(fit%status==detcov_invalid,'invalid h')
    fit=cov_det_mcd([1.0_dp,2.0_dp,3.0_dp],trim_frac=1.0_dp)
    call require(fit%status==detcov_invalid,'invalid trim')
    fit=cov_det_mcd([1.0_dp,1.0_dp,1.0_dp])
    call require(fit%status==detcov_singular,'constant')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=cov_det_mcd([1.0_dp,2.0_dp,nan])
    call require(fit%status==detcov_invalid,'nan input')
    allocate(x(20,2))
    x(:,1)=[(real(i,dp),i=1,20)]; x(:,2)=2.0_dp*x(:,1)
    fit=cov_det_mcd(x)
    call require(fit%status==detcov_singular,'collinear data')
    deallocate(x)
    allocate(x(20,2))
    x(:,1)=[(real(i,dp),i=1,20)]; x(:,2)=2.0_dp*x(:,1)
    x(16:,2)=x(16:,2)+[1.0_dp,-2.0_dp,3.0_dp,-4.0_dp,5.0_dp]
    fit=cov_det_mcd(x,h=12)
    call require(fit%status==detcov_singular,'exact-fit subset')
    deallocate(x)
    fit=cov_det_mcd([1.0_dp,2.0_dp],h=2,reweight=.false.)
    call require(fit%status==0,'two observations')
    if (fit%status==0) call compare([fit%cov(1,1)],[0.5_dp],'two-observation covariance')
    allocate(x(3,2))
    x(:,1)=[0.0_dp,1.0_dp,2.0_dp]; x(:,2)=[1.0_dp,4.0_dp,2.0_dp]
    fit=cov_det_mcd(x,h=3,reweight=.false.)
    call require(fit%status==0,'small full sample')
    if (fit%status==0) call compare([fit%cov(1,1),fit%cov(2,2),fit%cov(1,2)], &
        [1.0_dp,7.0_dp/3.0_dp,0.5_dp],'small full covariance')
    deallocate(x)
    call compare([coef_normalize_cov_truncated(1.0_dp,2)],[1.0_dp],'full fraction')
    ! Large one-dimensional case: a central interval plus distant outliers.
    n=100000
    allocate(big(n))
    do i=1,n
        big(i)=real(i,dp)/n
    end do
    big(n-9999:)=big(n-9999:)+100.0_dp
    fit=cov_det_mcd(big,h=80000,reweight=.false.)
    call require(fit%status==0,'large scalar status')
    if (fit%status==0) then
        call require(size(fit%subset)==80000,'large scalar size')
        call require(maxval(fit%subset)<=90000,'large scalar rejects distant outliers')
        call compare([fit%subset_cov(1,1)],[real(80000,dp)*80001.0_dp/(12.0_dp*n*n)],'large scalar variance')
    end if
    print *, 'DetMCD datasets',nc,'checks',checks,'failures',fail,'max scaled error',maxerr
    if (fail/=0) stop 1
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=40) print *, 'FAIL',k,' ',label
        end if
    end subroutine
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maxerr=max(maxerr,err); checks=checks+size(a)
        if (err>2.0e-9_dp.or..not.(err>=0.0_dp)) then
            fail=fail+1
            if (fail<=40) print *, 'FAIL',k,' ',label,' discrepancy ',err
        end if
    end subroutine
end program
