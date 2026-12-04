! SPDX-License-Identifier: MIT
program test_detmm
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_robust_covariance, only: cov_det_mm, cov_det_mm_results, cov_det_s, cov_det_s_results, &
        detmm_tuning, detmm_location_efficiency, detcov_success, detcov_invalid, detcov_singular
    implicit none
    type(cov_det_mm_results) :: fit, again
    type(cov_det_s_results) :: initial
    real(dp), allocatable :: x(:,:), m(:), shape(:,:), cov(:,:), d(:), w(:), big(:), sc(:,:)
    real(dp) :: b,tol,c,eff,actual_eff,s,loss0,loss1,it,conv,err,maxerr,nan,tun_err
    integer :: u,nt,nc,k,n,p,hs,mi,ms,limit,custom,i,checks,fail
    checks=0; fail=0; maxerr=0.0_dp; tun_err=0.0_dp
    open(newunit=u,file='test/data/detmm_reference.txt',status='old',action='read')
    read(u,*) nt
    do k=1,nt
        read(u,*) p,eff,c
        call compare([detmm_location_efficiency(p,c)],[eff],'reference cutoff efficiency')
        call compare([detmm_tuning(p,eff)/c],[1.0_dp],'numerical cutoff')
        tun_err=max(tun_err,abs(detmm_tuning(p,eff)/c-1.0_dp))
        call compare([detmm_location_efficiency(p,detmm_tuning(p,eff))],[eff],'achieved efficiency')
    end do
    read(u,*) nc
    do k=1,nc
        read(u,*) n,p,hs,mi,ms,limit,custom,b,tol,eff
        allocate(x(n,p),m(p),shape(p,p),cov(p,p),d(n),w(n),sc(p,p))
        read(u,*) x
        read(u,*) c
        read(u,*) actual_eff
        read(u,*) s
        read(u,*) m
        read(u,*) shape
        read(u,*) cov
        read(u,*) d
        read(u,*) w
        read(u,*) loss0
        read(u,*) loss1
        read(u,*) it
        read(u,*) conv
        if (custom==1) then
            fit=cov_det_mm(x,breakdown_point=b,tuning=c,efficiency=-1.0_dp,maxiter=limit, &
                tol=tol,h_start=hs,s_maxiter=mi,s_maxiter_step=ms)
        else
            fit=cov_det_mm(x,breakdown_point=b,efficiency=eff,maxiter=limit, &
                tol=tol,h_start=hs,s_maxiter=mi,s_maxiter_step=ms)
        end if
        call require(fit%status==detcov_success,'fit status')
        if (fit%status/=detcov_success) then
            print *,trim(fit%message)
        else
            sc=spread(fit%initial%tscale,1,p)*spread(fit%initial%tscale,2,p)
            call compare([fit%tuning/c],[1.0_dp],'tuning')
            call compare([fit%efficiency],[actual_eff],'efficiency')
            call compare([fit%scale/s],[1.0_dp],'scale')
            call require(fit%scale==fit%initial%scale,'fixed scale exactly')
            call compare((fit%mean-m)/fit%initial%tscale,spread(0.0_dp,1,p),'mean')
            call compare(reshape(fit%shape,[p*p]),reshape(shape,[p*p]),'shape')
            call compare(reshape((fit%cov-cov)/sc,[p*p]),spread(0.0_dp,1,p*p),'covariance')
            call compare(fit%mahalanobis,d,'distance')
            call compare(fit%weights,w,'weights')
            call compare([fit%initial_rho_mean,fit%rho_mean],[loss0,loss1],'objective')
            call require(fit%rho_mean<=fit%initial_rho_mean+1.0e-12_dp,'nonincreasing objective')
            call require(fit%iterations==nint(it),'iteration count')
            call require(fit%converged.eqv.(nint(conv)==1),'convergence flag')
            call compare(reshape((fit%shape*fit%scale**2-fit%cov)/sc,[p*p]), &
                spread(0.0_dp,1,p*p),'shape scale identity')
            if (p==1) then
                again=cov_det_mm(x(:,1),breakdown_point=b,tuning=fit%tuning,maxiter=limit, &
                    tol=tol,h_start=hs,s_maxiter=mi,s_maxiter_step=ms)
                call require(again%status==detcov_success,'vector status')
                if (again%status==detcov_success) then
                    call compare(again%mean/fit%initial%tscale,fit%mean/fit%initial%tscale,'vector mean')
                    call compare(again%weights,fit%weights,'vector weights')
                end if
            end if
        end if
        deallocate(x,m,shape,cov,d,w,sc)
    end do
    close(u)
    k=nc+1
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    call require(.not.ieee_is_finite(detmm_tuning(0,0.95_dp)),'invalid dimension')
    call require(.not.ieee_is_finite(detmm_tuning(2,1.0_dp)),'invalid target')
    call require(.not.ieee_is_finite(detmm_tuning(2,nan)),'nan target')
    call require(.not.ieee_is_finite(detmm_location_efficiency(2,-1.0_dp)),'invalid cutoff')
    fit=cov_det_mm([1.0_dp,2.0_dp,3.0_dp],efficiency=0.5_dp)
    call require(fit%status==detcov_invalid,'out of supported efficiency range')
    fit=cov_det_mm([1.0_dp,2.0_dp,3.0_dp],tuning=0.0_dp)
    call require(fit%status==detcov_invalid,'zero tuning')
    fit=cov_det_mm([1.0_dp,2.0_dp,3.0_dp],maxiter=0)
    call require(fit%status==detcov_invalid,'invalid iterations')
    fit=cov_det_mm([1.0_dp,2.0_dp,3.0_dp],breakdown_point=0.6_dp)
    call require(fit%status==detcov_invalid,'S stage invalid breakdown')
    fit=cov_det_mm([1.0_dp,1.0_dp,1.0_dp])
    call require(fit%status==detcov_singular,'constant')
    fit=cov_det_mm([1.0_dp,2.0_dp,nan])
    call require(fit%status==detcov_invalid,'nan data')
    allocate(x(20,2))
    x(:,1)=[(real(i,dp),i=1,20)]; x(:,2)=2*x(:,1)
    fit=cov_det_mm(x)
    call require(fit%status==detcov_singular,'collinear data')
    deallocate(x)
    n=100000; allocate(big(n))
    do i=1,n
        big(i)=real(i,dp)/n-0.5_dp
    end do
    big(90001:)=big(90001:)+20.0_dp
    fit=cov_det_mm(big)
    call require(fit%status==detcov_success,'large vector')
    if (fit%status==detcov_success) then
        call require(all(fit%weights(90001:)==0.0_dp),'large vector outliers')
        call require(fit%converged,'large vector convergence')
        call require(fit%scale==fit%initial%scale,'large vector fixed scale')
        call require(fit%rho_mean<=fit%initial_rho_mean+1.0e-12_dp,'large vector objective')
        initial=cov_det_s(big)
        call require(initial%status==detcov_success,'standalone S fit')
        if (initial%status==detcov_success) then
            call compare([initial%scale/fit%scale],[1.0_dp],'standalone S scale')
            call compare(initial%mean,fit%initial%mean,'standalone S location')
        end if
    end if
    print *, 'DetMM tuning cases',nt,'datasets',nc,'checks',checks,'failures',fail
    print *, 'maximum scaled error',maxerr,'maximum tuning relative error',tun_err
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
