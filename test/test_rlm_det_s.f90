! SPDX-License-Identifier: MIT
program test_rlm_det_s
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_resistant_linear_model, only: rlm_det_s, rlm_det_s_results
    use statsmodels_robust_covariance, only: detcov_success, detcov_invalid, detcov_singular
    use scifort_normal, only: normal_ppf
    implicit none
    type(rlm_det_s_results) :: fit,again
    real(dp), allocatable :: x(:,:),y(:),extra(:,:),beta(:),r(:),w(:),cov(:,:),z(:),pv(:),ss(:),cs(:), &
        big(:,:),bigy(:)
    integer, allocatable :: cols(:)
    integer :: u,nc,i,n,p,h,mi,ms,incl,ncol,ne,ns,j,checks,fail,k
    real(dp) :: c,s,b,tol,selected,conv,ys,err,maxerr,nan
    checks=0; fail=0; maxerr=0.0_dp
    open(newunit=u,file='test/data/rlm_det_s_reference.txt',status='old',action='read')
    read(u,*) nc
    do i=1,nc
        read(u,*) n,p,h,mi,ms,incl,ncol,ne,b,tol
        ns=ncol+incl
        if (ns==0) then
            ns=3
        else if (ns==1) then
            ns=2
        else
            ns=22
        end if
        ns=ns+ne
        allocate(x(n,p),y(n),extra(p,ne),cols(ncol),beta(p),r(n),w(n),cov(p,p),z(p),pv(p),ss(ns),cs(p))
        read(u,*) x
        read(u,*) y
        if (ncol>0) read(u,*) cols
        if (ne>0) read(u,*) extra
        read(u,*) c
        read(u,*) beta
        read(u,*) s
        read(u,*) r
        read(u,*) w
        read(u,*) cov
        read(u,*) z
        read(u,*) pv
        read(u,*) selected
        read(u,*) conv
        read(u,*) ss
        fit=rlm_det_s(y,x,breakdown_point=b,h=h,maxiter=mi,maxiter_step=ms,tol=tol, &
            col_indices=cols,include_endog=incl==1,start_params_extra=extra)
        call require(fit%status==detcov_success,'status')
        if (fit%status/=detcov_success) then
            print *,i,trim(fit%message)
        else
            ys=maxval(abs(y)); cs=ys/maxval(abs(x),dim=1)
            call compare([fit%tuning/c],[1.0_dp],'tuning')
            call compare([fit%scale/ys],[s],'scale')
            call compare(fit%params/cs,beta,'params')
            call compare(fit%resid/ys,r,'residuals')
            call compare(fit%fittedvalues/ys,y/ys-r,'fittedvalues')
            call compare(fit%predict(x)/ys,y/ys-r,'predict')
            call compare(fit%weights,w,'weights')
            call compare([fit%rho_mean],[b],'scale constraint')
            call require(fit%idx_best==nint(selected),'best start')
            call require(fit%converged.eqv.(conv>0.5_dp),'convergence')
            call require(fit%inference_valid,'H1 inference available')
            call compare(reshape(fit%cov_params/spread(cs,2,p)/spread(cs,1,p),[p*p]),reshape(cov,[p*p]),'H1 covariance')
            call compare(fit%zvalues,z,'zvalues')
            call compare(fit%pvalues,pv,'pvalues')
            call require(size(fit%scale_all)==ns,'candidate count')
            do j=1,ns
                call require(fit%start_valid(j).eqv.(ss(j)>0.0_dp),'candidate validity')
                if (fit%start_valid(j).and.ss(j)>0.0_dp) then
                    call compare([fit%scale_all(j)/ys],[ss(j)],'candidate scale')
                    call require(fit%scale_all(j)<=fit%start_scale(j)*(1.0_dp+1.0e-10_dp),'scale descent')
                end if
            end do
            call require(fit%scale<=fit%scale_all(fit%idx_best)*(1.0_dp+1.0e-10_dp),'final scale descent')
        end if
        deallocate(x,y,extra,cols,beta,r,w,cov,z,pv,ss,cs)
    end do
    close(u)
    ! Invariance to the position and value of a supplied constant column.
    allocate(x(101,2),y(101))
    do i=1,101
        x(i,1)=sin(real(i,dp)); x(i,2)=2.0_dp
        y(i)=0.3_dp+1.5_dp*x(i,1)+0.2_dp*cos(1.7_dp*i)
    end do
    y(:10)=y(:10)+20.0_dp
    fit=rlm_det_s(y,x)
    again=rlm_det_s(y,x(:,[2,1]))
    call require(fit%status==0.and.again%status==0,'constant column detection')
    if (fit%status==0.and.again%status==0) then
        call compare(fit%params,again%params([2,1]),'constant permutation')
        call require(all(fit%weights(:10)==0.0_dp),'outlier rejection')
    end if
    again=rlm_det_s(y,x,breakdown_point=0.6_dp)
    call require(again%status==detcov_invalid,'invalid breakdown')
    again=rlm_det_s(y,x,col_indices=[2])
    call require(again%status==detcov_invalid,'constant conditioning')
    again=rlm_det_s(y,x,col_indices=[1,1])
    call require(again%status==detcov_invalid,'duplicate conditioning')
    again=rlm_det_s(y,x,h=2)
    call require(again%status==detcov_invalid,'invalid h')
    again=rlm_det_s(y,x(:,[1,1]))
    call require(again%status==detcov_singular,'singular design')
    again=rlm_det_s(1.0_dp+3.0_dp*x(:,1),x)
    call require(again%status==detcov_singular,'exact fit')
    y=1.0_dp+3.0_dp*x(:,1); y(:20)=y(:20)+20.0_dp
    again=rlm_det_s(y,x,start_params_extra=reshape([3.0_dp,0.5_dp],[2,1]))
    call require(again%status==detcov_singular,'majority exact-fit subset')
    nan=ieee_value(0.0_dp,ieee_quiet_nan); y(1)=nan
    again=rlm_det_s(y,x)
    call require(again%status==detcov_invalid,'nonfinite response')
    deallocate(x,y)
    ! Large intercept-only dataset: symmetric pairs, fixed contamination.
    n=100000; allocate(big(n,1),bigy(n)); big=1.0_dp
    do k=1,n/2
        bigy(2*k-1)=normal_ppf((real(k,dp)-0.5_dp)/n); bigy(2*k)=-bigy(2*k-1)
    end do
    bigy=bigy+2.0_dp
    bigy(1:999:2)=bigy(1:999:2)-100.0_dp
    bigy(2:1000:2)=bigy(2:1000:2)+100.0_dp
    fit=rlm_det_s(bigy,big)
    call require(fit%status==0,'large sample')
    if (fit%status==0) then
        call require(abs(fit%params(1)-2.0_dp)<0.02_dp,'large sample location')
        call require(all(fit%weights(:1000)==0.0_dp),'large sample outliers')
        call compare([fit%rho_mean],[0.5_dp],'large scale constraint')
    end if
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'RLMDetS: ',nc,' datasets; ',checks,' checks; ',fail, &
        ' failures; maximum scaled error ',maxerr
    if (fail>0) error stop 'RLMDetS checks failed'
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=30) print *, 'FAIL ',i,trim(label)
        end if
    end subroutine
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        checks=checks+size(a)
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maxerr=max(maxerr,err)
        if (.not.all(ieee_is_finite(a)).or.err>5.0e-9_dp) then
            fail=fail+1
            if (fail<=30) print *, 'FAIL ',i,' ',trim(label),err
        end if
    end subroutine
end program
