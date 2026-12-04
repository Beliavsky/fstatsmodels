! SPDX-License-Identifier: MIT
program test_rlm_det_smm
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_resistant_linear_model, only: rlm_det_smm, rlm_det_smm_results
    use statsmodels_robust_covariance, only: detcov_success, detcov_invalid, detcov_singular
    use scifort_normal, only: normal_ppf
    implicit none
    type(rlm_det_smm_results) :: fit,again
    real(dp), allocatable :: x(:,:),y(:),extra(:,:),ini(:),cs(:),fixed(:),adapt(:),beta(:),r(:),w(:), &
        cov(:,:),z(:),pv(:),big(:,:),bigy(:)
    integer, allocatable :: cols(:)
    integer :: u,nc,i,n,p,h,mi,ms,incl,ncol,ne,explicit,limit,j,k,checks,fail,selected
    real(dp) :: c,c_s,s0,sa,fi,fc,ai,ac,used,s,b,tol,eff,ys,initial_loss,loss,maxerr,nan
    logical :: binding
    checks=0; fail=0; maxerr=0.0_dp; selected=0
    open(newunit=u,file='test/data/rlm_det_smm_reference.txt',status='old',action='read')
    read(u,*) nc
    do i=1,nc
        read(u,*) n,p,h,mi,ms,incl,ncol,ne,explicit,limit,b,tol,eff
        allocate(x(n,p),y(n),extra(p,ne),cols(ncol),ini(p),cs(p),fixed(p),adapt(p),beta(p), &
            r(n),w(n),cov(p,p),z(p),pv(p))
        read(u,*) x
        read(u,*) y
        if (ncol>0) read(u,*) cols
        if (ne>0) read(u,*) extra
        read(u,*) c
        read(u,*) c_s
        read(u,*) ini
        read(u,*) s0
        ys=maxval(abs(y)); cs=ys/maxval(abs(x),dim=1)
        do j=1,2
            binding=j==1
            read(u,*) fixed
            read(u,*) adapt
            read(u,*) sa
            read(u,*) fi
            read(u,*) fc
            read(u,*) ai
            read(u,*) ac
            read(u,*) used
            read(u,*) beta
            read(u,*) s
            read(u,*) r
            read(u,*) w
            read(u,*) cov
            read(u,*) z
            read(u,*) pv
            read(u,*) initial_loss
            read(u,*) loss
            if (explicit==1) then
                fit=rlm_det_smm(y,x,efficiency=eff,breakdown_point=b,scale_binding=binding, &
                    maxiter=limit,tol=tol,start_params=ini*cs,start_scale=s0*ys)
            else
                fit=rlm_det_smm(y,x,efficiency=eff,breakdown_point=b,scale_binding=binding,h=h, &
                    maxiter=limit,tol=tol,s_maxiter=mi,s_maxiter_step=ms,col_indices=cols, &
                    include_endog=incl==1,start_params_extra=extra)
            end if
            call require(fit%status==detcov_success,'status')
            if (fit%status/=detcov_success) then
                print *,i,j,trim(fit%message)
                cycle
            end if
            call compare([fit%tuning/c,fit%scale_tuning/c_s],[1.0_dp,1.0_dp],'tuning')
            call compare([fit%efficiency],[eff],'efficiency')
            call require(allocated(fit%initial).eqv.(explicit==0),'initial allocation')
            if (allocated(fit%initial)) call require(fit%initial%status==0,'initial status')
            call compare(fit%start_params/cs,ini,'start params')
            call compare([fit%start_scale/ys],[s0],'start scale')
            call compare(fit%fixed_params/cs,fixed,'fixed params')
            call require(fit%fixed_iterations==nint(fi),'fixed iterations')
            call require(fit%fixed_converged.eqv.(fc>0.5_dp),'fixed convergence')
            call require(fit%adaptive_attempted.eqv.(.not.binding),'adaptive attempted')
            if (.not.binding) then
                call require(fit%adaptive_valid,'adaptive valid')
                if (fit%adaptive_valid) then
                    call compare(fit%adaptive_params/cs,adapt,'adaptive params')
                    call compare([fit%adaptive_scale/ys],[sa],'adaptive scale')
                    call require(fit%adaptive_iterations==nint(ai),'adaptive iterations')
                    call require(fit%adaptive_converged.eqv.(ac>0.5_dp),'adaptive convergence')
                end if
            end if
            call require(fit%used_adaptive.eqv.(used>0.5_dp),'selected branch')
            call require(fit%converged.eqv.(merge(ac,fc,used>0.5_dp)>0.5_dp),'selected convergence')
            call require(fit%iterations==nint(merge(ai,fi,used>0.5_dp)),'selected iterations')
            if (fit%used_adaptive) then
                selected=selected+1
                call require(fit%scale<fit%start_scale,'adaptive scale decreases')
                call compare([sum(1.0_dp-(1.0_dp-min((fit%resid/fit%scale/c_s)**2,1.0_dp))**3)/n], &
                    [b],'S-scale equation')
            else
                call require(fit%scale==fit%start_scale,'exactly fixed scale')
                call require(fit%rho_mean<=fit%initial_rho_mean+1.0e-12_dp,'fixed objective descent')
            end if
            call compare([fit%scale/ys],[s],'scale')
            call compare(fit%params/cs,beta,'params')
            call compare(fit%resid/ys,r,'residuals')
            call compare(fit%fittedvalues/ys,y/ys-r,'fitted values')
            call compare(fit%predict(x)/ys,y/ys-r,'predict')
            call compare(fit%weights,w,'weights')
            call compare([fit%rho_mean,fit%initial_rho_mean],[loss,initial_loss],'objectives')
            call require(fit%inference_valid,'inference')
            call compare(reshape(fit%cov_params/spread(cs,2,p)/spread(cs,1,p),[p*p]), &
                reshape(cov,[p*p]),'H1 covariance')
            call compare(fit%zvalues,z,'zvalues')
            call compare(fit%pvalues,pv,'pvalues')
        end do
        deallocate(x,y,extra,cols,ini,cs,fixed,adapt,beta,r,w,cov,z,pv)
    end do
    close(u)
    ! Invalid inputs, supplied starts, and adaptive failure with a valid fixed fit.
    allocate(x(101,2),y(101))
    do i=1,101
        x(i,1)=sin(real(i,dp)); x(i,2)=2.0_dp
        y(i)=0.3_dp+1.5_dp*x(i,1)+0.2_dp*cos(1.7_dp*i)
    end do
    y(:10)=y(:10)+20.0_dp
    fit=rlm_det_smm(y,x,scale_binding=.true.)
    again=rlm_det_smm(y,x(:,[2,1]),scale_binding=.true.)
    call require(fit%status==0.and.again%status==0,'constant column permutation')
    if (fit%status==0.and.again%status==0) then
        call compare(fit%params,again%params([2,1]),'column invariance')
        call require(all(fit%weights(:10)==0.0_dp),'outlier rejection')
    end if
    again=rlm_det_smm(y,x,efficiency=0.5_dp)
    call require(again%status==detcov_invalid,'invalid efficiency')
    again=rlm_det_smm(y,x,start_scale=1.0_dp)
    call require(again%status==detcov_invalid,'missing coefficients')
    again=rlm_det_smm(y,x,start_params=[1.0_dp,0.0_dp])
    call require(again%status==detcov_invalid,'missing scale')
    again=rlm_det_smm(y,x,start_params=[1.0_dp],start_scale=1.0_dp)
    call require(again%status==detcov_invalid,'wrong coefficient size')
    again=rlm_det_smm(y,x,start_params=[1.0_dp,0.0_dp],start_scale=0.0_dp)
    call require(again%status==detcov_invalid,'zero supplied scale')
    again=rlm_det_smm(y,x(:,[1,1]))
    call require(again%status==detcov_singular,'singular design')
    again=rlm_det_smm(y,x,breakdown_point=0.6_dp)
    call require(again%status==detcov_invalid,'invalid breakdown')
    y=1.0_dp+3.0_dp*x(:,1)
    again=rlm_det_smm(y,x)
    call require(again%status==detcov_singular,'exact S fit')
    again=rlm_det_smm(y,x,start_params=[3.0_dp,0.5_dp],start_scale=1.0_dp)
    call require(again%status==0,'fixed valid even if adaptive impossible')
    if (again%status==0) then
        call require(again%adaptive_attempted.and..not.again%adaptive_valid,'adaptive exact fit failure')
        call require(.not.again%used_adaptive,'fallback to fixed')
        call compare(again%params,[3.0_dp,0.5_dp],'exact coefficients')
    end if
    nan=ieee_value(0.0_dp,ieee_quiet_nan); y(1)=nan
    again=rlm_det_smm(y,x)
    call require(again%status==detcov_invalid,'nonfinite response')
    deallocate(x,y)
    ! Large intercept-only sample.
    n=100000; allocate(big(n,1),bigy(n)); big=1.0_dp
    do k=1,n/2
        bigy(2*k-1)=normal_ppf((real(k,dp)-0.5_dp)/n); bigy(2*k)=-bigy(2*k-1)
    end do
    bigy=bigy+2.0_dp
    bigy(1:999:2)=bigy(1:999:2)-100.0_dp
    bigy(2:1000:2)=bigy(2:1000:2)+100.0_dp
    fit=rlm_det_smm(bigy,big,scale_binding=.true.)
    call require(fit%status==0,'large sample')
    if (fit%status==0) then
        call require(abs(fit%params(1)-2.0_dp)<0.02_dp,'large sample location')
        call require(all(fit%weights(:1000)==0.0_dp),'large sample outliers')
        call require(fit%scale==fit%start_scale,'large sample fixed scale')
    end if
    print '(a,i0,a,i0,a,i0,a,i0,a,es14.6)', 'RLMDetSMM: ',nc,' datasets; ',selected,' adaptive selections; ', &
        checks,' checks; ',fail,' failures; maximum scaled error ',maxerr
    if (fail>0) error stop 'RLMDetSMM checks failed'
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=30) print *, 'FAIL ',i,' ',trim(label)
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
