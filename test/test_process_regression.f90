! SPDX-License-Identifier: MIT
program test_process_regression
    !! ProcessMLE Python reference vectors and independent gradient checks.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_process_regression, only : process_gaussian_covariance, &
        process_mle_evaluate, process_mle_score, process_mle_loglike, process_mle_fit, &
        process_mle_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ncase,icase,n,km,ks,ku,kn,i,j,k,ncov,info,checks,failed
    real(dp) :: ll,ref_ll,err,max_err,h,lplus,lminus
    real(dp), allocatable :: y(:),time(:),xm(:,:),xs(:,:),xu(:,:),xn(:,:),params(:), &
        grad(:),reference_grad(:),c(:,:),ref_c(:,:), pplus(:),pminus(:)
    integer, allocatable :: groups(:)
    character(len=512) :: file
    checks=0
    failed=0
    max_err=0.0_dp
    file='test/fixtures/process_mle_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,file)
    open(newunit=unit,file=trim(file),status='old',action='read')
    read(unit,*) ncase
    do icase=1,ncase
        read(unit,*) n,km,ks,ku,kn
        allocate(y(n),time(n),groups(n),xm(n,km),xs(n,ks),xu(n,ku),xn(n,kn))
        k=km+ks+ku+kn
        allocate(params(k),grad(k),reference_grad(k),pplus(k),pminus(k))
        do i=1,n
            read(unit,*) y(i),time(i),groups(i),xm(i,:),xs(i,:),xu(i,:),xn(i,:)
        end do
        read(unit,*) params
        read(unit,*) ref_ll
        read(unit,*) reference_grad
        ncov=min(n,5)
        allocate(ref_c(ncov,ncov))
        do i=1,ncov
            read(unit,*) ref_c(i,:)
        end do
        if (kn>0) then
            call process_mle_evaluate(y,xm,xs,xu,time,groups,params,ll,grad,info,xn)
        else
            call process_mle_evaluate(y,xm,xs,xu,time,groups,params,ll,grad,info)
        end if
        if (info/=0) then
            write(*,*) 'Unexpected ProcessMLE failure on case ',icase,':',info
            error stop 1
        end if
        call compare('loglike',ll,ref_ll,2.0e-10_dp)
        do j=1,k
            call compare('score',grad(j),reference_grad(j),2.0e-9_dp)
        end do
        c=process_gaussian_covariance(time(1:ncov), &
            exp(matmul(xs(1:ncov,:),params(km+1:km+ks))), &
            exp(matmul(xu(1:ncov,:),params(km+ks+1:km+ks+ku))),info)
        if (info/=0) error stop 'Unexpected invalid kernel'
        do j=1,ncov
            do i=1,ncov
                call compare('covariance',c(i,j),ref_c(i,j),1.0e-12_dp)
            end do
        end do
        ! Finite differences against the independently implemented analytic score.
        if (icase<=40) then
            do j=1,k
                h=1.0e-6_dp*(1.0_dp+abs(params(j)))
                pplus=params; pminus=params
                pplus(j)=params(j)+h
                pminus(j)=params(j)-h
                if (kn>0) then
                    lplus=process_mle_loglike(y,xm,xs,xu,time,groups,pplus,xn,info)
                    if (info/=0) error stop 'Invalid plus step'
                    lminus=process_mle_loglike(y,xm,xs,xu,time,groups,pminus,xn,info)
                else
                    lplus=process_mle_loglike(y,xm,xs,xu,time,groups,pplus,status=info)
                    if (info/=0) error stop 'Invalid plus step'
                    lminus=process_mle_loglike(y,xm,xs,xu,time,groups,pminus,status=info)
                end if
                if (info/=0) error stop 'Invalid minus step'
                call compare('finite difference',grad(j),(lplus-lminus)/(2.0_dp*h),2.0e-5_dp)
            end do
        end if
        deallocate(y,time,groups,xm,xs,xu,xn,params,grad,reference_grad,pplus,pminus,ref_c,c)
    end do
    close(unit)
    block
        real(dp) :: t(2),s(2),sm(2)
        t=[0.0_dp,0.0_dp];s=1.0_dp;sm=0.5_dp
        c=process_gaussian_covariance(t,s,sm,info)
        if (info/=0) error stop 'Identical times have a valid covariance kernel'
        call compare('kernel symmetry',c(1,2),1.0_dp,1.0e-14_dp)
        sm(2)=-1.0_dp
        c=process_gaussian_covariance(t,s,sm,info)
        if (info==0) error stop 'Invalid smoothing parameter accepted'
    end block
    if (failed/=0) then
        write(*,*) 'ProcessMLE failed comparisons: ',failed,' of ',checks
        error stop 1
    end if
    write(*,'(a,i0,a,es12.4)') 'PASS ProcessMLE numerical comparisons=',checks, &
        ', maximum relative scaled discrepancy=',max_err
contains
    subroutine compare(label,actual,expected,tolerance)
        character(len=*),intent(in) :: label !! type of comparison
        real(dp),intent(in) :: actual !! tested value
        real(dp),intent(in) :: expected !! reference value
        real(dp),intent(in) :: tolerance !! acceptable scaled discrepancy
        real(dp) :: difference
        checks=checks+1
        if (.not.ieee_is_finite(actual)) then
            failed=failed+1
            if (failed<12) print *, 'Not finite',label,checks
            return
        end if
        difference=abs(actual-expected)/max(1.0_dp,abs(expected))
        max_err=max(max_err,difference)
        if (difference>tolerance) then
            failed=failed+1
            if (failed<12) print *, 'Mismatch',label,checks,actual,expected,difference
        end if
    end subroutine compare
end program test_process_regression
