! SPDX-License-Identifier: MIT
program test_process_regression_fit
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_process_regression, only : process_mle_fit,process_mle_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ncase,icase,n,km,ks,ku,kn,i,k,passes
    real(dp) :: ref_ll,err
    real(dp), allocatable :: y(:),time(:),xm(:,:),xs(:,:),xu(:,:),xn(:,:),ref_params(:),ref_score(:)
    integer, allocatable :: groups(:)
    type(process_mle_results) :: fit
    character(len=512) :: file
    file='test/fixtures/process_mle_fit_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,file)
    open(newunit=unit,file=trim(file),status='old',action='read')
    read(unit,*) ncase
    passes=0
    do icase=1,ncase
        read(unit,*) n,km,ks,ku,kn
        k=km+ks+ku+kn
        allocate(y(n),time(n),groups(n),xm(n,km),xs(n,ks),xu(n,ku),xn(n,kn), &
            ref_params(k),ref_score(k))
        do i=1,n
            read(unit,*) y(i),time(i),groups(i),xm(i,:),xs(i,:),xu(i,:),xn(i,:)
        end do
        read(unit,*) ref_ll
        read(unit,*) ref_params
        read(unit,*) ref_score
        if (kn>0) then
            fit=process_mle_fit(y,xm,xs,xu,time,groups,x_noise=xn, maxiter=600,gtol=2.0e-6_dp)
        else
            fit=process_mle_fit(y,xm,xs,xu,time,groups,maxiter=600,gtol=2.0e-6_dp)
        end if
        if (.not.allocated(fit%params)) then
            write(*,'(a,i0,2a)') 'Fit case ',icase,': ',trim(fit%message)
            error stop 1
        end if
        err=abs(fit%llf-ref_ll)
        if (err>1.0e-4_dp*max(1.0_dp,abs(ref_ll))) then
            write(*,*) 'Fitted log likelihood differs case=',icase,fit%llf,ref_ll,fit%message
            error stop 1
        end if
        if (maxval(abs(fit%params-ref_params))>2.5e-2_dp) then
            write(*,*) 'Fitted params differ case=',icase,fit%params,ref_params
            error stop 1
        end if
        passes=passes+1
        write(*,'(a,i0,a,f14.7,a,i0,2a)') 'PASS fit ',icase,' llf=',fit%llf, &
            ' iter=',fit%iterations,' ',trim(fit%message)
        deallocate(y,time,groups,xm,xs,xu,xn,ref_params,ref_score)
    end do
    close(unit)
    block
        real(dp) :: ysmall(6),badmean(5,1),goodmean(6,1),ones(6,1),time(6)
        integer :: labels(6)
        ysmall=1.0_dp;badmean=1.0_dp;goodmean=1.0_dp;ones=1.0_dp
        time=[0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,2.0_dp]
        labels=[1,1,1,2,2,2]
        fit=process_mle_fit(ysmall,badmean,ones,ones,time,labels)
        if (fit%status==0) error stop 'Nonconforming mean design accepted'
        fit=process_mle_fit(ysmall,goodmean,ones,ones,time,labels(1:5))
        if (fit%status==0) error stop 'Nonconforming group vector accepted'
        fit=process_mle_fit(ysmall,goodmean,ones,ones,time,labels,x_noise=ones(1:5,:))
        if (fit%status==0) error stop 'Nonconforming observation-noise design accepted'
    end block
    write(*,'(a,i0)') 'PASS ProcessMLE fit reference cases=',passes
end program test_process_regression_fit
