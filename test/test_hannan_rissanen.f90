! SPDX-License-Identifier: MIT
program test_hannan_rissanen
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : hannan_rissanen, hannan_rissanen_results
    implicit none
    integer, parameter :: dp=real64
    type(hannan_rissanen_results) :: fit
    real(dp), allocatable :: y(:), ar(:), ma(:), residuals(:)
    integer, allocatable :: ar_lags(:), ma_lags(:)
    integer :: u,ios,k,ncase,n,p,q,l,demean,unbiased,na,nm,nres,nchecks,i
    real(dp) :: expected_sigma2,max_error,err
    character(len=1) :: blank

    open(newunit=u,file='test/fixtures/hannan_rissanen_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing Hannan-Rissanen reference fixture (run from package root)'
    read(u,*) ncase
    nchecks=0
    max_error=0.0_dp
    do k=1,ncase
        read(u,*) n,p,q,l,demean,unbiased,na,nm,nres
        allocate(y(n),ar(p),ma(q),residuals(nres),ar_lags(na),ma_lags(nm))
        if (na>0) then
            read(u,*) ar_lags
        else
            read(u,'(a)') blank
        end if
        if (nm>0) then
            read(u,*) ma_lags
        else
            read(u,'(a)') blank
        end if
        read(u,*) y
        if (p>0) then
            read(u,*) ar
        else
            read(u,'(a)') blank
        end if
        if (q>0) then
            read(u,*) ma
        else
            read(u,'(a)') blank
        end if
        read(u,*) expected_sigma2
        read(u,*) residuals
        if (l<0 .and. unbiased<0) then
            fit=hannan_rissanen(y,p,q,demean=demean/=0,ar_lags=ar_lags,ma_lags=ma_lags)
        else if (l<0) then
            fit=hannan_rissanen(y,p,q,demean=demean/=0,unbiased=unbiased/=0, &
                ar_lags=ar_lags,ma_lags=ma_lags)
        else if (unbiased<0) then
            fit=hannan_rissanen(y,p,q,demean=demean/=0,initial_ar_order=l, &
                ar_lags=ar_lags,ma_lags=ma_lags)
        else
            fit=hannan_rissanen(y,p,q,demean=demean/=0,initial_ar_order=l, &
                unbiased=unbiased/=0,ar_lags=ar_lags,ma_lags=ma_lags)
        end if
        if (fit%status/=0) then
            print *, 'case',k,'(',p,',',q,') status',fit%status,trim(fit%message)
            error stop 'Hannan-Rissanen regression failed'
        end if
        call compare('AR',k,fit%ar,ar)
        call compare('MA',k,fit%ma,ma)
        call compare('residuals',k,fit%resid,residuals)
        err=abs(fit%sigma2-expected_sigma2)/max(1.0_dp,abs(expected_sigma2))
        max_error=max(max_error,err)
        if (err>5.0e-8_dp) then
            print *, 'case',k,'sigma2',fit%sigma2,expected_sigma2,err
            error stop 'Hannan-Rissanen sigma2 mismatch'
        end if
        nchecks=nchecks+1
        deallocate(y,ar,ma,residuals,ar_lags,ma_lags)
    end do
    close(u)
    fit=hannan_rissanen([1.0_dp,2.0_dp,3.0_dp],-1,2)
    if (fit%status==0) error stop 'Negative orders should fail'
    nchecks=nchecks+1
    fit=hannan_rissanen([1.0_dp,2.0_dp,3.0_dp,4.0_dp],2,0,ar_lags=[2,1])
    if (fit%status==0) error stop 'Unsorted lags should fail'
    nchecks=nchecks+1
    fit=hannan_rissanen([1.0_dp,2.0_dp,3.0_dp,4.0_dp],1,2,initial_ar_order=4)
    if (fit%status==0) error stop 'Long AR order cannot leave zero observations'
    nchecks=nchecks+1
    fit=hannan_rissanen([1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan),3.0_dp,4.0_dp],0,0)
    if (fit%status==0) error stop 'Nonfinite observations should fail'
    nchecks=nchecks+1
    print '(a,i0,a,i0,a,es12.4)', 'HANNAN_RISSANEN PASS: ',ncase, &
        ' reference samples; comparisons ',nchecks,' max scaled discrepancy ',max_error
contains
    subroutine compare(what,caseid,a,b)
        character(len=*), intent(in) :: what
        integer, intent(in) :: caseid
        real(dp), intent(in) :: a(:),b(:)
        integer :: j
        real(dp) :: deviation
        if (size(a)/=size(b)) then
            print *, 'case',caseid,what,'size mismatch',size(a),size(b)
            error stop 'Hannan-Rissanen shape mismatch'
        end if
        do j=1,size(a)
            deviation=abs(a(j)-b(j))/max(1.0_dp,abs(b(j)))
            max_error=max(max_error,deviation)
            nchecks=nchecks+1
            if (deviation>5.0e-8_dp) then
                print *, 'case',caseid,'field=',what,'entry',j,a(j),b(j),'relative',deviation
                error stop 'Hannan-Rissanen reference mismatch'
            end if
        end do
    end subroutine compare
end program test_hannan_rissanen
