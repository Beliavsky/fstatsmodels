! SPDX-License-Identifier: MIT
! Reference comparisons for statsmodels.tsa.filters.filtertools.
program test_filtertools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_filtertools, only : recursive_filter, convolution_filter, &
        miso_lfilter, miso_lfilter_result, miso_filter_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,io,ncase,c,n,m,k,p,with_init,side,mode,status,j,checks,fails
    real(dp) :: maxerr
    real(dp), allocatable :: x(:),a(:),init(:),expected(:),y(:), &
        xmat(:,:),wmat(:,:),ymat(:,:),emat(:,:),w(:),ar(:),ma(:,:),inp(:),input_ref(:), &
        init_matrix(:,:), rmat(:,:)
    type(miso_filter_results) :: res

    checks=0
    fails=0
    maxerr=0.0_dp
    open(newunit=unit,file='test/fixtures/filter_recursive_reference.dat',status='old',iostat=io)
    if (io/=0) error stop 'Missing recursive filter reference data'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) n,p,with_init
        allocate(x(n),a(p),expected(n))
        read(unit,*) x
        if (p>0) read(unit,*) a
        if (with_init/=0) then
            allocate(init(p))
            if (p>0) read(unit,*) init
        end if
        read(unit,*) expected
        if (with_init/=0) then
            y=recursive_filter(x,a,init=init,status=status)
        else
            y=recursive_filter(x,a,status=status)
        end if
        call check(status==0,'recursive status',c)
        call check(size(y)==n,'recursive size',c)
        if (size(y)==n) then
            do j=1,n
                call compare(y(j),expected(j),2.0e-11_dp,'recursive values',c)
            end do
        end if
        if (allocated(init)) deallocate(init)
        deallocate(x,a,expected,y)
    end do
    close(unit)

    open(newunit=unit,file='test/fixtures/filter_convolution_reference.dat',status='old',iostat=io)
    if (io/=0) error stop 'Missing convolution filter reference data'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) n,m,k,side,mode
        if (mode==0) then
            allocate(x(n),w(m),expected(n))
            read(unit,*) x
            read(unit,*) w
            read(unit,*) expected
            y=convolution_filter(x,w,nsides=side,status=status)
            call check(status==0,'convolution vector status',c)
            call check(size(y)==n,'convolution vector size',c)
            if (size(y)==n) then
                do j=1,n
                    call compare(y(j),expected(j),1.0e-11_dp,'convolution vector',c)
                end do
            end if
            deallocate(x,w,expected,y)
        else
            allocate(xmat(n,k),emat(n,k))
            read(unit,*) xmat
            if (mode==1) then
                allocate(w(m))
                read(unit,*) w
            else
                allocate(wmat(m,k))
                read(unit,*) wmat
            end if
            read(unit,*) emat
            if (mode==1) then
                ymat=convolution_filter(xmat,w,nsides=side,status=status)
            else
                ymat=convolution_filter(xmat,wmat,nsides=side,status=status)
            end if
            call check(status==0,'convolution matrix status',c)
            call check(size(ymat,1)==n .and. size(ymat,2)==k,'convolution matrix shape',c)
            if (size(ymat,1)==n .and. size(ymat,2)==k) then
                do p=1,k
                    do j=1,n
                        call compare(ymat(j,p),emat(j,p),1.0e-11_dp,'convolution matrix',c)
                    end do
                end do
            end if
            if (allocated(w)) deallocate(w)
            if (allocated(wmat)) deallocate(wmat)
            deallocate(xmat,emat,ymat)
        end if
    end do
    close(unit)

    open(newunit=unit,file='test/fixtures/filter_miso_reference.dat',status='old',iostat=io)
    if (io/=0) error stop 'Missing MISO filter reference data'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) n,k,m,p,with_init
        allocate(xmat(n,k),ma(m,k),ar(p),input_ref(n),expected(n))
        read(unit,*) xmat
        read(unit,*) ma
        read(unit,*) ar
        if (with_init/=0) then
            allocate(init(p-1))
            if (p>1) read(unit,*) init
        end if
        read(unit,*) input_ref
        read(unit,*) expected
        if (with_init/=0) then
            y=miso_lfilter(ar,ma,xmat,inp=inp,init=init,status=status)
        else
            y=miso_lfilter(ar,ma,xmat,inp=inp,status=status)
        end if
        call check(status==0,'MISO status',c)
        call check(size(y)==n .and. size(inp)==n,'MISO sizes',c)
        if (size(y)==n .and. size(inp)==n) then
            do j=1,n
                call compare(y(j),expected(j),4.0e-11_dp,'MISO output',c)
                call compare(inp(j),input_ref(j),4.0e-11_dp,'MISO input',c)
            end do
        end if
        if (mod(c,7)==0) then
            if (with_init/=0) then
                res=miso_lfilter_result(ar,ma,xmat,init=init)
            else
                res=miso_lfilter_result(ar,ma,xmat)
            end if
            call check(res%status==0,'MISO derived type status',c)
            if (res%status==0) then
                call check(size(res%values)==n .and. size(res%combined_input)==n, &
                    'MISO derived type dimensions',c)
                if (size(res%values)==n) then
                    do j=1,n
                        call compare(res%values(j),expected(j),4.0e-11_dp,'MISO derived type output',c)
                    end do
                end if
            end if
        end if
        if (allocated(init)) deallocate(init)
        deallocate(xmat,ma,ar,input_ref,expected,y,inp)
    end do
    close(unit)

    ! Structural tests and error handling.
    y=recursive_filter([1.0_dp,2.0_dp],[0.5_dp],init=[1.0_dp,2.0_dp],status=status)
    call check(status/=0 .and. size(y)==0,'invalid recursive init',0)
    y=recursive_filter([real(dp)::],[0.5_dp],status=status)
    call check(status/=0 .and. size(y)==0,'empty recursive input',0)
    y=convolution_filter([1.0_dp,2.0_dp],[1.0_dp,1.0_dp],nsides=3,status=status)
    call check(status/=0 .and. size(y)==0,'invalid convolution alignment',0)
    y=convolution_filter([1.0_dp],[1.0_dp,1.0_dp],status=status)
    call check(status/=0 .and. size(y)==0,'convolution kernel longer than input',0)
    ymat=convolution_filter(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[2,2]), &
        reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]),status=status)
    call check(status/=0 .and. size(ymat)==0,'convolution matrix shape mismatch',0)
    y=miso_lfilter([0.0_dp,0.2_dp],reshape([1.0_dp,2.0_dp],[1,2]), &
        reshape([1.0_dp,2.0_dp],[1,2]),status=status)
    call check(status/=0 .and. size(y)==0,'zero AR lag zero',0)
    y=miso_lfilter([1.0_dp],reshape([1.0_dp,2.0_dp],[1,2]), &
        reshape([1.0_dp,2.0_dp,3.0_dp],[1,3]),status=status)
    call check(status/=0 .and. size(y)==0,'MISO shape mismatch',0)
    y=recursive_filter([ieee_value(0.0_dp,ieee_quiet_nan)],[0.5_dp],status=status)
    call check(status/=0 .and. size(y)==0,'nonfinite recursive input',0)

    ! Matrix recursive-filter extension and initial-value alignment.
    allocate(xmat(3,2),init_matrix(2,2))
    xmat=reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp],[3,2])
    init_matrix=reshape([7.0_dp,8.0_dp,9.0_dp,10.0_dp],[2,2])
    rmat=recursive_filter(xmat,[0.2_dp,-0.3_dp],init=init_matrix,status=status)
    call check(status==0 .and. all(shape(rmat)==[3,2]),'recursive matrix interface',0)
    y=recursive_filter(xmat(:,1),[0.2_dp,-0.3_dp],init=init_matrix(:,1))
    call check(all(abs(rmat(:,1)-y)<2.0e-14_dp),'recursive matrix column 1',0)
    y=recursive_filter(xmat(:,2),[0.2_dp,-0.3_dp],init=init_matrix(:,2))
    call check(all(abs(rmat(:,2)-y)<2.0e-14_dp),'recursive matrix column 2',0)

    print '(a,i0,a,es13.5)', 'PASS filtertools checks=',checks, &
        ' maximum scaled error=',maxerr
    if (fails>0) then
        print '(a,i0)','FAILURES=',fails
        error stop 'filtertools reference regression failed'
    end if
contains
    subroutine check(ok,message,case_number)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        integer, intent(in) :: case_number
        checks=checks+1
        if (.not.ok) then
            fails=fails+1
            if (fails<18) print '(a,i0,2a)','FAIL case ',case_number,': ',message
        end if
    end subroutine check

    subroutine compare(actual,reference,tolerance,message,case_number)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: reference
        real(dp), intent(in) :: tolerance
        character(len=*), intent(in) :: message
        integer, intent(in) :: case_number
        real(dp) :: scaled
        if (ieee_is_nan(reference)) then
            call check(ieee_is_nan(actual),message,case_number)
        else if (ieee_is_nan(actual)) then
            call check(.false.,message,case_number)
        else
            scaled=abs(actual-reference)/(1.0_dp+abs(reference))
            maxerr=max(maxerr,scaled)
            call check(scaled<=tolerance,message,case_number)
        end if
    end subroutine compare
end program test_filtertools
