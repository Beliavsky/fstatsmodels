! SPDX-License-Identifier: MIT
program test_fft_filtertools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : fftconvolve3, fftconvolveinv
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, count, case_id, rank, isc, mode_id, hn, hd, n1a, n1b, n2a, n2b, &
        n3a, n3b, noa, nob, status, checks, fail, direct_checks, j
    character(len=5) :: mode
    character(len=256) :: filename
    complex(dp), allocatable :: a1(:), b1(:), d1(:), expected1(:), actualc1(:)
    complex(dp), allocatable :: a2(:,:), b2(:,:), d2(:,:), expected2(:,:), actualc2(:,:)
    real(dp), allocatable :: actualr1(:), actualr2(:,:)
    real(dp) :: err, maxerr
    checks=0
    fail=0
    maxerr=0.0_dp
    direct_checks=0
    filename='test/fixtures/fft_filtertools_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old')
    read(unit,*) count
    do case_id=1,count
        read(unit,*) rank,isc,mode_id,hn,hd,n1a,n1b,n2a,n2b,n3a,n3b,noa,nob
        select case (mode_id)
        case (0)
            mode='full'
        case (1)
            mode='same'
        case (2)
            mode='valid'
        case default
            error stop 'invalid test fixture mode'
        end select
        if (rank==1) then
            call read_one(unit,n1a,isc,a1)
            call read_one(unit,n2a,isc,b1)
            call read_one(unit,n3a,isc,d1)
            call read_one(unit,noa,isc,expected1)
            if (isc==0) then
                if (hn==1 .and. hd==1) then
                    actualr1=fftconvolve3(real(a1,dp),real(b1,dp),real(d1,dp),mode=trim(mode),status=status)
                else if (hn==1) then
                    actualr1=fftconvolve3(real(a1,dp),in2=real(b1,dp),mode=trim(mode),status=status)
                else
                    actualr1=fftconvolve3(real(a1,dp),in3=real(d1,dp),mode=trim(mode),status=status)
                end if
                call check(status==0,'real 1D status')
                call check(size(actualr1)==noa,'real 1D size')
                if(size(actualr1)==noa) then
                    do j=1,noa
                        call compare(cmplx(actualr1(j),0.0_dp,kind=dp),expected1(j))
                    end do
                end if
                if (hd==1.and.hn==0) then
                    actualr1=fftconvolveinv(real(a1,dp),real(d1,dp),mode=trim(mode),status=status)
                    call check(status==0,'real inverse 1D status')
                    if(size(actualr1)==noa) then
                        do j=1,noa
                            call compare(cmplx(actualr1(j),0.0_dp,kind=dp),expected1(j))
                        end do
                    else
                        call check(.false.,'real inverse 1D size')
                    end if
                end if
            else
                if (hn==1 .and. hd==1) then
                    actualc1=fftconvolve3(a1,b1,d1,mode=trim(mode),status=status)
                else if (hn==1) then
                    actualc1=fftconvolve3(a1,in2=b1,mode=trim(mode),status=status)
                else
                    actualc1=fftconvolve3(a1,in3=d1,mode=trim(mode),status=status)
                end if
                call check(status==0,'complex 1D status')
                call check(size(actualc1)==noa,'complex 1D size')
                if(size(actualc1)==noa) then
                    do j=1,noa
                        call compare(actualc1(j),expected1(j))
                    end do
                end if
                if (hd==1.and.hn==0) then
                    actualc1=fftconvolveinv(a1,d1,mode=trim(mode),status=status)
                    call check(status==0,'complex inverse 1D status')
                    if(size(actualc1)==noa) then
                        do j=1,noa
                            call compare(actualc1(j),expected1(j))
                        end do
                    else
                        call check(.false.,'complex inverse 1D size')
                    end if
                end if
            end if
        else
            call read_two(unit,n1a,n1b,isc,a2)
            call read_two(unit,n2a,n2b,isc,b2)
            call read_two(unit,n3a,n3b,isc,d2)
            call read_two(unit,noa,nob,isc,expected2)
            if (isc==0) then
                if (hn==1 .and. hd==1) then
                    actualr2=fftconvolve3(real(a2,dp),real(b2,dp),real(d2,dp),mode=trim(mode),status=status)
                else if (hn==1) then
                    actualr2=fftconvolve3(real(a2,dp),in2=real(b2,dp),mode=trim(mode),status=status)
                else
                    actualr2=fftconvolve3(real(a2,dp),in3=real(d2,dp),mode=trim(mode),status=status)
                end if
                call check(status==0,'real 2D status')
                call check(all(shape(actualr2)==[noa,nob]),'real 2D size')
                if(all(shape(actualr2)==[noa,nob])) then
                    call compare_two(cmplx(actualr2,0.0_dp,kind=dp),expected2)
                end if
                if (hd==1.and.hn==0) then
                    actualr2=fftconvolveinv(real(a2,dp),real(d2,dp),mode=trim(mode),status=status)
                    call check(status==0,'real inverse 2D status')
                    if(all(shape(actualr2)==[noa,nob])) then
                        call compare_two(cmplx(actualr2,0.0_dp,kind=dp),expected2)
                    else
                        call check(.false.,'real inverse 2D size')
                    end if
                end if
            else
                if (hn==1 .and. hd==1) then
                    actualc2=fftconvolve3(a2,b2,d2,mode=trim(mode),status=status)
                else if (hn==1) then
                    actualc2=fftconvolve3(a2,in2=b2,mode=trim(mode),status=status)
                else
                    actualc2=fftconvolve3(a2,in3=d2,mode=trim(mode),status=status)
                end if
                call check(status==0,'complex 2D status')
                call check(all(shape(actualc2)==[noa,nob]),'complex 2D size')
                if(all(shape(actualc2)==[noa,nob])) call compare_two(actualc2,expected2)
                if (hd==1.and.hn==0) then
                    actualc2=fftconvolveinv(a2,d2,mode=trim(mode),status=status)
                    call check(status==0,'complex inverse 2D status')
                    if(all(shape(actualc2)==[noa,nob])) then
                        call compare_two(actualc2,expected2)
                    else
                        call check(.false.,'complex inverse 2D size')
                    end if
                end if
            end if
        end if
    end do
    close(unit)
    ! invalid mode and filter error tests
    actualr1=fftconvolve3([1.0_dp,2.0_dp],status=status)
    call check(status==1.and.size(actualr1)==0,'missing both kernels')
    actualr1=fftconvolveinv([1.0_dp,2.0_dp],[1.0_dp,-1.0_dp],status=status)
    call check(status==2.and.size(actualr1)==0,'exact FFT spectral zero')
    actualr1=fftconvolveinv([1.0_dp,2.0_dp],[1.0_dp],mode='invalid',status=status)
    call check(status==1.and.size(actualr1)==0,'invalid convolution mode')
    actualr1=fftconvolveinv([1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan)],[1.0_dp],status=status)
    call check(status==1.and.size(actualr1)==0,'nonfinite inputs')
    actualr2=fftconvolve3(reshape([1.0_dp,2.0_dp],[1,2]), &
        in2=reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[2,2]),mode='valid',status=status)
    call check(status==0.and.all(shape(actualr2)==[2,1]),'two-dimensional valid mode')
    print '(a,i0,a,i0,a,es13.5)', 'PASS fftconvolve3/fftconvolveinv cases=',count, &
        ' checks=',checks,' maximum scaled discrepancy=',maxerr
    if(fail/=0) then
        print '(a,i0)','FAILED CHECKS ',fail
        error stop 'FFT convolution verification failed'
    end if
contains
    subroutine read_one(u,n,hasimag,arr)
        integer, intent(in) :: u           !! fixture stream
        integer, intent(in) :: n           !! vector length
        integer, intent(in) :: hasimag     !! 1 for complex fixture
        complex(dp), allocatable, intent(out) :: arr(:) !! result vector
        real(dp), allocatable :: r(:),im(:)
        allocate(arr(n))
        if(n==0) return
        allocate(r(n),im(n))
        read(u,*) r
        im=0.0_dp
        if(hasimag==1) read(u,*) im
        arr=cmplx(r,im,kind=dp)
    end subroutine read_one
    subroutine read_two(u,n,m,hasimag,arr)
        integer, intent(in) :: u       !! fixture stream
        integer, intent(in) :: n       !! matrix rows
        integer, intent(in) :: m       !! matrix columns
        integer, intent(in) :: hasimag !! complex fixture flag
        complex(dp), allocatable, intent(out) :: arr(:,:) !! result matrix
        real(dp), allocatable :: r(:,:),im(:,:)
        allocate(arr(n,m))
        if(n*m==0) return
        allocate(r(n,m),im(n,m))
        read(u,*) r
        im=0.0_dp
        if(hasimag==1) read(u,*) im
        arr=cmplx(r,im,kind=dp)
    end subroutine read_two
    subroutine compare_two(actual,expected)
        complex(dp), intent(in) :: actual(:,:) !! matrix computed
        complex(dp), intent(in) :: expected(:,:) !! reference matrix
        integer :: r,c
        do c=1,size(actual,2)
            do r=1,size(actual,1)
                call compare(actual(r,c),expected(r,c))
            end do
        end do
    end subroutine compare_two
    subroutine compare(actual,expected)
        complex(dp), intent(in) :: actual   !! computed result
        complex(dp), intent(in) :: expected !! numpy reference
        real(dp) :: scaled
        scaled=abs(actual-expected)/(1.0_dp+abs(expected))
        maxerr=max(scaled,maxerr)
        call check(scaled<3.0e-11_dp,'FFT numerical comparison')
    end subroutine compare
    subroutine check(ok,desc)
        logical, intent(in) :: ok   !! requirement
        character(len=*), intent(in) :: desc !! check description
        checks=checks+1
        if(.not.ok) then
            fail=fail+1
            if(fail<=12) print '(a,i0,a,a)', 'FAIL case ',case_id,': ',desc
        end if
    end subroutine check
end program test_fft_filtertools
