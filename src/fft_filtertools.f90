! SPDX-License-Identifier: MIT
! Independent Fortran implementation of the legacy statsmodels FFT filters.
! Zero-padded radix-2 transforms are applied separately along both axes.
! The 2-D ARMA denominator uses elementwise Fourier division, NOT a VARMA
! matrix inverse; this is the same operation as the original Python code.
module statsmodels_fft_filtertools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: fftconvolve3, fftconvolveinv
    public :: fft1d, nextpow2 ! low-level shared radix-2 implementation

    interface fftconvolve3
        module procedure fftconvolve3_real_1d
        module procedure fftconvolve3_real_2d
        module procedure fftconvolve3_complex_1d
        module procedure fftconvolve3_complex_2d
    end interface fftconvolve3

    interface fftconvolveinv
        module procedure fftconvolveinv_real_1d
        module procedure fftconvolveinv_real_2d
        module procedure fftconvolveinv_complex_1d
        module procedure fftconvolveinv_complex_2d
    end interface fftconvolveinv
contains
    function fftconvolve3_real_1d(in1, in2, in3, mode, status) result(y)
        real(dp), intent(in) :: in1(:)         !! signal values, n observations
        real(dp), intent(in), optional :: in2(:) !! numerator polynomial, optional
        real(dp), intent(in), optional :: in3(:) !! denominator polynomial, optional
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        real(dp), allocatable :: y(:)        !! filtered signal
        complex(dp), allocatable :: b(:), c(:), tmp(:)
        if (present(in2)) b = cmplx(in2, 0.0_dp, kind=dp)
        if (present(in3)) c = cmplx(in3, 0.0_dp, kind=dp)
        tmp = fftconvolve3_complex_1d(cmplx(in1, 0.0_dp, kind=dp), b, c, mode, status)
        y = real(tmp, kind=dp)
    end function fftconvolve3_real_1d

    function fftconvolve3_real_2d(in1, in2, in3, mode, status) result(y)
        real(dp), intent(in) :: in1(:,:)         !! observations and variables
        real(dp), intent(in), optional :: in2(:,:) !! numerator kernel
        real(dp), intent(in), optional :: in3(:,:) !! denominator kernel
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        real(dp), allocatable :: y(:,:)        !! filtered matrix
        complex(dp), allocatable :: b(:,:), c(:,:), tmp(:,:)
        if (present(in2)) b = cmplx(in2, 0.0_dp, kind=dp)
        if (present(in3)) c = cmplx(in3, 0.0_dp, kind=dp)
        tmp = fftconvolve3_complex_2d(cmplx(in1, 0.0_dp, kind=dp), b, c, mode, status)
        y = real(tmp, kind=dp)
    end function fftconvolve3_real_2d

    function fftconvolveinv_real_1d(in1, in2, mode, status) result(y)
        real(dp), intent(in) :: in1(:)     !! input data
        real(dp), intent(in) :: in2(:)     !! inverse filter kernel
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        real(dp), allocatable :: y(:)    !! inverse-filtered data
        complex(dp), allocatable :: tmp(:)
        tmp = fftconvolveinv_complex_1d(cmplx(in1,0.0_dp,kind=dp), &
            cmplx(in2,0.0_dp,kind=dp), mode, status)
        y = real(tmp,kind=dp)
    end function fftconvolveinv_real_1d

    function fftconvolveinv_real_2d(in1, in2, mode, status) result(y)
        real(dp), intent(in) :: in1(:,:)     !! input data
        real(dp), intent(in) :: in2(:,:)     !! inverse filter kernel
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        real(dp), allocatable :: y(:,:)    !! inverse-filtered data
        complex(dp), allocatable :: tmp(:,:)
        tmp = fftconvolveinv_complex_2d(cmplx(in1,0.0_dp,kind=dp), &
            cmplx(in2,0.0_dp,kind=dp), mode, status)
        y = real(tmp,kind=dp)
    end function fftconvolveinv_real_2d

    function fftconvolveinv_complex_1d(in1, in2, mode, status) result(y)
        complex(dp), intent(in) :: in1(:) !! input data
        complex(dp), intent(in) :: in2(:) !! inverse filter kernel
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        complex(dp), allocatable :: y(:) !! inverse-filtered data
        y = fftconvolve3_complex_1d(in1, in3=in2, mode=mode, status=status)
    end function fftconvolveinv_complex_1d

    function fftconvolveinv_complex_2d(in1, in2, mode, status) result(y)
        complex(dp), intent(in) :: in1(:,:) !! input data
        complex(dp), intent(in) :: in2(:,:) !! inverse filter kernel
        character(len=*), intent(in), optional :: mode !! full, same, or valid
        integer, intent(out), optional :: status !! 0 success, 1 invalid, 2 singular denominator
        complex(dp), allocatable :: y(:,:) !! inverse-filtered data
        y = fftconvolve3_complex_2d(in1, in3=in2, mode=mode, status=status)
    end function fftconvolveinv_complex_2d

    function fftconvolve3_complex_1d(in1, in2, in3, mode, status) result(y)
        complex(dp), intent(in) :: in1(:) !! signal, shape (n)
        complex(dp), intent(in), optional :: in2(:) !! numerator lag polynomial
        complex(dp), intent(in), optional :: in3(:) !! denominator lag polynomial
        character(len=*), intent(in), optional :: mode !! full (default), same, valid
        integer, intent(out), optional :: status !! 0 success, 1 bad input, 2 spectral zero
        complex(dp), allocatable :: y(:) !! output, length depends on mode
        complex(dp), allocatable :: a(:), b(:)
        integer :: n, m, nfft, length, offset, code
        if (present(status)) status = 1
        allocate(y(0))
        if (.not.present(in2) .and. .not.present(in3)) return
        n = size(in1)
        m = 0
        if (present(in2)) then
            m = max(m, size(in2))
            if (size(in2)==0 .or. .not.finite_1d(in2)) return
        end if
        if (present(in3)) then
            m = max(m, size(in3))
            if (size(in3)==0 .or. .not.finite_1d(in3)) return
        end if
        if (n==0 .or. .not.finite_1d(in1)) return
        call slice_size(n,m,mode,length,offset,code)
        if (code/=0) return
        nfft = nextpow2(n+m-1)
        if (nfft==0) return
        allocate(a(nfft),b(nfft))
        a = cmplx(0.0_dp,0.0_dp,kind=dp)
        a(1:n) = in1
        call fft1d(a,.false.)
        if (present(in2)) then
            b = cmplx(0.0_dp,0.0_dp,kind=dp)
            b(1:size(in2)) = in2
            call fft1d(b,.false.)
            a = a*b
        end if
        if (present(in3)) then
            b = cmplx(0.0_dp,0.0_dp,kind=dp)
            b(1:size(in3)) = in3
            call fft1d(b,.false.)
            if (minval(abs(b)) <= 64.0_dp*epsilon(1.0_dp)*maxval(abs(b))) then
                if (present(status)) status=2
                return
            end if
            a = a/b
        end if
        call fft1d(a,.true.)
        deallocate(y)
        y = a(offset+1:offset+length)
        if (present(status)) status = 0
    end function fftconvolve3_complex_1d

    function fftconvolve3_complex_2d(in1, in2, in3, mode, status) result(y)
        complex(dp), intent(in) :: in1(:,:) !! input signal matrix
        complex(dp), intent(in), optional :: in2(:,:) !! numerator convolution kernel
        complex(dp), intent(in), optional :: in3(:,:) !! denominator convolution kernel
        character(len=*), intent(in), optional :: mode !! full (default), same, valid
        integer, intent(out), optional :: status !! 0 success, 1 bad input, 2 spectral zero
        complex(dp), allocatable :: y(:,:) !! output matrix
        complex(dp), allocatable :: a(:,:), b(:,:)
        integer :: n(2), m(2), nf(2), len(2), off(2), code, j
        if (present(status)) status=1
        allocate(y(0,0))
        if (.not.present(in2) .and. .not.present(in3)) return
        n=shape(in1)
        m=0
        if (present(in2)) then
            m=max(m,shape(in2))
            if (any(shape(in2)==0) .or. .not.finite_2d(in2)) return
        end if
        if (present(in3)) then
            m=max(m,shape(in3))
            if (any(shape(in3)==0) .or. .not.finite_2d(in3)) return
        end if
        if (any(n==0) .or. .not.finite_2d(in1)) return
        call slice_size_2d(n,m,mode,len,off,code)
        if (code/=0) return
        do j=1,2
            nf(j)=nextpow2(n(j)+m(j)-1)
        end do
        if (any(nf==0)) return
        allocate(a(nf(1),nf(2)),b(nf(1),nf(2)))
        a=cmplx(0.0_dp,0.0_dp,kind=dp)
        a(1:n(1),1:n(2))=in1
        call fft2d(a,.false.)
        if (present(in2)) then
            b=cmplx(0.0_dp,0.0_dp,kind=dp)
            b(1:size(in2,1),1:size(in2,2))=in2
            call fft2d(b,.false.)
            a=a*b
        end if
        if (present(in3)) then
            b=cmplx(0.0_dp,0.0_dp,kind=dp)
            b(1:size(in3,1),1:size(in3,2))=in3
            call fft2d(b,.false.)
            if (minval(abs(b)) <= 64.0_dp*epsilon(1.0_dp)*maxval(abs(b))) then
                if (present(status)) status=2
                return
            end if
            a=a/b
        end if
        call fft2d(a,.true.)
        deallocate(y)
        y=a(off(1)+1:off(1)+len(1),off(2)+1:off(2)+len(2))
        if (present(status)) status=0
    end function fftconvolve3_complex_2d

    subroutine slice_size(n,m,mode,len,offset,status)
        integer, intent(in) :: n !! length of signal
        integer, intent(in) :: m !! effective filter length
        character(len=*), intent(in), optional :: mode !! full/same/valid
        integer, intent(out) :: len !! desired output length
        integer, intent(out) :: offset !! center trim offset, zero-based
        integer, intent(out) :: status !! 0 valid mode, 1 invalid
        character(len=32) :: selected
        selected='full'
        if (present(mode)) selected=trim(adjustl(mode))
        status=0
        select case(selected)
        case('full')
            len=n+m-1
        case('same')
            len=max(n,m)
        case('valid')
            len=abs(n-m)+1
        case default
            status=1
            len=0
        end select
        offset=(n+m-1-len)/2
    end subroutine slice_size

    subroutine slice_size_2d(n,m,mode,len,offset,status)
        integer, intent(in) :: n(2) !! input dimensions
        integer, intent(in) :: m(2) !! effective filter dimensions
        character(len=*), intent(in), optional :: mode !! full/same/valid
        integer, intent(out) :: len(2) !! cropped dimensions
        integer, intent(out) :: offset(2) !! zero-based crop origins
        integer, intent(out) :: status !! zero when valid
        character(len=32) :: selected
        selected='full'
        if (present(mode)) selected=trim(adjustl(mode))
        status=0
        select case(selected)
        case('full')
            len=n+m-1
        case('same')
            if (product(int(n,kind=8))>product(int(m,kind=8))) then
                len=n
            else
                len=m
            end if
        case('valid')
            len=abs(n-m)+1
        case default
            status=1
            len=0
        end select
        offset=(n+m-1-len)/2
    end subroutine slice_size_2d

    integer function nextpow2(n) result(k)
        integer, intent(in) :: n !! requested minimum FFT length
        k=0
        if (n<1) return
        k=1
        do while(k<n)
            if(k>huge(k)/2) then
                k=0
                return
            end if
            k=2*k
        end do
    end function nextpow2

    logical function finite_1d(a) result(ok)
        complex(dp), intent(in) :: a(:) !! complex vector
        ok=all(ieee_is_finite(real(a,dp))) .and. all(ieee_is_finite(aimag(a)))
    end function finite_1d

    logical function finite_2d(a) result(ok)
        complex(dp), intent(in) :: a(:,:) !! complex matrix
        ok=all(ieee_is_finite(real(a,dp))) .and. all(ieee_is_finite(aimag(a)))
    end function finite_2d

    subroutine fft2d(a,inverse)
        complex(dp), intent(inout) :: a(:,:) !! power-of-two FFT work matrix
        logical, intent(in) :: inverse !! inverse transform flag
        integer :: j
        do j=1,size(a,2)
            call fft1d(a(:,j),inverse)
        end do
        do j=1,size(a,1)
            call fft1d(a(j,:),inverse)
        end do
    end subroutine fft2d

    subroutine fft1d(a,inverse)
        complex(dp), intent(inout) :: a(:) !! power-of-two transform vector
        logical, intent(in) :: inverse !! inverse transform, with normalization
        integer :: n,i,j,bit,width,start,k,half
        real(dp) :: angle
        complex(dp) :: tmp,factor,step,u,v
        n=size(a)
        j=1
        do i=1,n
            if(i<j) then
                tmp=a(i)
                a(i)=a(j)
                a(j)=tmp
            end if
            bit=n/2
            do while(bit>0)
                if(j<=bit) exit
                j=j-bit
                bit=bit/2
            end do
            j=j+bit
        end do
        width=2
        do while(width<=n)
            half=width/2
            angle=-2.0_dp*acos(-1.0_dp)/real(width,dp)
            if(inverse) angle=-angle
            step=cmplx(cos(angle),sin(angle),kind=dp)
            do start=1,n,width
                factor=cmplx(1.0_dp,0.0_dp,kind=dp)
                do k=0,half-1
                    if (k>0 .and. mod(k,64)==0) factor=cmplx(cos(angle*k),sin(angle*k),kind=dp)
                    u=a(start+k)
                    v=a(start+k+half)*factor
                    a(start+k)=u+v
                    a(start+k+half)=u-v
                    factor=factor*step
                end do
            end do
            if(width==n) exit
            width=2*width
        end do
        if(inverse) a=a/real(n,dp)
    end subroutine fft1d
end module statsmodels_fft_filtertools
