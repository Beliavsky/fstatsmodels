! SPDX-License-Identifier: MIT
! Independent Fortran implementations of statsmodels.tsa.filters.filtertools.
! Time is dimension 1; all public array functions have optional status codes.
module statsmodels_filtertools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_fft_filtertools, only : fftconvolve3, fftconvolveinv
    implicit none
    private
    integer, parameter :: dp = real64

    public :: recursive_filter, convolution_filter, miso_lfilter, miso_lfilter_result
    public :: miso_filter_results
    public :: fftconvolve3, fftconvolveinv

    type :: miso_filter_results
        real(dp), allocatable :: values(:)           !! filtered output, n observations
        real(dp), allocatable :: combined_input(:)   !! sum of input convolutions
        integer :: status = 1                       !! 0 success; 1 invalid input
        character(len=160) :: message = 'Not evaluated'
    end type miso_filter_results

    interface recursive_filter
        module procedure recursive_filter_1d
        module procedure recursive_filter_2d
    end interface recursive_filter

    interface convolution_filter
        module procedure convolution_filter_1d
        module procedure convolution_filter_2d_shared
        module procedure convolution_filter_2d_variable
    end interface convolution_filter

contains

    function recursive_filter_1d(x, ar_coeff, init, status) result(y)
        !! y(t) = x(t) + SUM_j ar_coeff(j) y(t-j).
        !! Initial y(-1), y(-2), ... appear in init(1), init(2), ... .
        real(dp), intent(in) :: x(:)             !! input innovations, shape (n)
        real(dp), intent(in) :: ar_coeff(:)      !! AR coefficients in lag order, shape (p)
        real(dp), intent(in), optional :: init(:) !! past values in reverse chronological order, (p)
        integer, intent(out), optional :: status !! 0 success, 1 invalid parameters
        real(dp), allocatable :: y(:)           !! filtered series, shape (n)
        integer :: n, p, t, j

        if (present(status)) status = 1
        n = size(x)
        p = size(ar_coeff)
        if (n < 1 .or. .not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(ar_coeff))) then
            allocate(y(0))
            return
        end if
        if (present(init)) then
            if (size(init) /= p) then
                allocate(y(0))
                return
            end if
            if (.not.all(ieee_is_finite(init))) then
                allocate(y(0))
                return
            end if
        end if
        allocate(y(n))
        do t = 1, n
            y(t) = x(t)
            do j = 1, p
                if (j < t) then
                    y(t) = y(t) + ar_coeff(j)*y(t-j)
                else if (present(init)) then
                    y(t) = y(t) + ar_coeff(j)*init(j-t+1)
                end if
            end do
        end do
        if (present(status)) status = 0
    end function recursive_filter_1d

    function recursive_filter_2d(x, ar_coeff, init, status) result(y)
        !! Independent recursive filtering of multiple input columns.
        real(dp), intent(in) :: x(:,:)          !! observations x series, shape (n,k)
        real(dp), intent(in) :: ar_coeff(:)      !! AR coefficients, shape (p)
        real(dp), intent(in), optional :: init(:,:) !! past values (p,k), newest first
        integer, intent(out), optional :: status !! 0 success, 1 invalid parameters
        real(dp), allocatable :: y(:,:)         !! filtered observations x series
        real(dp), allocatable :: column(:)
        integer :: j, code
        if (present(status)) status = 1
        if (size(x,1) < 1 .or. size(x,2) < 1) then
            allocate(y(0,0))
            return
        end if
        if (present(init)) then
            if (size(init,1) /= size(ar_coeff) .or. size(init,2) /= size(x,2)) then
                allocate(y(0,0))
                return
            end if
        end if
        allocate(y(size(x,1),size(x,2)))
        do j=1,size(x,2)
            if (present(init)) then
                column=recursive_filter_1d(x(:,j),ar_coeff,init(:,j),code)
            else
                column=recursive_filter_1d(x(:,j),ar_coeff,status=code)
            end if
            if (code /= 0) then
                deallocate(y)
                allocate(y(0,0))
                return
            end if
            y(:,j)=column
        end do
        if (present(status)) status=0
    end function recursive_filter_2d

    function convolution_filter_1d(x, filt, nsides, status) result(y)
        !! statsmodels time-aligned convolution: invalid boundaries filled with NaN.
        real(dp), intent(in) :: x(:)              !! input series, n observations
        real(dp), intent(in) :: filt(:)           !! weights in reverse time order, m lags
        integer, intent(in), optional :: nsides  !! 1 causal alignment or 2 centered (default)
        integer, intent(out), optional :: status !! 0 success, 1 invalid parameters
        real(dp), allocatable :: y(:)            !! length n, NaN at unsupported boundaries
        integer :: n,m,side,head,t,k,offset
        real(dp) :: nan
        if (present(status)) status=1
        n=size(x)
        m=size(filt)
        side=2
        if (present(nsides)) side=nsides
        if (m<1 .or. n<m .or. (side/=1 .and. side/=2) .or. &
            .not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(filt))) then
            allocate(y(0))
            return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(y(n),source=nan)
        if (side==1) then
            head=m-1
        else
            head=(m-1)/2
        end if
        do offset=1,n-m+1
            t=offset+head
            y(t)=0.0_dp
            do k=1,m
                y(t)=y(t)+filt(k)*x(offset+m-k)
            end do
        end do
        if (present(status)) status=0
    end function convolution_filter_1d

    function convolution_filter_2d_shared(x,filt,nsides,status) result(y)
        !! One set of convolution weights applied to every variable.
        real(dp), intent(in) :: x(:,:)         !! observations x variables (n,k)
        real(dp), intent(in) :: filt(:)        !! shared weights in reverse time order (m)
        integer, intent(in), optional :: nsides !! 1 backward or 2 centered
        integer, intent(out), optional :: status !! 0 success, 1 invalid inputs
        real(dp), allocatable :: y(:,:)        !! filtered matrix (n,k)
        real(dp), allocatable :: column(:)
        integer :: j,code
        if (present(status)) status=1
        if (size(x,1)<1 .or. size(x,2)<1) then
            allocate(y(0,0))
            return
        end if
        allocate(y(size(x,1),size(x,2)))
        do j=1,size(x,2)
            column=convolution_filter_1d(x(:,j),filt,nsides,code)
            if (code/=0) then
                deallocate(y)
                allocate(y(0,0))
                return
            end if
            y(:,j)=column
        end do
        if (present(status)) status=0
    end function convolution_filter_2d_shared

    function convolution_filter_2d_variable(x,filt,nsides,status) result(y)
        !! One filter per series; unlike statsmodels 0.14, 1-sided also works.
        real(dp), intent(in) :: x(:,:)        !! observations x variables (n,k)
        real(dp), intent(in) :: filt(:,:)     !! lag coefficients x variables (m,k)
        integer, intent(in), optional :: nsides !! 1 backward or 2 centered
        integer, intent(out), optional :: status !! 0 success, 1 invalid inputs
        real(dp), allocatable :: y(:,:)       !! filtered matrix (n,k)
        real(dp), allocatable :: column(:)
        integer :: j,code
        if (present(status)) status=1
        if (size(x,1)<1 .or. size(x,2)<1 .or. size(x,2)/=size(filt,2)) then
            allocate(y(0,0))
            return
        end if
        allocate(y(size(x,1),size(x,2)))
        do j=1,size(x,2)
            column=convolution_filter_1d(x(:,j),filt(:,j),nsides,code)
            if (code/=0) then
                deallocate(y)
                allocate(y(0,0))
                return
            end if
            y(:,j)=column
        end do
        if (present(status)) status=0
    end function convolution_filter_2d_variable

    function miso_lfilter(ar,ma,x,inp,init,status) result(y)
        !! Filter a multiple-input single-output linear difference equation.
        !! ar(L)y(t)=SUM_j ma_j(L)x_j(t), with zero startup history by default.
        real(dp), intent(in) :: ar(:)            !! output AR lag polynomial, lag zero first
        real(dp), intent(in) :: ma(:,:)         !! input MA lag polynomials (lags, variables)
        real(dp), intent(in) :: x(:,:)          !! input observations x variables (n,k)
        real(dp), allocatable, intent(out), optional :: inp(:) !! convolved inputs, length n
        real(dp), intent(in), optional :: init(:) !! previous outputs newest first, length ar-1
        integer, intent(out), optional :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)          !! filtered output series (n)
        real(dp), allocatable :: combined(:)
        integer :: n,p,m,t,j,k
        if (present(status)) status=1
        n=size(x,1)
        p=size(ar)
        m=size(ma,1)
        if (p<1 .or. m<1 .or. n<1 .or. size(x,2)<1 .or. size(ma,2)/=size(x,2)) then
            allocate(y(0))
            if (present(inp)) allocate(inp(0))
            return
        end if
        if (ar(1)==0.0_dp .or. .not.all(ieee_is_finite(ar)) .or. &
            .not.all(ieee_is_finite(ma)) .or. .not.all(ieee_is_finite(x))) then
            allocate(y(0))
            if (present(inp)) allocate(inp(0))
            return
        end if
        if (present(init)) then
            if (size(init)/=p-1) then
                allocate(y(0))
                if (present(inp)) allocate(inp(0))
                return
            end if
            if (.not.all(ieee_is_finite(init))) then
                allocate(y(0))
                if (present(inp)) allocate(inp(0))
                return
            end if
        end if
        allocate(y(n),combined(n))
        combined=0.0_dp
        do t=1,n
            do k=1,min(t,m)
                combined(t)=combined(t)+sum(ma(k,:)*x(t-k+1,:))
            end do
        end do
        do t=1,n
            y(t)=combined(t)
            do j=2,p
                if (j<=t) then
                    y(t)=y(t)-ar(j)*y(t-j+1)
                else if (present(init)) then
                    y(t)=y(t)-ar(j)*init(j-t)
                end if
            end do
            y(t)=y(t)/ar(1)
        end do
        if (present(inp)) inp=combined
        if (present(status)) status=0
    end function miso_lfilter

    function miso_lfilter_result(ar,ma,x,init) result(res)
        !! Structured MISO filter output with status and combined input.
        real(dp), intent(in) :: ar(:)            !! output AR lag polynomial, lag zero first
        real(dp), intent(in) :: ma(:,:)         !! input MA polynomial matrix (lags,variables)
        real(dp), intent(in) :: x(:,:)          !! input observations x variables
        real(dp), intent(in), optional :: init(:) !! initial output history newest first
        type(miso_filter_results) :: res
        res%values=miso_lfilter(ar,ma,x,inp=res%combined_input,init=init,status=res%status)
        if (res%status==0) then
            res%message='OK'
        else
            res%message='Invalid shape, nonfinite input, or zero AR lag-zero coefficient'
        end if
    end function miso_lfilter_result
end module statsmodels_filtertools
