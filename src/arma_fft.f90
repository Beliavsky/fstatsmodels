! SPDX-License-Identifier: MIT
! Frequency-domain ARMA tools inspired by statsmodels.sandbox.tsa.fftarma.
module statsmodels_arma_fft
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_fft_filtertools, only : fft1d, nextpow2
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    integer, parameter, public :: arma_fft_success=0, arma_fft_invalid=1, arma_fft_nonstationary=2, &
        arma_fft_numerical=3, arma_fft_budget=4
    integer, parameter :: default_max_fft=1048576, hard_max_fft=16777216
    type, public :: arma_spectrum_results
        real(dp), allocatable :: frequencies(:), spectral_density(:)
        complex(dp), allocatable :: response(:)
        integer :: nfft=0, status=arma_fft_invalid
    end type arma_spectrum_results
    type, public :: arma_fft_covariance_results
        real(dp), allocatable :: acovf(:), acf(:)
        real(dp) :: estimated_error=-1.0_dp
        integer :: nfft=0, evaluations=0, status=arma_fft_invalid
        logical :: converged=.false.
    end type arma_fft_covariance_results
    type, public :: arma_fft_filter_results
        real(dp), allocatable :: values(:)
        integer :: nfft=0, status=arma_fft_invalid
        real(dp) :: imaginary_error=0.0_dp
    end type arma_fft_filter_results
    public :: arma_fft_spectrum, arma_frequency_response, arma_fft_acovf, arma_fft_filter, arma_fft_simulate
contains
    pure logical function valid_inputs(ar,ma,variance) result(ok)
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        real(dp), intent(in) :: variance
        ok=.false.
        if (size(ar)<1 .or. size(ma)<1) return
        if (.not.all(ieee_is_finite(ar)) .or. .not.all(ieee_is_finite(ma))) return
        if (.not.ieee_is_finite(variance)) return
        ok=abs(ar(1))>0.0_dp .and. variance>=0.0_dp
    end function valid_inputs

    pure logical function valid_length(n) result(ok)
        integer, intent(in) :: n
        ok=.false.
        if (n<1 .or. n>hard_max_fft) return
        ok=iand(n,n-1)==0
    end function valid_length

    pure logical function finite_complex(x) result(ok)
        complex(dp), intent(in) :: x
        ok=ieee_is_finite(real(x,dp)) .and. ieee_is_finite(aimag(x))
    end function finite_complex

    pure logical function stationary(ar) result(ok)
        ! Schur recursion, without the estimation-specific 0.999999 cutoff.
        real(dp), intent(in) :: ar(:)
        real(dp) :: a(size(ar)-1), b(size(ar)-1), r, d
        integer :: k,j
        ok=.false.
        a=-ar(2:)/ar(1)
        do k=size(a),1,-1
            r=a(k)
            if (.not.ieee_is_finite(r)) return
            if (abs(r)>=1.0_dp) return
            d=(1.0_dp-r)*(1.0_dp+r)
            b=a
            do j=1,k-1
                a(j)=(b(j)+r*b(k-j))/d
            end do
        end do
        ok=.true.
    end function stationary

    function arma_frequency_response(ar,ma,frequencies,sigma2) result(res)
        !! Direct evaluation at arbitrary angular frequencies, in radians/sample.
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        real(dp), intent(in) :: frequencies(:)
        real(dp), intent(in), optional :: sigma2
        type(arma_spectrum_results) :: res
        complex(dp) :: z,a,b
        real(dp) :: variance,sc
        integer :: i,j,n
        variance=1.0_dp
        if (present(sigma2)) variance=sigma2
        if (.not.valid_inputs(ar,ma,variance)) return
        if (.not.all(ieee_is_finite(frequencies))) return
        n=size(frequencies)
        allocate(res%response(n))
        sc=maxval(abs(ar))
        do i=1,n
            z=cmplx(cos(frequencies(i)),-sin(frequencies(i)),dp)
            a=cmplx(ar(size(ar))/sc,0.0_dp,dp)
            b=cmplx(ma(size(ma))/sc,0.0_dp,dp)
            do j=size(ar)-1,1,-1
                a=a*z+ar(j)/sc
            end do
            do j=size(ma)-1,1,-1
                b=b*z+ma(j)/sc
            end do
            if (abs(a)==0.0_dp) exit
            res%response(i)=b/a
            if (.not.finite_complex(res%response(i))) exit
        end do
        res%status=arma_fft_numerical
        if (i<=n) then
            deallocate(res%response)
            return
        end if
        res%frequencies=frequencies
        call set_spectrum(res,variance)
    end function arma_frequency_response

    function arma_fft_spectrum(ar,ma,nfft,sigma2) result(res)
        !! Exact radix-2 grid, signed FFT frequency order, no coefficient truncation.
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        integer, intent(in), optional :: nfft
        real(dp), intent(in), optional :: sigma2
        type(arma_spectrum_results) :: res
        complex(dp), allocatable :: a(:),b(:)
        integer :: n,k,j
        real(dp) :: variance,sc
        variance=1.0_dp
        if (present(sigma2)) variance=sigma2
        if (.not.valid_inputs(ar,ma,variance)) return
        n=nextpow2(max(512,size(ar),size(ma)))
        if (present(nfft)) n=nfft
        if (.not.valid_length(n)) return
        if (n<max(size(ar),size(ma))) return
        allocate(a(n),b(n))
        sc=maxval(abs(ar))
        a=0.0_dp
        b=0.0_dp
        a(:size(ar))=cmplx(ar/sc,0.0_dp,dp)
        b(:size(ma))=cmplx(ma/sc,0.0_dp,dp)
        call fft1d(a,.false.)
        call fft1d(b,.false.)
        res%status=arma_fft_numerical
        if (any(abs(a)==0.0_dp)) return
        res%response=b/a
        do k=1,n
            if (.not.finite_complex(res%response(k))) then
                deallocate(res%response)
                return
            end if
        end do
        ! Restore exact conjugate symmetry for real lag polynomials.
        res%response(1)=cmplx(real(res%response(1),dp),0.0_dp,dp)
        if (n>1) res%response(n/2+1)=cmplx(real(res%response(n/2+1),dp),0.0_dp,dp)
        do k=2,(n+1)/2
            res%response(n-k+2)=conjg(res%response(k))
        end do
        allocate(res%frequencies(n))
        do k=1,n
            j=k-1
            if (j>(n-1)/2) j=j-n
            res%frequencies(k)=2.0_dp*pi*real(j,dp)/real(n,dp)
        end do
        res%nfft=n
        call set_spectrum(res,variance)
    end function arma_fft_spectrum

    subroutine set_spectrum(res,variance)
        type(arma_spectrum_results), intent(inout) :: res
        real(dp), intent(in) :: variance
        real(dp) :: sc
        sc=sqrt(variance)/sqrt(2.0_dp*pi)
        res%spectral_density=(sc*abs(res%response))**2
        if (.not.all(ieee_is_finite(res%spectral_density))) then
            res%status=arma_fft_numerical
            deallocate(res%frequencies,res%response,res%spectral_density)
        else
            res%status=arma_fft_success
        end if
    end subroutine set_spectrum

    function arma_fft_acovf(ar,ma,nlags,sigma2,nfft,max_fft,rtol,atol) result(res)
        !! Lag 0 through nlags-1. Automatic doubling unless nfft is supplied.
        !! Grid-change error is an estimate, not an aliasing bound.
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        integer, intent(in) :: nlags
        real(dp), intent(in), optional :: sigma2
        integer, intent(in), optional :: nfft
        integer, intent(in), optional :: max_fft
        real(dp), intent(in), optional :: rtol
        real(dp), intent(in), optional :: atol
        type(arma_fft_covariance_results) :: res
        type(arma_spectrum_results) :: sp
        complex(dp), allocatable :: work(:)
        real(dp), allocatable :: prev(:),curr(:)
        real(dp) :: variance,r,a,sc
        integer :: n,limit,minimum,stable
        variance=1.0_dp
        if (present(sigma2)) variance=sigma2
        r=1.0e-9_dp
        if (present(rtol)) r=rtol
        a=0.0_dp
        if (present(atol)) a=atol
        limit=default_max_fft
        if (present(max_fft)) limit=max_fft
        if (.not.valid_inputs(ar,ma,variance)) return
        if (.not.ieee_is_finite(r) .or. .not.ieee_is_finite(a)) return
        if (r<0.0_dp .or. a<0.0_dp) return
        if (nlags<1 .or. nlags>hard_max_fft/2) return
        if (.not.valid_length(limit)) return
        if (.not.stationary(ar)) then
            res%status=arma_fft_nonstationary
            return
        end if
        minimum=nextpow2(max(2*nlags,size(ar),size(ma)))
        if (minimum<1 .or. minimum>hard_max_fft) return
        n=max(256,minimum)
        if (present(nfft)) then
            n=nfft
            if (.not.valid_length(n) .or. n<minimum) return
            if (present(max_fft)) then
                if (n>limit) return
            end if
        else
            if (minimum>limit) then
                res%status=arma_fft_budget
                return
            end if
            n=min(n,limit)
        end if
        stable=0
        do
            sp=arma_fft_spectrum(ar,ma,n,variance)
            if (sp%status/=arma_fft_success) then
                res%status=sp%status
                return
            end if
            sc=maxval(sp%spectral_density)
            if (sc>0.0_dp) then
                work=cmplx(sp%spectral_density/sc,0.0_dp,dp)
                call fft1d(work,.true.)
                curr=(real(work(:nlags),dp)*sc)*(2.0_dp*pi)
            else
                curr=spread(0.0_dp,1,nlags)
            end if
            if (.not.all(ieee_is_finite(curr))) then
                res%status=arma_fft_numerical
                return
            end if
            res%evaluations=res%evaluations+1
            res%nfft=n
            if (allocated(prev)) then
                res%estimated_error=maxval(abs(curr-prev))
                if (res%estimated_error<=a+r*abs(curr(1))) then
                    stable=stable+1
                else
                    stable=0
                end if
            end if
            if (present(nfft) .or. stable>=2 .or. n>=limit) exit
            prev=curr
            n=n*2
        end do
        res%acovf=curr
        allocate(res%acf(nlags))
        if (curr(1)>0.0_dp) then
            res%acf=curr/curr(1)
            res%acf(1)=1.0_dp
        else
            res%acf=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        res%converged=stable>=2
        res%status=arma_fft_success
        if (.not.present(nfft) .and. .not.res%converged) res%status=arma_fft_budget
    end function arma_fft_acovf

    function arma_fft_filter(x,ar,ma,circular,nfft) result(res)
        !! Causal mode: linear convolution with first n impulse coefficients.
        !! Circular mode: periodic steady state, exactly n FFT points.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        logical, intent(in), optional :: circular
        integer, intent(in), optional :: nfft
        type(arma_fft_filter_results) :: res
        type(arma_spectrum_results) :: sp
        complex(dp), allocatable :: a(:),b(:)
        real(dp), allocatable :: psi(:),ar_norm(:),ma_norm(:)
        real(dp) :: v
        logical :: periodic
        integer :: n,k,i,j,minimum
        periodic=.false.
        if (present(circular)) periodic=circular
        if (.not.valid_inputs(ar,ma,1.0_dp)) return
        if (.not.all(ieee_is_finite(x))) return
        n=size(x)
        if (n==0) then
            allocate(res%values(0))
            res%status=arma_fft_success
            return
        end if
        if (periodic) then
            k=n
            if (present(nfft)) then
                if (nfft/=n) return
            end if
            sp=arma_fft_spectrum(ar,ma,k)
            if (sp%status/=arma_fft_success) then
                res%status=sp%status
                return
            end if
            a=cmplx(x,0.0_dp,dp)
            call fft1d(a,.false.)
            a=a*sp%response
        else
            if (2_int64*n-1>hard_max_fft) return
            minimum=nextpow2(2*n-1)
            k=minimum
            if (present(nfft)) k=nfft
            if (.not.valid_length(k) .or. k<minimum) return
            allocate(psi(n),a(k),b(k))
            ar_norm=ar/ar(1)
            ma_norm=ma/ar(1)
            res%status=arma_fft_numerical
            if (.not.all(ieee_is_finite(ar_norm)) .or. .not.all(ieee_is_finite(ma_norm))) return
            do i=1,n
                v=0.0_dp
                if (i<=size(ma)) v=ma_norm(i)
                do j=1,min(i-1,size(ar)-1)
                    v=v-ar_norm(j+1)*psi(i-j)
                end do
                if (.not.ieee_is_finite(v)) return
                psi(i)=v
            end do
            a=0.0_dp
            b=0.0_dp
            a(:n)=cmplx(x,0.0_dp,dp)
            b(:n)=cmplx(psi,0.0_dp,dp)
            call fft1d(a,.false.)
            call fft1d(b,.false.)
            a=a*b
        end if
        res%status=arma_fft_numerical
        do i=1,k
            if (.not.finite_complex(a(i))) return
        end do
        call fft1d(a,.true.)
        do i=1,n
            if (.not.finite_complex(a(i))) return
        end do
        res%values=real(a(:n),dp)
        res%imaginary_error=maxval(abs(aimag(a(:n))))
        res%nfft=k
        res%status=arma_fft_success
    end function arma_fft_filter

    function arma_fft_simulate(innovations,ar,ma,circular,nfft) result(res)
        !! Supplied innovations determine the random seed and innovation distribution.
        real(dp), intent(in) :: innovations(:)
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        logical, intent(in), optional :: circular
        integer, intent(in), optional :: nfft
        type(arma_fft_filter_results) :: res
        res=arma_fft_filter(innovations,ar,ma,circular,nfft)
    end function arma_fft_simulate
end module statsmodels_arma_fft
