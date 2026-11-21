! SPDX-License-Identifier: MIT
! Cross-covariance and cross-correlation, statsmodels.tsa.stattools.ccovf/ccf.
! Uses the statsmodels 0.15 overlapping-observation denominator for unequal
! series lengths; fft=.true. uses a radix-2 linear convolution.
module statsmodels_crosscorr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: ccovf, ccf, ccf_result, ccf_results

    type :: ccf_results
        !! Cross-correlations at nonnegative lags k=0,...,nlags-1.
        real(dp), allocatable :: values(:)    !! (nlags) cross-correlations; values(1) is lag zero
        real(dp), allocatable :: confint(:,:) !! (nlags,2) normal-approximation CI when alpha supplied
        integer :: nlags = 0                 !! number of returned lags, between zero and nobs_x
        integer :: nobs_x = 0                !! number of observations in x
        integer :: nobs_y = 0                !! number of observations in y
        integer :: status = 1                !! 0 success, 1 bad data/shape, 2 invalid option, 3 undefined correlation
        logical :: adjusted = .true.         !! divide by overlapping count instead of length of x
        logical :: fft = .true.              !! compute using FFT rather than direct sums
        character(len=160) :: message = 'Invalid input'
    end type ccf_results

contains

    function ccovf(x, y, adjusted, demean, fft, status) result(cov)
        !! Sample cross-covariance at nonnegative lags; positive k pairs x(t+k) with y(t).
        real(dp), intent(in) :: x(:)            !! first series, length n >= 1
        real(dp), intent(in) :: y(:)            !! second series, length m >= 1; may differ from n
        logical, intent(in), optional :: adjusted !! true (default) divides by min(n-k,m)
        logical, intent(in), optional :: demean   !! true (default) subtracts individual sample means
        logical, intent(in), optional :: fft      !! true (default) computes via radix-2 FFT
        integer, intent(out), optional :: status  !! 0 success, 1 bad shape or nonfinite data
        real(dp), allocatable :: cov(:)          !! (n) cross-covariance at lags 0,...,n-1
        real(dp), allocatable :: xc(:), yc(:)
        real(dp) :: denominator, nan
        logical :: adj, center, spectral
        integer :: n, m, k, overlap

        n = size(x)
        m = size(y)
        allocate(cov(0))
        if (present(status)) status = 1
        if (n < 1 .or. m < 1) return
        deallocate(cov)
        allocate(cov(n))
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            cov = nan
            return
        end if
        adj = .true.
        center = .true.
        spectral = .true.
        if (present(adjusted)) adj = adjusted
        if (present(demean)) center = demean
        if (present(fft)) spectral = fft
        xc = x
        yc = y
        if (center) then
            xc = x - sum(x)/real(n,dp)
            yc = y - sum(y)/real(m,dp)
        end if
        if (spectral) then
            call positive_lag_fft(xc, yc, cov)
        else
            do k=0,n-1
                overlap = min(n-k,m)
                cov(k+1) = dot_product(xc(k+1:k+overlap),yc(1:overlap))
            end do
        end if
        do k=0,n-1
            denominator = real(n,dp)
            if (adj) denominator = real(min(n-k,m),dp)
            cov(k+1) = cov(k+1)/denominator
        end do
        if (present(status)) status = 0
    end function ccovf

    function ccf(x, y, adjusted, fft, nlags, alpha, status, confint) result(values)
        !! Cross-correlation values and optional normal approximation confidence intervals.
        real(dp), intent(in) :: x(:)                !! first series, length n
        real(dp), intent(in) :: y(:)                !! second series, length m
        logical, intent(in), optional :: adjusted  !! overlap-adjusted covariance (default true)
        logical, intent(in), optional :: fft       !! FFT convolution (default true)
        integer, intent(in), optional :: nlags     !! number of lags to return, 0..n (default n)
        real(dp), intent(in), optional :: alpha    !! confidence interval tail probability in (0,1)
        integer, intent(out), optional :: status   !! 0 success, 1 bad data/shape, 2 bad option, 3 undefined
        real(dp), allocatable, intent(out), optional :: confint(:,:) !! (nlags,2) if alpha present
        real(dp), allocatable :: values(:)        !! cross-correlations at lag 0,...,nlags-1
        type(ccf_results) :: res
        res = ccf_result(x, y, adjusted, fft, nlags, alpha)
        values = res%values
        if (present(status)) status = res%status
        if (present(confint)) then
            if (allocated(res%confint)) confint = res%confint
        end if
    end function ccf

    function ccf_result(x, y, adjusted, fft, nlags, alpha) result(res)
        !! statsmodels 0.15 CcfResult analogue, with explicit error status.
        real(dp), intent(in) :: x(:)                !! first series, n observations
        real(dp), intent(in) :: y(:)                !! second series, m observations
        logical, intent(in), optional :: adjusted  !! overlap-adjusted covariance (default true)
        logical, intent(in), optional :: fft       !! FFT convolution (default true)
        integer, intent(in), optional :: nlags     !! number of lags, 0..n (default n)
        real(dp), intent(in), optional :: alpha    !! confidence interval tail probability (0,1)
        type(ccf_results) :: res
        real(dp), allocatable :: covariance(:)
        real(dp) :: vx, vy, denom, halfwidth, nan
        integer :: n, m, h, stat
        logical :: constant_x, constant_y

        allocate(res%values(0))
        n = size(x)
        m = size(y)
        res%nobs_x = n
        res%nobs_y = m
        if (present(adjusted)) res%adjusted = adjusted
        if (present(fft)) res%fft = fft
        if (n < 1 .or. m < 1) then
            res%message = 'x and y must both have at least one observation'
            return
        end if
        h = n
        if (present(nlags)) h = nlags
        if (h < 0 .or. h > n) then
            res%message = 'nlags must be between zero and len(x)'
            return
        end if
        if (present(alpha)) then
            if (.not.ieee_is_finite(alpha)) then
                res%status = 2
                res%message = 'alpha must lie strictly between zero and one'
                return
            end if
            if (alpha <= 0.0_dp .or. alpha >= 1.0_dp) then
                res%status = 2
                res%message = 'alpha must lie strictly between zero and one'
                return
            end if
        end if
        res%nlags = h
        deallocate(res%values)
        allocate(res%values(h))
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%status = 1
            res%message = 'x and y must contain finite observations'
            res%values = nan
            return
        end if
        constant_x = maxval(x) == minval(x)
        constant_y = maxval(y) == minval(y)
        vx = sum((x - sum(x)/real(n,dp))**2)/real(n,dp)
        vy = sum((y - sum(y)/real(m,dp))**2)/real(m,dp)
        denom = sqrt(vx)*sqrt(vy)
        if (constant_x .or. constant_y .or. denom == 0.0_dp) then
            res%values = nan
            res%status = 3
            res%message = 'cross-correlation is undefined for zero variance'
        else
            covariance = ccovf(x, y, adjusted=res%adjusted, demean=.true., fft=res%fft, status=stat)
            if (stat /= 0) then
                res%values = nan
                res%status = stat
                res%message = 'could not compute cross-covariance'
                return
            end if
            res%values = covariance(1:h)/denom
            res%status = 0
            res%message = 'ok'
            if (.not.all(ieee_is_finite(res%values))) then
                res%status = 3
                res%message = 'one or more cross-correlations are undefined'
            end if
        end if
        if (present(alpha)) then
            allocate(res%confint(h,2))
            halfwidth = normal_ppf(1.0_dp-alpha/2.0_dp)/sqrt(real(n,dp))
            res%confint(:,1) = res%values - halfwidth
            res%confint(:,2) = res%values + halfwidth
        end if
    end function ccf_result

    subroutine positive_lag_fft(x, y, numerator)
        !! Full linear convolution with time-reversed y, sampled at indices m,...,m+n-1.
        real(dp), intent(in) :: x(:)          !! n centered or original observations
        real(dp), intent(in) :: y(:)          !! m centered or original observations
        real(dp), intent(out) :: numerator(:) !! n positive-lag cross-products (before normalization)
        complex(dp), allocatable :: a(:), b(:)
        integer :: n, m, nfft, k
        n = size(x)
        m = size(y)
        nfft = 1
        do while (nfft < n + m - 1)
            if (nfft > huge(nfft)/2) error stop 'ccovf: FFT length overflow'
            nfft = nfft * 2
        end do
        allocate(a(nfft), b(nfft))
        a = cmplx(0.0_dp,0.0_dp,kind=dp)
        b = cmplx(0.0_dp,0.0_dp,kind=dp)
        a(1:n) = cmplx(x,0.0_dp,kind=dp)
        b(1:m) = cmplx(y(m:1:-1),0.0_dp,kind=dp)
        call radix2_fft(a,.false.)
        call radix2_fft(b,.false.)
        a = a*b
        call radix2_fft(a,.true.)
        do k=0,n-1
            numerator(k+1) = real(a(m+k),kind=dp)
        end do
    end subroutine positive_lag_fft

    subroutine radix2_fft(a, inverse)
        !! In-place radix-2 Cooley-Tukey transform; inverse divides by n.
        complex(dp), intent(inout) :: a(:) !! power-of-two-length Fourier workspace
        logical, intent(in) :: inverse      !! true for inverse FFT
        integer :: n, i, j, bit, width, start, k, half
        real(dp) :: angle
        complex(dp) :: temporary, factor, factor_step, u, v
        n = size(a)
        j = 1
        do i=1,n
            if (i < j) then
                temporary = a(i)
                a(i) = a(j)
                a(j) = temporary
            end if
            bit = n/2
            do while (bit > 0)
                if (j <= bit) exit
                j = j - bit
                bit = bit/2
            end do
            j = j + bit
        end do
        width = 2
        do while (width <= n)
            half = width/2
            angle = -2.0_dp*acos(-1.0_dp)/real(width,dp)
            if (inverse) angle = -angle
            factor_step = cmplx(cos(angle),sin(angle),kind=dp)
            do start=1,n,width
                factor = cmplx(1.0_dp,0.0_dp,kind=dp)
                do k=0,half-1
                    u = a(start+k)
                    v = a(start+k+half)*factor
                    a(start+k) = u+v
                    a(start+k+half) = u-v
                    factor = factor*factor_step
                end do
            end do
            if (width == n) exit
            width = 2*width
        end do
        if (inverse) a = a/real(n,dp)
    end subroutine radix2_fft
end module statsmodels_crosscorr
