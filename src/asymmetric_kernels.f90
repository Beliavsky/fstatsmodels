! SPDX-License-Identifier: MIT
! Independent Fortran implementation of selected asymmetric kernels from
! statsmodels.nonparametric.kernels_asymmetric (statsmodels 0.14.6).
! Underlying statistical formulas follow the cited works of Chen, Scaillet,
! Bouezmarni and Scaillet, Jin and Kawczak, and others. No Python code copied.
module statsmodels_asymmetric_kernels
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_incomplete_beta, only : betaincc
    use scifort_incomplete_gamma, only : gammaincc, gammainc
    use scifort_normal, only : normal_sf, normal_cdf, normal_logcdf, normal_pdf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi_dp = acos(-1.0_dp)

    public :: asymmetric_kernel_result, pdf_kernel_asym, cdf_kernel_asym
    public :: kernel_pdf_beta, kernel_cdf_beta
    public :: kernel_pdf_beta2, kernel_cdf_beta2
    public :: kernel_pdf_gamma, kernel_cdf_gamma
    public :: kernel_pdf_gamma2, kernel_cdf_gamma2
    public :: kernel_pdf_invgamma, kernel_cdf_invgamma
    public :: kernel_pdf_invgauss, kernel_cdf_invgauss
    public :: kernel_pdf_recipinvgauss, kernel_cdf_recipinvgauss
    public :: kernel_pdf_bs, kernel_cdf_bs
    public :: kernel_pdf_lognorm, kernel_cdf_lognorm
    public :: kernel_pdf_weibull, kernel_cdf_weibull

    type :: asymmetric_kernel_result
        real(dp), allocatable :: values(:) !! estimated density/CDF, one per evaluation point
        integer :: status = 1               !! 0 success, nonzero invalid input
        character(len=180) :: message = 'Not computed' !! validation or outcome
    end type asymmetric_kernel_result

contains

    function pdf_kernel_asym(x, sample, bw, kernel_type, weights) result(out)
        real(dp), intent(in) :: x(:)            !! nonnegative evaluation locations, m
        real(dp), intent(in) :: sample(:)       !! sample observations, n
        real(dp), intent(in) :: bw              !! strictly positive bandwidth
        character(len=*), intent(in) :: kernel_type !! beta, beta2, gamma, etc.
        real(dp), intent(in), optional :: weights(:) !! raw nonnegative mixture weights, n
        type(asymmetric_kernel_result) :: out

        out = evaluate_asymmetric(x, sample, bw, kernel_type, weights, .false.)
    end function pdf_kernel_asym

    function cdf_kernel_asym(x, sample, bw, kernel_type, weights) result(out)
        real(dp), intent(in) :: x(:)            !! nonnegative evaluation locations, m
        real(dp), intent(in) :: sample(:)       !! sample observations, n
        real(dp), intent(in) :: bw              !! strictly positive bandwidth
        character(len=*), intent(in) :: kernel_type !! beta, beta2, gamma, etc.
        real(dp), intent(in), optional :: weights(:) !! raw nonnegative mixture weights, n
        type(asymmetric_kernel_result) :: out

        out = evaluate_asymmetric(x, sample, bw, kernel_type, weights, .true.)
    end function cdf_kernel_asym

    function evaluate_asymmetric(x, sample, bw, kernel_type, weights, cumulative) result(out)
        real(dp), intent(in) :: x(:)           !! evaluation locations
        real(dp), intent(in) :: sample(:)      !! observations
        real(dp), intent(in) :: bw             !! bandwidth
        character(len=*), intent(in) :: kernel_type !! kernel family name
        real(dp), intent(in), optional :: weights(:) !! raw weights, not normalized
        logical, intent(in) :: cumulative     !! true to evaluate estimated CDF
        type(asymmetric_kernel_result) :: out
        real(dp) :: w, value, estimate
        integer :: i, j, n
        character(len=:), allocatable :: kind

        out%message = 'Both sample and x must be nonempty'
        n = size(sample)
        if (n < 1 .or. size(x) < 1) return
        out%message = 'Bandwidth must be finite and positive'
        if (.not. ieee_is_finite(bw)) return
        if (bw <= 0.0_dp) return
        out%message = 'Sample and evaluation locations must be finite'
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(sample))) return
        kind = lowercase(trim(adjustl(kernel_type)))
        out%message = 'Unsupported kernel type'
        select case (kind)
        case ('beta', 'beta2', 'gamma', 'gamma2', 'invgamma', 'invgauss', &
              'recipinvgauss', 'bs', 'lognorm', 'weibull')
        case default
            return
        end select
        out%message = 'Sample must be strictly positive and evaluation locations nonnegative'
        if (any(sample <= 0.0_dp) .or. any(x < 0.0_dp)) return
        if (kind == 'beta' .or. kind == 'beta2') then
            out%message = 'Beta-kernel samples must lie strictly between 0 and 1'
            if (any(sample >= 1.0_dp)) return
            out%message = 'Beta-kernel evaluation points must be between 0 and 1'
            if (any(x > 1.0_dp)) return
        else if (kind /= 'gamma' .and. kind /= 'gamma2') then
            out%message = 'This kernel needs strictly positive evaluation locations'
            if (any(x <= 0.0_dp)) return
        end if
        if (kind == 'recipinvgauss') then
            out%message = 'Reciprocal inverse Gaussian requires x > bw'
            if (any(x <= bw)) return
        end if
        if (present(weights)) then
            out%message = 'Weights must have the same size as the sample'
            if (size(weights) /= n) return
            out%message = 'Weights must be finite and nonnegative'
            if (.not. all(ieee_is_finite(weights))) return
            if (any(weights < 0.0_dp)) return
        end if
        allocate(out%values(size(x)))
        out%values = 0.0_dp
        do i = 1, size(x)
            estimate = 0.0_dp
            do j = 1, n
                w = 1.0_dp / real(n,dp)
                if (present(weights)) w = weights(j)
                value = asymmetric_component(x(i), sample(j), bw, kind, cumulative)
                if (.not. ieee_is_finite(value)) then
                    out%message = 'Nonfinite component (check bandwidth and kernel domain)'
                    deallocate(out%values)
                    return
                end if
                estimate = estimate + w * value
            end do
            out%values(i) = estimate
        end do
        out%status = 0
        out%message = 'OK'
    end function evaluate_asymmetric

    pure function lowercase(value) result(lower)
        character(len=*), intent(in) :: value !! input kernel family name
        character(len=len(value)) :: lower
        integer :: i, c
        lower = value
        do i = 1, len(value)
            c = iachar(lower(i:i))
            if (c >= iachar('A') .and. c <= iachar('Z')) lower(i:i) = achar(c+32)
        end do
    end function lowercase

    pure elemental function asymmetric_component(x, sample, bw, kind, cumulative) result(value)
        real(dp), intent(in) :: x           !! evaluation point
        real(dp), intent(in) :: sample      !! observation in sample
        real(dp), intent(in) :: bw          !! bandwidth
        character(len=*), intent(in) :: kind !! kernel family
        logical, intent(in) :: cumulative  !! return CDF contribution if true
        real(dp) :: value
        real(dp) :: a, b, shape, scale, z, lambda, mu, t, e_term, z2, s, term

        value = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(sample) .or. &
            .not. ieee_is_finite(bw)) return
        if (bw <= 0.0_dp .or. x < 0.0_dp) return
        if (kind=='beta' .or. kind=='beta2') then
            if (x > 1.0_dp) return
        else if (kind /= 'gamma' .and. kind /= 'gamma2') then
            if (x<=0.0_dp) return
        end if
        if (kind=='recipinvgauss' .and. x<=bw) return
        if (sample <= 0.0_dp) then
            value = 0.0_dp
            if (cumulative) value = 1.0_dp
            return
        end if
        select case (kind)
        case ('beta','beta2')
            if (kind == 'beta') then
                a = x / bw + 1.0_dp
                b = (1.0_dp - x) / bw + 1.0_dp
            else
                a = x / bw
                b = (1.0_dp - x) / bw
                if (x < 2.0_dp * bw) then
                    a = 2.0_dp*bw*bw + 2.5_dp - sqrt(4.0_dp*bw**4+6.0_dp*bw*bw+2.25_dp-x*x-x/bw)
                else if (x > 1.0_dp - 2.0_dp*bw) then
                    s = 1.0_dp - x
                    b = 2.0_dp*bw*bw + 2.5_dp - sqrt(4.0_dp*bw**4+6.0_dp*bw*bw+2.25_dp-s*s-s/bw)
                end if
            end if
            if (a<=0.0_dp .or. b<=0.0_dp) return
            if (sample >= 1.0_dp) then
                value = 0.0_dp
            else if (cumulative) then
                value = betaincc(a,b,sample)
            else
                value = exp((a-1.0_dp)*log(sample)+(b-1.0_dp)*log(1.0_dp-sample) &
                    +log_gamma(a+b)-log_gamma(a)-log_gamma(b))
            end if
        case ('gamma','gamma2')
            shape = x / bw + 1.0_dp
            if (kind == 'gamma2') then
                if (x < 2.0_dp*bw) then
                    shape = (x/bw)**2 + 1.0_dp
                else
                    shape = x/bw
                end if
            end if
            if (shape <= 0.0_dp) return
            if (cumulative) then
                value = gammaincc(shape, sample/bw)
            else
                value = exp((shape-1.0_dp)*log(sample)-sample/bw &
                    -log_gamma(shape)-shape*log(bw))
            end if
        case ('invgamma')
            shape = 1.0_dp/bw + 1.0_dp
            scale = x/bw
            if (cumulative) then
                value = gammainc(shape, scale/sample)
            else
                value = exp(shape*log(scale)-log_gamma(shape) &
                    -(shape+1.0_dp)*log(sample)-scale/sample)
            end if
        case ('invgauss')
            mu = x
            lambda = 1.0_dp/bw
            if (cumulative) then
                value = invgauss_survival(sample,mu,lambda)
            else
                value = invgauss_density(sample,mu,lambda)
            end if
        case ('recipinvgauss')
            mu = 1.0_dp/(x-bw)
            lambda = 1.0_dp/bw
            if (cumulative) then
                value = invgauss_cumulative(1.0_dp/sample,mu,lambda)
            else
                value = invgauss_density(1.0_dp/sample,mu,lambda)/sample**2
            end if
        case ('bs')
            z = (sqrt(sample/x)-sqrt(x/sample))/bw
            if (cumulative) then
                value = normal_sf(z)
            else
                value = normal_pdf(z) * (sqrt(sample/x)+sqrt(x/sample))/(2.0_dp*bw*sample)
            end if
        case ('lognorm')
            shape = sqrt(4.0_dp*log(1.0_dp+bw))
            z = log(sample/x)/shape
            if (cumulative) then
                value = normal_sf(z)
            else
                value = normal_pdf(z)/(shape*sample)
            end if
        case ('weibull')
            shape = 1.0_dp/bw
            scale = x/exp(log_gamma(1.0_dp+bw))
            t = (sample/scale)**shape
            if (cumulative) then
                value = exp(-t)
            else
                value = shape/scale*(sample/scale)**(shape-1.0_dp)*exp(-t)
            end if
        end select
    end function asymmetric_component

    pure elemental function invgauss_density(t, mu, lambda) result(y)
        real(dp), intent(in) :: t       !! positive evaluation point
        real(dp), intent(in) :: mu      !! positive inverse Gaussian mean
        real(dp), intent(in) :: lambda  !! positive inverse Gaussian shape
        real(dp) :: y

        y = exp(0.5_dp*(log(lambda)-log(2.0_dp*pi_dp)-3.0_dp*log(t)) &
            -lambda*(t-mu)**2/(2.0_dp*mu*mu*t))
    end function invgauss_density

    pure elemental function invgauss_cumulative(t, mu, lambda) result(y)
        real(dp), intent(in) :: t       !! positive evaluation point
        real(dp), intent(in) :: mu      !! positive inverse Gaussian mean
        real(dp), intent(in) :: lambda  !! positive inverse Gaussian shape
        real(dp) :: y, z, z2, tail_term

        z = sqrt(lambda/t)*(t/mu-1.0_dp)
        z2 = -sqrt(lambda/t)*(t/mu+1.0_dp)
        tail_term = exp(2.0_dp*lambda/mu + normal_logcdf(z2))
        y = min(1.0_dp,max(0.0_dp,normal_cdf(z)+tail_term))
    end function invgauss_cumulative

    pure elemental function invgauss_survival(t, mu, lambda) result(y)
        real(dp), intent(in) :: t       !! positive evaluation point
        real(dp), intent(in) :: mu      !! positive inverse Gaussian mean
        real(dp), intent(in) :: lambda  !! positive inverse Gaussian shape
        real(dp) :: y, z, z2, tail_term

        z = sqrt(lambda/t)*(t/mu-1.0_dp)
        z2 = -sqrt(lambda/t)*(t/mu+1.0_dp)
        tail_term = exp(2.0_dp*lambda/mu+normal_logcdf(z2))
        y = min(1.0_dp,max(0.0_dp,normal_sf(z)-tail_term))
    end function invgauss_survival

    pure elemental function kernel_pdf_beta(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'beta', .false.)
    end function kernel_pdf_beta

    pure elemental function kernel_cdf_beta(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'beta', .true.)
    end function kernel_cdf_beta

    pure elemental function kernel_pdf_beta2(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'beta2', .false.)
    end function kernel_pdf_beta2

    pure elemental function kernel_cdf_beta2(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'beta2', .true.)
    end function kernel_cdf_beta2

    pure elemental function kernel_pdf_gamma(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'gamma', .false.)
    end function kernel_pdf_gamma

    pure elemental function kernel_cdf_gamma(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'gamma', .true.)
    end function kernel_cdf_gamma

    pure elemental function kernel_pdf_gamma2(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'gamma2', .false.)
    end function kernel_pdf_gamma2

    pure elemental function kernel_cdf_gamma2(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'gamma2', .true.)
    end function kernel_cdf_gamma2

    pure elemental function kernel_pdf_invgamma(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'invgamma', .false.)
    end function kernel_pdf_invgamma

    pure elemental function kernel_cdf_invgamma(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'invgamma', .true.)
    end function kernel_cdf_invgamma

    pure elemental function kernel_pdf_invgauss(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'invgauss', .false.)
    end function kernel_pdf_invgauss

    pure elemental function kernel_cdf_invgauss(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'invgauss', .true.)
    end function kernel_cdf_invgauss

    pure elemental function kernel_pdf_recipinvgauss(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'recipinvgauss', .false.)
    end function kernel_pdf_recipinvgauss

    pure elemental function kernel_cdf_recipinvgauss(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'recipinvgauss', .true.)
    end function kernel_cdf_recipinvgauss

    pure elemental function kernel_pdf_bs(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'bs', .false.)
    end function kernel_pdf_bs

    pure elemental function kernel_cdf_bs(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'bs', .true.)
    end function kernel_cdf_bs

    pure elemental function kernel_pdf_lognorm(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'lognorm', .false.)
    end function kernel_pdf_lognorm

    pure elemental function kernel_cdf_lognorm(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'lognorm', .true.)
    end function kernel_cdf_lognorm

    pure elemental function kernel_pdf_weibull(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'weibull', .false.)
    end function kernel_pdf_weibull

    pure elemental function kernel_cdf_weibull(x, sample, bw) result(value)
        real(dp), intent(in) :: x      !! evaluation point
        real(dp), intent(in) :: sample !! sample observation
        real(dp), intent(in) :: bw     !! positive bandwidth
        real(dp) :: value

        value = asymmetric_component(x, sample, bw, 'weibull', .true.)
    end function kernel_cdf_weibull

end module statsmodels_asymmetric_kernels
