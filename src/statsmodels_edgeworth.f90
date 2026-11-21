! SPDX-License-Identifier: MIT
! Edgeworth-expanded normal distributions from a sequence of cumulants.
! Independent Fortran implementation of statsmodels.distributions.edgeworth (0.14.6).
module statsmodels_edgeworth
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private

    integer, parameter :: dp = real64
    integer, parameter :: max_upstream_cumulants = 6
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: root_two = sqrt(2.0_dp)
    real(dp), parameter :: normalizing_constant = sqrt(2.0_dp*pi)

    public :: edgeworth_normal_distribution, edgeworth_evaluation_result
    public :: expanded_normal, cumulant_from_moments

    type :: edgeworth_evaluation_result
        real(dp), allocatable :: values(:)  !! PDF, CDF, or survival values at evaluation points
        integer :: status = 1                !! 0 for success, nonzero for invalid inputs
        character(len=160) :: message = 'Not evaluated'
    end type edgeworth_evaluation_result

    type :: edgeworth_normal_distribution
        real(dp) :: mu = 0.0_dp               !! First cumulant: distribution location
        real(dp) :: sigma = 1.0_dp            !! Square root of the second cumulant
        real(dp), allocatable :: hermite_coefficients(:) !! Coefficients for H_0,H_1,...,H_k (probabilists' convention)
        integer :: status = 1                 !! 0 for valid initialization
        character(len=160) :: message = 'Not initialized'
    contains
        procedure :: pdf => edgeworth_pdf
        procedure :: cdf => edgeworth_cdf
        procedure :: sf => edgeworth_sf
    end type edgeworth_normal_distribution

contains

    pure function real_factorial(n) result(f)
        integer, intent(in) :: n            !! Factorial argument (nonnegative)
        real(dp) :: f
        integer :: j
        f = 1.0_dp
        do j = 2, n
            f = f * real(j,dp)
        end do
    end function real_factorial

    pure function choose_real(n,k) result(f)
        integer, intent(in) :: n            !! Upper binomial index (nonnegative)
        integer, intent(in) :: k            !! Lower binomial index (0 <= k <= n)
        real(dp) :: f
        integer :: j
        f = 1.0_dp
        do j = 1, min(k,n-k)
            f = f * real(n-j+1,dp) / real(j,dp)
        end do
    end function choose_real

    function cumulant_from_moments(moments, n, status) result(kappa)
        !! Return the n-th cumulant from the first n raw or zero-centered moments.
        !! Based on the cumulant-moment recurrence, extended beyond upstream's n<=4.
        real(dp), intent(in) :: moments(:)  !! E[X**j] for j=1,...,size(moments)
        integer, intent(in) :: n            !! Order of requested cumulant, 1 <= n <= 40
        integer, optional, intent(out) :: status !! 0 on success, 1 on invalid input
        real(dp) :: kappa
        real(dp) :: cum(40), term
        integer :: j, m

        kappa = ieee_value(0.0_dp, ieee_quiet_nan)
        if (present(status)) status = 1
        if (n<1 .or. n>40) return
        if (size(moments)<n) return
        if (.not.all(ieee_is_finite(moments(:n)))) return
        cum = 0.0_dp
        do m = 1, n
            term = moments(m)
            do j = 1, m-1
                term = term - choose_real(m-1,j-1) * cum(j) * moments(m-j)
            end do
            if (.not.ieee_is_finite(term)) return
            cum(m) = term
        end do
        kappa = cum(n)
        if (present(status)) status = 0
    end function cumulant_from_moments

    function expanded_normal(cumulants) result(dist)
        !! Construct the normal Edgeworth expansion from cumulants κ1,κ2,...,κk.
        !! For k=2,...,6 the Hermite coefficients reproduce statsmodels 0.14.6.
        !! A formal-power-series recurrence replaces enumeration of partitions.
        real(dp), intent(in) :: cumulants(:) !! Cumulants starting with mean and variance
        type(edgeworth_normal_distribution) :: dist
        real(dp) :: coeff_by_order(0:4,0:12), standardized(4)
        real(dp) :: coefficient
        integer :: n, nterms, s, m, h, max_degree

        n = size(cumulants)
        dist%message = 'Expected 2 to 6 cumulants'
        if (n<2 .or. n>max_upstream_cumulants) return
        dist%message = 'Cumulants must all be finite'
        if (.not.all(ieee_is_finite(cumulants))) return
        dist%message = 'Second cumulant (variance) must be positive'
        if (cumulants(2)<=0.0_dp) return
        dist%mu = cumulants(1)
        dist%sigma = sqrt(cumulants(2))
        dist%message = 'Standard deviation must be positive and finite'
        if (.not.ieee_is_finite(dist%sigma) .or. dist%sigma<=0.0_dp) return

        nterms = n-2
        max_degree = 3*nterms
        standardized = 0.0_dp
        do m = 1, nterms
            standardized(m) = (cumulants(m+2)/dist%sigma**(m+2))/real_factorial(m+2)
        end do
        dist%message = 'Standardized cumulants overflowed'
        if (.not.all(ieee_is_finite(standardized))) return

        ! [t**s H**h] exp(sum_m standardized(m)*t**m*H**(m+2)).
        ! Exponential-series differentiation yields the exact finite recurrence.
        coeff_by_order = 0.0_dp
        coeff_by_order(0,0) = 1.0_dp
        do s = 1, nterms
            do m = 1, s
                coefficient = real(m,dp) / real(s,dp) * standardized(m)
                do h = 0, 3*(s-m)
                    coeff_by_order(s,h+m+2) = coeff_by_order(s,h+m+2) + &
                        coefficient*coeff_by_order(s-m,h)
                end do
            end do
        end do
        allocate(dist%hermite_coefficients(max_degree+1))
        do h = 0, max_degree
            dist%hermite_coefficients(h+1) = sum(coeff_by_order(0:nterms,h))
        end do
        dist%message = 'Hermite coefficients overflowed'
        if (.not.all(ieee_is_finite(dist%hermite_coefficients))) then
            deallocate(dist%hermite_coefficients)
            return
        end if
        dist%status = 0
        dist%message = 'OK'
    end function expanded_normal

    function edgeworth_evaluate(dist, x, which) result(out)
        class(edgeworth_normal_distribution), intent(in) :: dist  !! Initialized Edgeworth distribution
        real(dp), intent(in) :: x(:)       !! Points at which to evaluate the distribution
        integer, intent(in) :: which      !! 1=PDF, 2=CDF, 3=survival function
        type(edgeworth_evaluation_result) :: out
        real(dp) :: herm(0:12), z, phi, poly, correction, normal_cdf, normal_sf
        integer :: i, j, degree

        out%message = 'Distribution has not been initialized'
        if (dist%status/=0 .or. .not.allocated(dist%hermite_coefficients)) return
        out%message = 'Evaluation points must be finite'
        if (.not.all(ieee_is_finite(x))) return
        degree = size(dist%hermite_coefficients)-1
        out%message = 'Unsupported polynomial degree or evaluation mode'
        if (degree<0 .or. degree>12 .or. which<1 .or. which>3) return
        allocate(out%values(size(x)))
        do i = 1, size(x)
            z = (x(i)-dist%mu) / dist%sigma
            ! This also avoids Hermite overflow in extreme normal tails.
            if (abs(z)>40.0_dp) then
                select case (which)
                case (1)
                    out%values(i) = 0.0_dp
                case (2)
                    out%values(i) = merge(1.0_dp,0.0_dp,z>0.0_dp)
                case (3)
                    out%values(i) = merge(0.0_dp,1.0_dp,z>0.0_dp)
                end select
                cycle
            end if
            herm = 0.0_dp
            herm(0) = 1.0_dp
            if (degree>0) herm(1) = z
            do j = 2, degree
                herm(j) = z*herm(j-1) - real(j-1,dp)*herm(j-2)
            end do
            phi = exp(-0.5_dp*z*z)/normalizing_constant
            poly = dot_product(dist%hermite_coefficients,herm(:degree))
            correction = 0.0_dp
            do j = 1, degree
                correction = correction - dist%hermite_coefficients(j+1)*herm(j-1)
            end do
            select case (which)
            case (1)
                out%values(i) = poly*phi/dist%sigma
            case (2)
                normal_cdf = 0.5_dp*erfc(-z/root_two)
                out%values(i) = normal_cdf + correction*phi
            case (3)
                normal_sf = 0.5_dp*erfc(z/root_two)
                out%values(i) = normal_sf - correction*phi
            end select
        end do
        out%message = 'Evaluation overflowed'
        if (.not.all(ieee_is_finite(out%values))) return
        out%status = 0
        out%message = 'OK'
    end function edgeworth_evaluate

    function edgeworth_pdf(dist, x) result(out)
        class(edgeworth_normal_distribution), intent(in) :: dist !! Edgeworth distribution
        real(dp), intent(in) :: x(:)      !! Evaluation locations
        type(edgeworth_evaluation_result) :: out
        out = edgeworth_evaluate(dist,x,1)
    end function edgeworth_pdf

    function edgeworth_cdf(dist, x) result(out)
        class(edgeworth_normal_distribution), intent(in) :: dist !! Edgeworth distribution
        real(dp), intent(in) :: x(:)      !! Evaluation locations
        type(edgeworth_evaluation_result) :: out
        out = edgeworth_evaluate(dist,x,2)
    end function edgeworth_cdf

    function edgeworth_sf(dist, x) result(out)
        class(edgeworth_normal_distribution), intent(in) :: dist !! Edgeworth distribution
        real(dp), intent(in) :: x(:)      !! Evaluation locations
        type(edgeworth_evaluation_result) :: out
        out = edgeworth_evaluate(dist,x,3)
    end function edgeworth_sf
end module statsmodels_edgeworth
