! SPDX-License-Identifier: MIT
! Real-valued fractional and seasonal lag polynomials for statsmodels.tsa.arima_process.
!
! Fractional coefficients use the stable binomial recurrence adopted by
! statsmodels 0.15.1.  In contrast to older scipy.special.gammaln formulas,
! the recurrence handles d <= 0 and integer values of d correctly.
module statsmodels_lag_polynomials
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: max_terms = 1000000

    public :: lpol_fima, lpol_fiar, lpol_sdiff
    public :: lpol_fima_result, lpol_fiar_result, lpol_sdiff_result
    public :: lpol2index, lpol2index_values, index2lpol, index2lpol_result
    public :: lag_polynomial_results, lag_polynomial_sparse

    type :: lag_polynomial_results
        !! Values at lags 0:n-1 and an explicit diagnostic status.
        real(dp), allocatable :: values(:)   !! Dense lag polynomial, lag zero first
        integer :: n = 0                     !! Length of the output sequence
        real(dp) :: d = 0.0_dp               !! Fractional integration exponent, if relevant
        integer :: period = 0                !! Seasonal period, if relevant
        integer :: status = 1                !! 0=OK; 1=invalid input; 3=numerical overflow
        character(len=160) :: message = 'Not evaluated'
    end type lag_polynomial_results

    type :: lag_polynomial_sparse
        !! Sparse lag-polynomial representation with zero-based lag indices.
        real(dp), allocatable :: coefficients(:) !! Nonzero lag coefficients
        integer, allocatable :: indices(:)       !! Zero-based nonzero lag numbers
        integer :: original_length = 0          !! Length of the dense source polynomial
        integer :: status = 1                   !! 0=OK, 1=nonfinite input
        character(len=160) :: message = 'Not evaluated'
    end type lag_polynomial_sparse

contains

    function lpol_fima(d,n,status) result(values)
        !! Return the first n coefficients of (1-L)**(-d), including lag zero.
        real(dp), intent(in) :: d             !! Fractional integration exponent (any finite real value)
        integer, intent(in), optional :: n    !! Number of coefficients, default 20; 0 <= n <= max_terms
        integer, intent(out), optional :: status !! 0=OK, 1=invalid, 3=nonfinite recurrence
        real(dp), allocatable :: values(:)   !! MA lag-polynomial coefficients
        type(lag_polynomial_results) :: res

        res = lpol_fima_result(d,n)
        if (present(status)) status = res%status
        if (allocated(res%values)) then
            values = res%values
        else
            allocate(values(0))
        end if
    end function lpol_fima

    function lpol_fiar(d,n,status) result(values)
        !! Return the first n coefficients of (1-L)**d, including lag zero.
        real(dp), intent(in) :: d             !! Fractional integration exponent (any finite real value)
        integer, intent(in), optional :: n    !! Number of coefficients, default 20; 0 <= n <= max_terms
        integer, intent(out), optional :: status !! 0=OK, 1=invalid, 3=nonfinite recurrence
        real(dp), allocatable :: values(:)   !! AR lag-polynomial coefficients
        type(lag_polynomial_results) :: res

        res = lpol_fiar_result(d,n)
        if (present(status)) status = res%status
        if (allocated(res%values)) then
            values = res%values
        else
            allocate(values(0))
        end if
    end function lpol_fiar

    function lpol_fima_result(d,n) result(res)
        !! Structured fractional MA coefficients, including diagnostic status.
        real(dp), intent(in) :: d             !! Fractional integration exponent
        integer, intent(in), optional :: n    !! Number of coefficients, default 20
        type(lag_polynomial_results) :: res !! Coefficients and diagnostic fields

        res = fractional_result(d,n,1.0_dp)
    end function lpol_fima_result

    function lpol_fiar_result(d,n) result(res)
        !! Structured fractional AR coefficients, including diagnostic status.
        real(dp), intent(in) :: d             !! Fractional integration exponent
        integer, intent(in), optional :: n    !! Number of coefficients, default 20
        type(lag_polynomial_results) :: res !! Coefficients and diagnostic fields

        res = fractional_result(d,n,-1.0_dp)
    end function lpol_fiar_result

    function fractional_result(d,n,sign_d) result(res)
        !! Binomial recurrence: c(0)=1, c(j)=c(j-1)*(j-1 +/- d)/j.
        real(dp), intent(in) :: d              !! Fractional integration exponent
        integer, intent(in), optional :: n     !! Number of coefficients
        real(dp), intent(in) :: sign_d         !! +1 for MA, -1 for AR
        type(lag_polynomial_results) :: res  !! Coefficients and diagnostic fields
        integer :: nterms, j
        real(dp) :: factor

        nterms = 20
        if (present(n)) nterms = n
        res%n = nterms
        res%d = d
        res%message = 'n must be between 0 and 1000000'
        if (nterms<0 .or. nterms>max_terms) return
        res%message = 'The fractional exponent d must be finite'
        if (.not.ieee_is_finite(d)) return
        allocate(res%values(nterms))
        if (nterms>0) res%values(1) = 1.0_dp
        do j=1,nterms-1
            factor = (real(j-1,dp)+sign_d*d)/real(j,dp)
            res%values(j+1) = res%values(j)*factor
            if (.not.ieee_is_finite(res%values(j+1))) then
                deallocate(res%values)
                res%status = 3
                res%message = 'Fractional coefficient recurrence overflowed'
                return
            end if
        end do
        res%status = 0
        res%message = 'OK'
    end function fractional_result

    function lpol_sdiff(s,status) result(values)
        !! Return the seasonal differencing polynomial (1-L**s).
        integer, intent(in) :: s               !! Positive integer seasonal period
        integer, intent(out), optional :: status !! 0=OK, 1=invalid seasonal period
        real(dp), allocatable :: values(:)    !! Length s+1, with 1 at lag 0 and -1 at lag s
        type(lag_polynomial_results) :: res

        res = lpol_sdiff_result(s)
        if (present(status)) status = res%status
        if (allocated(res%values)) then
            values = res%values
        else
            allocate(values(0))
        end if
    end function lpol_sdiff

    function lpol_sdiff_result(s) result(res)
        !! Structured seasonal differencing polynomial.
        integer, intent(in) :: s                !! Positive seasonal period, at most max_terms-1
        type(lag_polynomial_results) :: res  !! Coefficients, period, and status

        res%period = s
        res%message = 'Seasonal period must be between 1 and 999999'
        if (s<1 .or. s>=max_terms) return
        res%n = s+1
        allocate(res%values(s+1))
        res%values = 0.0_dp
        res%values(1) = 1.0_dp
        res%values(s+1) = -1.0_dp
        res%status = 0
        res%message = 'OK'
    end function lpol_sdiff_result

    function lpol2index(ar) result(res)
        !! Extract exactly nonzero coefficients with zero-based lag indices.
        real(dp), intent(in) :: ar(:)         !! Dense polynomial, including lag zero
        type(lag_polynomial_sparse) :: res  !! Nonzero coefficients and lag numbers
        integer :: j, k, count_nonzero

        res%original_length = size(ar)
        res%message = 'All polynomial coefficients must be finite'
        if (.not.all(ieee_is_finite(ar))) return
        count_nonzero = count(ar /= 0.0_dp)
        allocate(res%coefficients(count_nonzero),res%indices(count_nonzero))
        k=0
        do j=1,size(ar)
            if (ar(j)==0.0_dp) cycle
            k=k+1
            res%coefficients(k)=ar(j)
            res%indices(k)=j-1
        end do
        res%status=0
        res%message='OK'
    end function lpol2index

    subroutine lpol2index_values(ar,coefficients,indices,status)
        !! Return the nonzero coefficients and zero-based lag indices directly.
        real(dp), intent(in) :: ar(:)                 !! Dense lag polynomial
        real(dp), allocatable, intent(out) :: coefficients(:) !! Nonzero coefficients
        integer, allocatable, intent(out) :: indices(:)      !! Zero-based lag indices
        integer, intent(out), optional :: status      !! 0=OK, 1=nonfinite coefficients
        type(lag_polynomial_sparse) :: res

        res=lpol2index(ar)
        if (present(status)) status=res%status
        if (allocated(res%coefficients)) then
            coefficients=res%coefficients
            indices=res%indices
        else
            allocate(coefficients(0),indices(0))
        end if
    end subroutine lpol2index_values

    function index2lpol(coeffs,index,status) result(values)
        !! Expand sparse polynomial coefficients and zero-based lag indices.
        real(dp), intent(in) :: coeffs(:)            !! Coefficient for each supplied lag
        integer, intent(in) :: index(:)              !! Zero-based lag number for each coefficient
        integer, intent(out), optional :: status     !! 0=OK, 1=invalid input
        real(dp), allocatable :: values(:)           !! Full lag polynomial (zero entries inserted)
        type(lag_polynomial_results) :: res

        res=index2lpol_result(coeffs,index)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            values=res%values
        else
            allocate(values(0))
        end if
    end function index2lpol

    function index2lpol_result(coeffs,index) result(res)
        !! Expand lag-indexed coefficients, with last assignment winning for duplicate lags.
        real(dp), intent(in) :: coeffs(:)             !! Sparse polynomial coefficients
        integer, intent(in) :: index(:)               !! Nonnegative, zero-based lag numbers
        type(lag_polynomial_results) :: res         !! Full polynomial and diagnostics
        integer :: j, nterms

        res%message='Sparse coefficients and indices must have matching lengths'
        if (size(coeffs)/=size(index)) return
        res%message='Sparse polynomial coefficients must be finite'
        if (.not.all(ieee_is_finite(coeffs))) return
        res%message='Lag indices must be between 0 and 999999'
        if (any(index<0) .or. any(index>=max_terms)) return
        nterms=0
        if (size(index)>0) nterms=maxval(index)+1
        allocate(res%values(nterms))
        res%values=0.0_dp
        do j=1,size(index)
            res%values(index(j)+1)=coeffs(j)
        end do
        res%n=nterms
        res%status=0
        res%message='OK'
    end function index2lpol_result

end module statsmodels_lag_polynomials
