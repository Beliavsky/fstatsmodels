! SPDX-License-Identifier: MIT
! Theoretical ARMA autocovariances and autocorrelations.
! Implements statsmodels.tsa.arima_process.arma_acovf and arma_acf for real64.
module statsmodels_arma_process
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_arima_mle, only : schur_stable
    use statsmodels_arma_simulation, only : arma_generate_sample, arma_generate_sample_result, &
        arma_simulation_results, arma_innovation_generator, arma_periodogram, &
        arma_periodogram_result, arma_periodogram_results
    use statsmodels_levinson_durbin, only : levinson_durbin_result, levinson_durbin_results
    use statsmodels_arma_approx, only : deconvolve, deconvolve_result, deconvolve_values, &
        deconvolution_results, ar2arma, ar2arma_values, ar2arma_results
    use statsmodels_lag_polynomials, only : lpol_fima, lpol_fiar, lpol_sdiff, &
        lpol_fima_result, lpol_fiar_result, lpol_sdiff_result, &
        lpol2index, lpol2index_values, index2lpol, index2lpol_result, &
        lag_polynomial_results, lag_polynomial_sparse
    implicit none
    private
    integer, parameter :: dp=real64
    public :: arma_acovf, arma_acf, arma_acovf_result, arma_acf_result, arma_theoretical_results
    public :: arma_pacf, arma_pacf_result, arma_impulse_response, arma_impulse_response_result
    public :: arma2ma, arma2ar, arma2ma_result, arma2ar_result
    public :: arma_generate_sample, arma_generate_sample_result, arma_simulation_results
    public :: arma_innovation_generator, arma_periodogram, arma_periodogram_result, arma_periodogram_results
    public :: lpol_fima, lpol_fiar, lpol_sdiff, lpol_fima_result, lpol_fiar_result, lpol_sdiff_result
    public :: lpol2index, lpol2index_values, index2lpol, index2lpol_result
    public :: lag_polynomial_results, lag_polynomial_sparse
    public :: deconvolve, deconvolve_result, deconvolve_values, deconvolution_results
    public :: ar2arma, ar2arma_values, ar2arma_results

    type :: arma_theoretical_results
        !! Theoretical covariances or correlations at lags 0:nobs-1.
        real(dp), allocatable :: values(:)  !! lag-zero through requested highest lag
        integer :: nobs=0                   !! requested number of output terms
        integer :: ar_order=0               !! degree of autoregressive polynomial
        integer :: ma_order=0               !! degree of moving-average polynomial
        real(dp) :: sigma2=1.0_dp           !! variance of the driving white noise
        integer :: status=1                 !! 0=OK, 1=invalid, 2=nonstationary, 3=singular
        character(len=160) :: message='Not evaluated'
    end type arma_theoretical_results

contains

    function arma_acovf(ar,ma,nobs,sigma2,status) result(covariance)
        !! Return stationary theoretical ARMA autocovariances (lag zero first).
        real(dp), intent(in) :: ar(:)                  !! AR polynomial, including coefficient for lag zero
        real(dp), intent(in) :: ma(:)                  !! MA polynomial, including coefficient for lag zero
        integer, intent(in), optional :: nobs          !! number of covariance terms, default 10
        real(dp), intent(in), optional :: sigma2       !! innovation variance, default 1.0
        integer, intent(out), optional :: status       !! 0=OK; 1=invalid; 2=nonstationary; 3=singular
        real(dp), allocatable :: covariance(:)        !! autocovariances for lags 0:nobs-1
        type(arma_theoretical_results) :: res
        res=arma_acovf_result(ar,ma,nobs,sigma2)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            covariance=res%values
        else
            allocate(covariance(0))
        end if
    end function arma_acovf

    function arma_acf(ar,ma,lags,status) result(correlation)
        !! Return stationary theoretical ARMA autocorrelations (lag zero first).
        real(dp), intent(in) :: ar(:)                  !! AR polynomial with zero-lag coefficient
        real(dp), intent(in) :: ma(:)                  !! MA polynomial with zero-lag coefficient
        integer, intent(in), optional :: lags          !! number of autocorrelation terms, default 10
        integer, intent(out), optional :: status       !! 0=OK, otherwise an input/variance failure
        real(dp), allocatable :: correlation(:)       !! autocorrelations at lags 0:lags-1
        type(arma_theoretical_results) :: res
        res=arma_acf_result(ar,ma,lags)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            correlation=res%values
        else
            allocate(correlation(0))
        end if
    end function arma_acf

    function arma_acf_result(ar,ma,lags) result(res)
        !! Calculate theoretical autocorrelations with diagnostic metadata.
        real(dp), intent(in) :: ar(:)                  !! AR polynomial (including lag zero)
        real(dp), intent(in) :: ma(:)                  !! MA polynomial (including lag zero)
        integer, intent(in), optional :: lags          !! number of output terms, default 10
        type(arma_theoretical_results) :: res          !! values and diagnostic status
        real(dp) :: v0
        res=arma_acovf_result(ar,ma,nobs=lags,sigma2=1.0_dp)
        if (res%status/=0) return
        if (res%nobs==0) return
        v0=res%values(1)
        if (.not.ieee_is_finite(v0) .or. v0<=0.0_dp) then
            res%status=3
            res%message='Zero or invalid lag-zero variance; ACF is undefined'
            deallocate(res%values)
            return
        end if
        res%values=res%values/v0
        res%values(1)=1.0_dp
        if (.not.all(ieee_is_finite(res%values))) then
            res%status=3
            res%message='Theoretical correlations are not finite'
            deallocate(res%values)
        end if
    end function arma_acf_result

    function arma_acovf_result(ar,ma,nobs,sigma2) result(res)
        !! Compute gamma(0:m-1) from the Brockwell-Davis linear equations.
        !! For higher lags, use the homogeneous autoregressive recurrence.
        !! AR and MA coefficients include lag zero, in the statsmodels sign convention.
        real(dp), intent(in) :: ar(:)                  !! 1 - phi(1)*L - ... - phi(p)*L**p
        real(dp), intent(in) :: ma(:)                  !! 1 + theta(1)*L + ... + theta(q)*L**q
        integer, intent(in), optional :: nobs          !! number of terms, default 10; may be zero
        real(dp), intent(in), optional :: sigma2       !! nonnegative variance, default 1.0
        type(arma_theoretical_results) :: res          !! autocovariances with diagnostics
        real(dp), allocatable :: a(:,:), b(:), psi(:), cov(:), solution(:)
        real(dp) :: variance, scalar
        integer :: p,q,m,n,k,j,l
        logical :: solved

        n=10
        if (present(nobs)) n=nobs
        res%nobs=n
        variance=1.0_dp
        if (present(sigma2)) variance=sigma2
        res%sigma2=variance
        p=size(ar)-1
        q=size(ma)-1
        res%ar_order=p
        res%ma_order=q
        res%message='AR and MA polynomials must contain lag-zero coefficients'
        if (p<0 .or. q<0) return
        res%message='nobs must be nonnegative and polynomial orders at most 511'
        if (n<0 .or. max(p,q)>511) return
        res%message='All polynomial coefficients and sigma2 must be finite'
        if (.not.all(ieee_is_finite(ar)) .or. .not.all(ieee_is_finite(ma))) return
        if (.not.ieee_is_finite(variance)) return
        res%message='AR lag-zero coefficient must be nonzero, and sigma2 nonnegative'
        if (abs(ar(1))<=tiny(1.0_dp) .or. variance<0.0_dp) return
        if (p>0) then
            res%message='AR polynomial is not strictly stationary'
            if (.not.schur_stable(-ar(2:)/ar(1))) then
                res%status=2
                return
            end if
        end if
        res%message='OK'
        if (n==0) then
            allocate(res%values(0))
            res%status=0
            return
        end if
        if (p==0 .and. q==0) then
            ! statsmodels explicitly short-circuits this case to sigma2.
            allocate(res%values(n))
            res%values=0.0_dp
            res%values(1)=variance
            res%status=0
            return
        end if

        m=max(p,q)+1
        allocate(a(0:m-1,0:m-1),b(0:m-1),psi(0:m-1),cov(0:max(n,m)-1))
        a=0.0_dp
        b=0.0_dp
        psi=0.0_dp
        cov=0.0_dp
        do k=0,m-1
            scalar=0.0_dp
            if (k<=q) scalar=ma(k+1)
            do j=1,min(k,p)
                scalar=scalar-ar(j+1)*psi(k-j)
            end do
            psi(k)=scalar/ar(1)
        end do
        do k=0,m-1
            do j=0,k
                if (k-j<=p) a(k,j)=ar(k-j+1)
            end do
            do j=1,m-k-1
                if (k+j<=p) a(k,j)=a(k,j)+ar(k+j+1)
            end do
            if (k<=q) then
                do l=0,q-k
                    b(k)=b(k)+variance*ma(k+l+1)*psi(l)
                end do
            end if
        end do
        call solve_pivot(a,b,solution,solved)
        res%message='Covariance linear system is singular or ill conditioned'
        if (.not.solved) then
            res%status=3
            return
        end if
        cov(0:m-1)=solution
        do k=m,n-1
            do j=1,p
                cov(k)=cov(k)-ar(j+1)*cov(k-j)/ar(1)
            end do
        end do
        res%message='Theoretical autocovariances are not finite'
        if (.not.all(ieee_is_finite(cov(0:n-1)))) then
            res%status=3
            return
        end if
        allocate(res%values(n))
        res%values=cov(0:n-1)
        res%status=0
        res%message='OK'
    end function arma_acovf_result

    subroutine solve_pivot(matrix,rhs,solution,success)
        !! Solve a dense real system with scaled pivot checks and partial pivoting.
        real(dp), intent(in) :: matrix(0:,0:)       !! square matrix of initial covariance equations
        real(dp), intent(in) :: rhs(0:)             !! right-hand side
        real(dp), allocatable, intent(out) :: solution(:) !! solution (zero-based)
        logical, intent(out) :: success             !! true when nonsingular and finite
        real(dp), allocatable :: a(:,:), b(:)
        real(dp) :: scale, pivot, factor, tmp
        integer :: n,k,i,pivot_row
        n=size(rhs)
        success=.false.
        if (size(matrix,1)/=n .or. size(matrix,2)/=n) return
        allocate(a(0:n-1,0:n-1),b(0:n-1),solution(0:n-1))
        a=matrix
        b=rhs
        solution=0.0_dp
        scale=maxval(abs(a))
        if (.not.ieee_is_finite(scale) .or. scale<=tiny(1.0_dp)) return
        do k=0,n-1
            pivot_row=k-1+maxloc(abs(a(k:n-1,k)),dim=1)
            pivot=a(pivot_row,k)
            if (.not.ieee_is_finite(pivot)) return
            if (abs(pivot)<=64.0_dp*epsilon(1.0_dp)*scale) return
            if (pivot_row/=k) then
                do i=k,n-1
                    tmp=a(k,i)
                    a(k,i)=a(pivot_row,i)
                    a(pivot_row,i)=tmp
                end do
                tmp=b(k)
                b(k)=b(pivot_row)
                b(pivot_row)=tmp
            end if
            do i=k+1,n-1
                factor=a(i,k)/a(k,k)
                a(i,k)=0.0_dp
                a(i,k+1:n-1)=a(i,k+1:n-1)-factor*a(k,k+1:n-1)
                b(i)=b(i)-factor*b(k)
            end do
        end do
        do i=n-1,0,-1
            solution(i)=(b(i)-sum(a(i,i+1:n-1)*solution(i+1:n-1)))/a(i,i)
        end do
        success=all(ieee_is_finite(solution))
    end subroutine solve_pivot

    function arma_impulse_response(ar,ma,leads,status) result(impulse)
        !! ARMA impulse response: coefficients of MA(L)/AR(L), lag zero first.
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: leads   !! number of output coefficients, default 100
        integer, intent(out), optional :: status !! 0=OK, 1=invalid input, 3=nonfinite recursion
        real(dp), allocatable :: impulse(:)      !! coefficients at lags 0:leads-1
        type(arma_theoretical_results) :: res

        res=arma_impulse_response_result(ar,ma,leads)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            impulse=res%values
        else
            allocate(impulse(0))
        end if
    end function arma_impulse_response

    function arma_impulse_response_result(ar,ma,leads) result(res)
        !! Formal quotient MA(z)/AR(z) from causal polynomial division.
        !! Unlike theoretical ACOVF/PACF, does not require AR stationarity or MA invertibility.
        real(dp), intent(in) :: ar(:)             !! AR lag polynomial with nonzero lag-zero coefficient
        real(dp), intent(in) :: ma(:)             !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: leads    !! number of terms (default 100; zero allowed)
        type(arma_theoretical_results) :: res    !! output values and diagnostics
        real(dp) :: coeff
        integer :: n,p,q,k,j

        n=100
        if (present(leads)) n=leads
        p=size(ar)-1
        q=size(ma)-1
        res%nobs=n
        res%ar_order=p
        res%ma_order=q
        res%message='Both AR and MA lag-polynomial arrays must be nonempty'
        if (p<0 .or. q<0) return
        res%message='leads must be nonnegative and no greater than 1000000'
        if (n<0 .or. n>1000000) return
        res%message='Lag-polynomial coefficients must be finite'
        if (.not.all(ieee_is_finite(ar)) .or. .not.all(ieee_is_finite(ma))) return
        res%message='The AR lag-zero coefficient must be nonzero'
        if (abs(ar(1))<=tiny(1.0_dp)) return
        allocate(res%values(n))
        res%values=0.0_dp
        do k=0,n-1
            coeff=0.0_dp
            if (k<=q) coeff=ma(k+1)
            do j=1,min(k,p)
                coeff=coeff-ar(j+1)*res%values(k-j+1)
            end do
            coeff=coeff/ar(1)
            if (.not.ieee_is_finite(coeff)) then
                res%status=3
                res%message='The MA or AR representation diverged to a nonfinite value'
                deallocate(res%values)
                return
            end if
            res%values(k+1)=coeff
        end do
        res%status=0
        res%message='OK'
    end function arma_impulse_response_result

    function arma2ma(ar,ma,lags,status) result(coefficients)
        !! Finite MA(infinity) representation of ARMA: same as impulse response.
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: lags    !! number of coefficients, default 100
        integer, intent(out), optional :: status !! 0=OK, 1=invalid, 3=nonfinite
        real(dp), allocatable :: coefficients(:) !! finite MA approximation, lag zero first
        type(arma_theoretical_results) :: res

        res=arma2ma_result(ar,ma,lags)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            coefficients=res%values
        else
            allocate(coefficients(0))
        end if
    end function arma2ma

    function arma2ma_result(ar,ma,lags) result(res)
        !! Structured finite MA approximation, preserving input ARMA orders.
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial with lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial with lag zero
        integer, intent(in), optional :: lags    !! number of coefficients, default 100
        type(arma_theoretical_results) :: res   !! output values, status, metadata

        res=arma_impulse_response_result(ar,ma,lags)
    end function arma2ma_result

    function arma2ar(ar,ma,lags,status) result(coefficients)
        !! Finite AR(infinity) lag polynomial: expansion of AR(L)/MA(L).
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: lags    !! number of coefficients, default 100
        integer, intent(out), optional :: status !! 0=OK, 1=invalid, 3=nonfinite
        real(dp), allocatable :: coefficients(:) !! AR approximation, lag zero first
        type(arma_theoretical_results) :: res

        res=arma2ar_result(ar,ma,lags)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            coefficients=res%values
        else
            allocate(coefficients(0))
        end if
    end function arma2ar

    function arma2ar_result(ar,ma,lags) result(res)
        !! AR approximation obtained by reversing the lag-polynomial division.
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: lags    !! number of coefficients, default 100
        type(arma_theoretical_results) :: res   !! output values and status

        res=arma_impulse_response_result(ma,ar,lags)
        res%ar_order=size(ar)-1
        res%ma_order=size(ma)-1
    end function arma2ar_result

    function arma_pacf(ar,ma,lags,status) result(correlation)
        !! Theoretical ARMA partial autocorrelations using Levinson-Durbin.
        real(dp), intent(in) :: ar(:)            !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)            !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: lags    !! number of values, default 10
        integer, intent(out), optional :: status !! 0=OK, 1=invalid, 2=nonstationary, 3=singular
        real(dp), allocatable :: correlation(:)  !! PACF at lags 0:lags-1
        type(arma_theoretical_results) :: res

        res=arma_pacf_result(ar,ma,lags)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            correlation=res%values
        else
            allocate(correlation(0))
        end if
    end function arma_pacf

    function arma_pacf_result(ar,ma,lags) result(res)
        !! Exact theoretical PACF by Yule-Walker / Levinson-Durbin recursion.
        !! Uses the covariance system in arma_acf_result for stationary models.
        real(dp), intent(in) :: ar(:)             !! AR lag polynomial, including lag zero
        real(dp), intent(in) :: ma(:)             !! MA lag polynomial, including lag zero
        integer, intent(in), optional :: lags     !! number of terms, default 10
        type(arma_theoretical_results) :: res    !! PACF sequence and status metadata
        type(levinson_durbin_results) :: ld
        integer :: n

        n=10
        if (present(lags)) n=lags
        res=arma_acf_result(ar,ma,lags=n)
        if (res%status/=0 .or. n==0) return
        ld=levinson_durbin_result(res%values,nlags=n-1,isacov=.true.)
        if (ld%status/=0) then
            res%status=3
            res%message='Theoretical Yule-Walker system has nonpositive innovation variance'
            deallocate(res%values)
            return
        end if
        res%values=ld%pacf
        res%status=0
        res%message='OK'
    end function arma_pacf_result

end module statsmodels_arma_process
