! SPDX-License-Identifier: MIT
! Innovations-method, non-maximum-likelihood ARMA(p,q) parameter estimation.
!
! Corresponds to statsmodels.tsa.arima.estimators.innovations.innovations.
module statsmodels_innovations_estimator
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_innovations, only : innovations_algo, innovations_results
    implicit none
    private
    integer, parameter :: dp = real64

    public :: innovations, innovations_ma_fit, innovations_estimation_results

    type :: innovations_estimation_results
        !! Estimates for ARMA(ar_order,q), q=0 through ma_order.
        !! The i-th Fortran row corresponds to the ARMA(ar_order,i-1) model.
        real(dp), allocatable :: ar(:,:)      !! (ma_order+1, ar_order); AR coefficients for each MA order
        real(dp), allocatable :: ma(:,:)      !! (ma_order+1, ma_order); leading coefficients for each order
        real(dp), allocatable :: sigma2(:)    !! (ma_order+1); innovation variance for orders 0, ..., ma_order
        real(dp), allocatable :: acov(:)      !! (recursion_level+1); biased sample autocovariance, lags 0, ..., recursion_level
        real(dp) :: mean = 0.0_dp            !! mean removed at estimator level if demean=.true.
        integer :: ar_order = 0             !! requested AR order
        integer :: recursion_level = 0      !! maximum recursion level (m)
        integer :: ma_order = 0             !! maximum requested MA order
        integer :: nobs = 0                 !! number of observations
        integer :: status = 1               !! 0=success, 1=invalid data, 2=invalid order, 3=recursion failure
        character(len=160) :: message = 'Not evaluated' !! status description
    contains
        procedure :: coefficients => innovations_coefficients
        procedure :: ar_coefficients => innovations_ar_coefficients
    end type innovations_estimation_results

contains

    function innovations(endog, ma_order, demean, ar_order, m) result(fit)
        !! Estimate all ARMA(p,j), j=0,...,q, from biased sample autocovariances.
        !! With p>0 or explicit m, use a common long-MA recursion at level m.
        !! Otherwise preserve the legacy pure-MA path (each order uses its own level).
        !! See upstream PR 11229 and Brockwell & Davis (2016), section 5.1.3.
        !!
        !! Statsmodels 0.14.6 calls acovf with its default demean=True after
        !! optional preliminary demeaning. Hence the sample autocovariances
        !! are centered even if the estimator's demean=False is selected.
        !! This convention is reproduced for reference compatibility.
        real(dp), intent(in) :: endog(:)         !! observed stationary, finite time series (nobs)
        integer, intent(in), optional :: ma_order !! largest MA order, 0 <= ma_order < nobs; default 0
        logical, intent(in), optional :: demean  !! remove sample mean before acovf; default true
        integer, intent(in), optional :: ar_order !! AR order p; default 0
        integer, intent(in), optional :: m        !! recursion level, p+q <= m < nobs
        type(innovations_estimation_results) :: fit
        type(innovations_results) :: weights
        real(dp), allocatable :: centered(:), psi(:), a(:,:), rhs(:)
        integer :: n, p, q, lag, order, level, i, j, k, last
        real(dp) :: sample_mean, scale, variance
        logical :: remove_mean, common_level, ok

        n = size(endog)
        q = 0
        if (present(ma_order)) q = ma_order
        p = 0
        if (present(ar_order)) p = ar_order
        fit%nobs = n
        fit%ar_order = p
        fit%ma_order = q
        if (n < 2) then
            fit%status = 1
            fit%message = 'At least two observations are required'
            return
        end if
        if (q < 0 .or. q >= n .or. p < 0 .or. p >= n) then
            fit%status = 2
            fit%message = 'AR and MA orders must lie between zero and nobs-1'
            return
        end if
        if (p > n-1-q) then
            fit%status = 2
            fit%message = 'ar_order + ma_order must be less than nobs'
            return
        end if
        common_level = p > 0 .or. present(m)
        level = q
        if (common_level) level = min(max(17,p+q),n-1)
        if (present(m)) level = m
        if (level < p+q .or. level >= n) then
            fit%status = 2
            fit%message = 'Require ar_order + ma_order <= m < nobs'
            return
        end if
        ! Dense recursion has quadratic storage and cubic time. Bound the new
        ! path explicitly; the legacy pure-MA interface retains its old limits.
        if (common_level .and. level > 1024) then
            fit%status = 2
            fit%message = 'Common recursion level exceeds supported maximum (1024)'
            return
        end if
        fit%recursion_level = level
        if (.not.all(ieee_is_finite(endog))) then
            fit%status = 1
            fit%message = 'All observations must be finite'
            return
        end if
        remove_mean = .true.
        if (present(demean)) remove_mean = demean
        ! Scale before centering and before the covariance recursion on the new
        ! path. Keep the old pure-MA arithmetic for backward compatibility.
        scale = 1.0_dp
        if (common_level) scale = maxval(abs(endog))
        if (scale <= 0.0_dp) then
            fit%message = 'Nonpositive sample variance'
            return
        end if
        centered = endog/scale
        sample_mean = sum(centered)/real(n,dp)
        if (remove_mean) fit%mean = sample_mean*scale

        ! Calling Python acovf(endog, fft=True) always centers internally,
        ! whether or not an initial demeaning was performed by innovations().
        centered = centered-sample_mean
        allocate(fit%acov(level+1))
        do lag = 0,level
            fit%acov(lag+1) = dot_product(centered(1:n-lag), centered(lag+1:n))/real(n,dp)
        end do
        if (.not.all(ieee_is_finite(fit%acov)) .or. fit%acov(1) <= 0.0_dp) then
            fit%status = 1
            fit%message = 'Nonpositive or nonfinite sample variance'
            return
        end if

        weights = innovations_algo(fit%acov, nobs=level+1, rtol=0.0_dp)
        if (weights%status /= 0) then
            fit%status = 3
            fit%message = weights%message
            return
        end if
        allocate(fit%ma(q+1,q),fit%ar(q+1,p),fit%sigma2(q+1))
        fit%ma = 0.0_dp
        fit%ar = 0.0_dp
        if (.not.common_level) then
            fit%sigma2 = weights%sigma2
            do order = 1,q
                last = min(order,size(weights%theta,2))
                fit%ma(order+1,1:last) = weights%theta(order+1,1:last)
            end do
        else
            ! theta(m,j) estimates the j-th coefficient of the infinite MA
            ! representation. Its zero-lag coefficient is one by definition.
            allocate(psi(0:p+q),a(p,p),rhs(p))
            psi = 0.0_dp
            psi(0) = 1.0_dp
            last = min(p+q,size(weights%theta,2))
            psi(1:last) = weights%theta(level+1,1:last)
            do order = 0,q
                ! For j=q+1,...,q+p, psi(j)=sum_i ar(i)*psi(j-i).
                ! Negative indices correspond to zero coefficients.
                do i = 1,p
                    rhs(i) = psi(order+i)
                    do j = 1,p
                        k = order+i-j
                        a(i,j) = 0.0_dp
                        if (k >= 0) a(i,j) = psi(k)
                    end do
                end do
                if (p > 0) then
                    call solve_ar_system(a,rhs,ok)
                    if (.not.ok) then
                        fit%status = 3
                        write(fit%message,'(A,I0)') 'Singular AR recovery system at MA order ',order
                        return
                    end if
                    fit%ar(order+1,:) = rhs
                end if
                do j = 1,order
                    fit%ma(order+1,j) = psi(j)
                    do i = 1,min(j,p)
                        fit%ma(order+1,j) = fit%ma(order+1,j)-rhs(i)*psi(j-i)
                    end do
                end do
            end do
            ! Multiply in this order to avoid overflow in scale**2 when the
            ! final variance is representable. Check all returned variances.
            variance = (weights%sigma2(level+1)*scale)*scale
            fit%acov = (fit%acov*scale)*scale
            fit%sigma2 = variance
            if (.not.ieee_is_finite(variance) .or. variance <= 0.0_dp .or. &
                .not.all(ieee_is_finite(fit%acov)) .or. .not.all(ieee_is_finite(fit%ma))) then
                fit%status = 3
                fit%message = 'Nonrepresentable ARMA estimates or covariance'
                return
            end if
        end if
        fit%status = 0
        fit%message = 'ok'
    end function innovations

    function innovations_ma_fit(endog, ma_order, demean) result(fit)
        !! Descriptive alias for innovations(), with identical arguments.
        real(dp), intent(in) :: endog(:)          !! observed stationary time series (nobs)
        integer, intent(in), optional :: ma_order !! largest fitted moving average order
        logical, intent(in), optional :: demean   !! estimator-level demeaning (default true)
        type(innovations_estimation_results) :: fit

        fit = innovations(endog,ma_order,demean)
    end function innovations_ma_fit

    function innovations_coefficients(self, order) result(coeff)
        !! Return the MA coefficients for a requested order (zero-based).
        class(innovations_estimation_results), intent(in) :: self !! successful estimator results
        integer, intent(in) :: order                       !! MA order, 0 <= order <= ma_order
        real(dp), allocatable :: coeff(:)                 !! coefficients of length order, empty for MA(0)

        if (self%status /= 0 .or. order < 0 .or. order > self%ma_order) then
            allocate(coeff(0))
        else
            coeff = self%ma(order+1,1:order)
        end if
    end function innovations_coefficients
    function innovations_ar_coefficients(self, order) result(coeff)
        !! Return the AR coefficients for the requested zero-based MA order.
        class(innovations_estimation_results), intent(in) :: self
        integer, intent(in) :: order
        real(dp), allocatable :: coeff(:)
        if (self%status /= 0 .or. order < 0 .or. order > self%ma_order) then
            allocate(coeff(0))
        else
            coeff = self%ar(order+1,:)
        end if
    end function innovations_ar_coefficients

    subroutine solve_ar_system(a,b,ok)
        !! Partial-pivoted LU elimination; reject numerically singular systems.
        real(dp), intent(inout) :: a(:,:), b(:)
        logical, intent(out) :: ok
        real(dp) :: row(size(b)), tmp, factor, threshold
        integer :: n, i, j, k
        n = size(b)
        ok = .false.
        threshold = epsilon(1.0_dp)*real(n,dp)*maxval(abs(a))
        do k = 1,n
            i = k-1+maxloc(abs(a(k:n,k)),dim=1)
            if (abs(a(i,k)) <= threshold) return
            if (i /= k) then
                row = a(k,:); a(k,:) = a(i,:); a(i,:) = row
                tmp = b(k); b(k) = b(i); b(i) = tmp
            end if
            do j = k+1,n
                factor = a(j,k)/a(k,k)
                a(j,k+1:n) = a(j,k+1:n)-factor*a(k,k+1:n)
                b(j) = b(j)-factor*b(k)
            end do
        end do
        do k = n,1,-1
            b(k) = (b(k)-dot_product(a(k,k+1:n),b(k+1:n)))/a(k,k)
        end do
        ok = all(ieee_is_finite(b))
    end subroutine solve_ar_system
end module statsmodels_innovations_estimator
