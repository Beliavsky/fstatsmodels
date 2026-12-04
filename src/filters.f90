! SPDX-License-Identifier: MIT
! Trend / cycle filters based on statsmodels.tsa.filters (including 0.15 Hamilton).
! Original independent Fortran implementation. See THIRD_PARTY_NOTICES.md.
module statsmodels_filters
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_filtertools, only : recursive_filter, convolution_filter, &
        miso_lfilter, miso_lfilter_result, miso_filter_results, fftconvolve3, fftconvolveinv
    use scifort_linalg_svd, only : svd
    use scifort_linalg, only : linalg_status_success
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: filter_results, filter_results_2d, hpfilter, bkfilter, cffilter, hamilton_filter
    public :: recursive_filter, convolution_filter, miso_lfilter, miso_lfilter_result, miso_filter_results
    public :: fftconvolve3, fftconvolveinv

    type :: filter_results
        real(dp), allocatable :: cycle(:)   !! component retained by the filter
        real(dp), allocatable :: trend(:)   !! HP/CF component (undefined for BK)
        integer :: first_index = 1          !! 1-based index of first retained observation
        integer :: last_index = 0           !! 1-based index of last retained observation
        integer :: status = 1               !! zero means success
        character(len=160) :: message = 'Not evaluated'
    end type filter_results

    type :: filter_results_2d
        real(dp), allocatable :: cycle(:,:) !! observations x variables
        real(dp), allocatable :: trend(:,:) !! HP/CF component (undefined for BK)
        integer :: first_index = 1
        integer :: last_index = 0
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
    end type filter_results_2d

    interface hamilton_filter
        module procedure hamilton_filter_1d
        module procedure hamilton_filter_2d
    end interface hamilton_filter

    interface bkfilter
        module procedure bkfilter_1d
        module procedure bkfilter_2d
    end interface bkfilter

    interface cffilter
        module procedure cffilter_1d
        module procedure cffilter_2d
    end interface cffilter

contains

    function hpfilter(x, lamb, one_sided) result(res)
        !! O(n) banded Cholesky solution of (I + lamb * D^T D) trend = x,
        !! where D is the second-difference operator. The two-sided path needs n>=2.
        !! The one-sided path uses an exact-diffuse Kalman filter and permits n=1.
        real(dp), intent(in) :: x(:)            !! observed series, shape (n)
        real(dp), intent(in), optional :: lamb  !! nonnegative HP penalty (default 1600)
        logical, intent(in), optional :: one_sided !! Causal exact-diffuse Kalman filter
        type(filter_results) :: res
        real(dp), allocatable :: main(:), sub1(:), sub2(:), diag(:), l1(:), l2(:), y(:)
        real(dp) :: lambda, residual
        integer :: n, i

        lambda = 1600.0_dp
        if (present(lamb)) lambda = lamb
        if (present(one_sided)) then
            if (one_sided) then
                res = hpfilter_causal(x,lambda)
                return
            end if
        end if
        n = size(x)
        if (n < 2) then
            res%message = 'HP filter needs at least two observations'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'HP filter requires finite observations'
            return
        end if
        if (.not. ieee_is_finite(lambda)) then
            res%message = 'HP penalty must be finite'
            return
        end if
        if (lambda < 0.0_dp) then
            res%message = 'HP penalty must be nonnegative'
            return
        end if

        allocate(main(n), sub1(n), sub2(n), diag(n), l1(n), l2(n), y(n))
        main = 1.0_dp
        sub1 = 0.0_dp
        sub2 = 0.0_dp
        do i = 1, n-2
            main(i) = main(i) + lambda
            main(i+1) = main(i+1) + 4.0_dp*lambda
            main(i+2) = main(i+2) + lambda
            sub1(i+1) = sub1(i+1) - 2.0_dp*lambda
            sub1(i+2) = sub1(i+2) - 2.0_dp*lambda
            sub2(i+2) = lambda
        end do
        ! Lower Cholesky factor: diag(i), l1(i) = L(i,i-1), l2(i) = L(i,i-2).
        l1 = 0.0_dp
        l2 = 0.0_dp
        diag = 0.0_dp
        do i = 1, n
            if (i >= 3) l2(i) = sub2(i) / diag(i-2)
            if (i >= 2) l1(i) = (sub1(i) - l2(i)*l1(i-1)) / diag(i-1)
            residual = main(i) - l1(i)**2 - l2(i)**2
            if (.not. ieee_is_finite(residual) .or. residual <= 0.0_dp) then
                res%message = 'HP penalized system could not be factorized'
                return
            end if
            diag(i) = sqrt(residual)
        end do
        do i = 1, n
            residual = x(i)
            if (i >= 2) residual = residual - l1(i)*y(i-1)
            if (i >= 3) residual = residual - l2(i)*y(i-2)
            y(i) = residual / diag(i)
        end do
        allocate(res%cycle(n), res%trend(n))
        do i = n, 1, -1
            residual = y(i)
            if (i < n) residual = residual - l1(i+1)*res%trend(i+1)
            if (i < n-1) residual = residual - l2(i+2)*res%trend(i+2)
            res%trend(i) = residual / diag(i)
        end do
        res%cycle = x - res%trend
        res%first_index = 1
        res%last_index = n
        res%status = 0
        res%message = 'OK'
    end function hpfilter

    function hpfilter_causal(x, lambda) result(res)
        !! Exact diffuse initialization of local linear trend with
        !! noise covariance q*[1,1]'*[1,1], q=1/lambda, measurement variance 1.
        !! After two observations the filtered level and slope are x(2) and
        !! x(2)-x(1), with covariance [[1,1],[1,2]]. No future observations
        !! enter the recursion. Constant work per observation.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: lambda
        type(filter_results) :: res
        real(dp) :: p11,p12,p22,a,b,c,detp,inv_s,q_over_s,denom,q,k1,k2
        real(dp) :: scale,newscale,level,slope,obs,pred,innov,cyc,newlevel,limit
        integer :: n,i,astat
        n=size(x)
        if (n<1) then
            res%message='One-sided HP filter requires at least one observation'; return
        end if
        if (.not.all(ieee_is_finite(x))) then
            res%message='One-sided HP filter requires finite observations'; return
        end if
        if (.not.ieee_is_finite(lambda)) then
            res%message='HP penalty must be finite'; return
        end if
        if (lambda<=0.0_dp) then
            res%message='One-sided HP penalty must be positive'; return
        end if
        allocate(res%cycle(n),res%trend(n),stat=astat)
        if (astat/=0) then
            res%message='One-sided HP allocation failed'; return
        end if
        res%cycle(:min(n,2))=0.0_dp
        res%trend(:min(n,2))=x(:min(n,2))
        if (n>=3) then
            scale=maxval(abs(x(:2)))
            level=0.0_dp; slope=0.0_dp
            if (scale>0.0_dp) then
                level=x(2)/scale; slope=level-x(1)/scale
            end if
            p11=1.0_dp; p12=1.0_dp; p22=2.0_dp
            do i=3,n
                ! Running scale only: even rounding at a given prefix does
                ! not depend on the magnitude of subsequent observations.
                newscale=max(scale,abs(x(i)))
                if (newscale>scale) then
                    level=level*(scale/newscale); slope=slope*(scale/newscale)
                    scale=newscale
                end if
                obs=0.0_dp
                if (scale>0.0_dp) obs=x(i)/scale
                a=p11+2.0_dp*p12+p22; b=p12+p22; c=p22
                detp=max(0.0_dp,p11*p22-p12*p12)
                if (lambda<1.0_dp) then
                    ! Avoid overflow of 1/lambda for tiny positive penalties.
                    denom=1.0_dp+lambda*(1.0_dp+a)
                    inv_s=lambda/denom; q_over_s=1.0_dp/denom
                else
                    q=1.0_dp/lambda
                    denom=1.0_dp+a+q
                    inv_s=1.0_dp/denom; q_over_s=q/denom
                end if
                k1=a*inv_s+q_over_s; k2=b*inv_s+q_over_s
                pred=level+slope; innov=obs-pred
                cyc=inv_s*innov
                if (k1<0.5_dp) then
                    newlevel=pred+k1*innov
                else
                    newlevel=obs-cyc
                end if
                if (k2<0.5_dp) then
                    slope=slope+k2*innov
                else
                    slope=obs-level-(1.0_dp+a-b)*inv_s*innov
                end if
                level=newlevel
                ! Positive algebraic form of the covariance update; avoids
                ! subtracting two terms of order 1/lambda when lambda is tiny.
                p22=(c+detp)*inv_s+(1.0_dp+p11)*q_over_s
                p11=k1; p12=k2
                if (scale>1.0_dp) then
                    limit=huge(scale)/scale
                    if (abs(level)>limit .or. abs(cyc)>limit) then
                        deallocate(res%trend,res%cycle)
                        res%message='One-sided HP output exceeds representable range'; return
                    end if
                end if
                res%trend(i)=scale*level; res%cycle(i)=scale*cyc
            end do
        end if
        res%first_index=1; res%last_index=n; res%status=0; res%message='OK'
    end function hpfilter_causal

    function bkfilter_1d(x, low, high, k) result(res)
        !! Symmetric, zero-sum Baxter-King finite band-pass convolution.
        real(dp), intent(in) :: x(:)               !! series of length n
        real(dp), intent(in), optional :: low      !! shortest period (default 6)
        real(dp), intent(in), optional :: high     !! longest period (default 32)
        integer, intent(in), optional :: k          !! leads/lags to omit (default 12)
        type(filter_results) :: res
        real(dp) :: low_period, high_period, omega1, omega2, adjustment
        real(dp), allocatable :: weights(:)
        integer :: n, width, i, j

        low_period = 6.0_dp
        high_period = 32.0_dp
        width = 12
        if (present(low)) low_period = low
        if (present(high)) high_period = high
        if (present(k)) width = k
        n = size(x)
        if (.not. ieee_is_finite(low_period) .or. .not. ieee_is_finite(high_period)) then
            res%message = 'BK periods must be finite'
            return
        end if
        if (low_period <= 0.0_dp .or. high_period <= low_period) then
            res%message = 'BK requires 0 < low < high'
            return
        end if
        if (width < 0 .or. n < 2*width+1) then
            res%message = 'BK requires nonnegative K and at least 2*K+1 observations'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'BK requires finite observations'
            return
        end if
        omega1 = 2.0_dp*pi/high_period
        omega2 = 2.0_dp*pi/low_period
        allocate(weights(-width:width))
        weights(0) = (omega2 - omega1)/pi
        do j = 1, width
            weights(j) = (sin(omega2*real(j,dp))-sin(omega1*real(j,dp)))/ &
                (pi*real(j,dp))
            weights(-j) = weights(j)
        end do
        adjustment = sum(weights)/real(2*width+1,dp)
        weights = weights - adjustment
        allocate(res%cycle(n - 2*width))
        do i = 1, size(res%cycle)
            res%cycle(i) = 0.0_dp
            do j = -width, width
                res%cycle(i) = res%cycle(i) + weights(j)*x(i+width+j)
            end do
        end do
        res%first_index = width+1
        res%last_index = n-width
        res%status = 0
        res%message = 'OK'
    end function bkfilter_1d

    function bkfilter_2d(x, low, high, k) result(res)
        !! Filter each column (variable) independently.
        real(dp), intent(in) :: x(:,:)             !! observations x variables
        real(dp), intent(in), optional :: low      !! shortest period
        real(dp), intent(in), optional :: high     !! longest period
        integer, intent(in), optional :: k          !! leads/lags
        type(filter_results_2d) :: res
        type(filter_results) :: col
        integer :: j
        if (size(x,2) == 0) then
            res%message = 'BK needs at least one series'
            return
        end if
        do j = 1, size(x,2)
            col = bkfilter_1d(x(:,j), low=low, high=high, k=k)
            if (col%status /= 0) then
                res%message = col%message
                return
            end if
            if (j == 1) allocate(res%cycle(size(col%cycle),size(x,2)))
            res%cycle(:,j) = col%cycle
        end do
        res%first_index = col%first_index
        res%last_index = col%last_index
        res%status = 0
        res%message = 'OK'
    end function bkfilter_2d

    function cffilter_1d(x, low, high, drift) result(res)
        !! Christiano-Fitzgerald random-walk asymmetric band-pass filter.
        !! 'trend' is the DRIFT-ADJUSTED input minus the cycle, matching
        !! statsmodels 0.14.6 (the removed linear drift is not restored).
        real(dp), intent(in) :: x(:)                !! observed data, n>=2
        real(dp), intent(in), optional :: low       !! shortest period (default 6)
        real(dp), intent(in), optional :: high      !! longest period (default 32)
        logical, intent(in), optional :: drift      !! subtract endpoint slope (default true)
        type(filter_results) :: res
        real(dp) :: low_period, high_period, omega1, omega2, bzero, a, b
        real(dp), allocatable :: bweights(:), xadj(:)
        integer :: n, i, j
        logical :: detrend

        low_period = 6.0_dp
        high_period = 32.0_dp
        detrend = .true.
        if (present(low)) low_period = low
        if (present(high)) high_period = high
        if (present(drift)) detrend = drift
        n = size(x)
        if (.not. ieee_is_finite(low_period) .or. .not. ieee_is_finite(high_period)) then
            res%message = 'CF periods must be finite'
            return
        end if
        if (low_period < 2.0_dp .or. high_period <= low_period) then
            res%message = 'CF requires 2 <= low < high'
            return
        end if
        if (n < 2) then
            res%message = 'CF requires two or more observations'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'CF requires finite observations'
            return
        end if
        allocate(xadj(n), bweights(0:n), res%cycle(n), res%trend(n))
        xadj = x
        if (detrend) then
            do i = 1, n
                xadj(i) = x(i) - real(i-1,dp)*(x(n)-x(1))/real(n-1,dp)
            end do
        end if
        omega1 = 2.0_dp*pi/high_period
        omega2 = 2.0_dp*pi/low_period
        bzero = (omega2-omega1)/pi
        bweights(0) = bzero
        do j = 1, n
            bweights(j) = (sin(omega2*real(j,dp))-sin(omega1*real(j,dp)))/ &
                (pi*real(j,dp))
        end do
        do i = 1, n
            ! 0-based Python i corresponds to 1-based Fortran i; forward
            ! sum comprises x(i+1:n-1); backward comprises x(2:i-1).
            b = -0.5_dp*bzero
            a = -0.5_dp*bzero
            res%cycle(i) = bzero*xadj(i)
            do j = 1, n-i-1
                res%cycle(i) = res%cycle(i) + bweights(j)*xadj(i+j)
                b = b - bweights(j)
            end do
            do j = 1, i-2
                res%cycle(i) = res%cycle(i) + bweights(j)*xadj(i-j)
                a = a - bweights(j)
            end do
            res%cycle(i) = res%cycle(i) + a*xadj(1) + b*xadj(n)
        end do
        res%trend = xadj - res%cycle
        res%first_index = 1
        res%last_index = n
        res%status = 0
        res%message = 'OK'
    end function cffilter_1d

    function cffilter_2d(x, low, high, drift) result(res)
        !! Apply the asymmetric CF filter to each column.
        real(dp), intent(in) :: x(:,:)              !! observations x variables
        real(dp), intent(in), optional :: low       !! shortest period
        real(dp), intent(in), optional :: high      !! longest period
        logical, intent(in), optional :: drift      !! remove endpoint linear trend
        type(filter_results_2d) :: res
        type(filter_results) :: col
        integer :: j
        if (size(x,2) == 0) then
            res%message = 'CF needs at least one series'
            return
        end if
        do j = 1, size(x,2)
            col = cffilter_1d(x(:,j), low=low, high=high, drift=drift)
            if (col%status /= 0) then
                res%message = col%message
                return
            end if
            if (j == 1) then
                allocate(res%cycle(size(x,1),size(x,2)))
                allocate(res%trend(size(x,1),size(x,2)))
            end if
            res%cycle(:,j) = col%cycle
            res%trend(:,j) = col%trend
        end do
        res%first_index = col%first_index
        res%last_index = col%last_index
        res%status = 0
        res%message = 'OK'
    end function cffilter_2d

    function hamilton_filter_1d(x, h, p) result(res)
        !! Hamilton (2018) regression filter, matching statsmodels 0.15.
        !! Regress x(t) on 1,x(t-h),...,x(t-h-p+1) using all valid t.
        !! The first p+h-1 output elements are IEEE quiet NaNs.
        real(dp), intent(in) :: x(:)          !! finite time series, (n)
        integer, intent(in), optional :: h   !! forecast horizon, positive (default 8)
        integer, intent(in), optional :: p   !! number of lags, positive (default 4)
        type(filter_results) :: res
        real(dp), allocatable :: design(:,:), target(:), u(:,:), s(:), vt(:,:), beta(:)
        real(dp) :: nan, tolerance
        integer :: n, horizon, nlag, k, m, i, j, t, info

        n = size(x)
        horizon = 8
        nlag = 4
        if (present(h)) horizon = h
        if (present(p)) nlag = p
        if (horizon < 1 .or. nlag < 1) then
            res%message = 'Hamilton filter requires h>=1 and p>=1'
            return
        end if
        if (horizon > n) then
            res%message = 'Hamilton filter requires at least 2*p+h observations'
            return
        end if
        ! Avoid overflowing an integer multiplication for extreme p.
        if (nlag > (n-horizon)/2) then
            res%message = 'Hamilton filter requires at least 2*p+h observations'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'Hamilton filter requires finite observations'
            return
        end if
        k = nlag+1
        m = n-horizon-nlag+1
        allocate(design(m,k),target(m),u(m,k),s(k),vt(k,k),beta(k))
        do i = 1, m
            t = i+horizon+nlag-1
            target(i) = x(t)
            design(i,1) = 1.0_dp
            do j = 1, nlag
                design(i,j+1) = x(t-horizon-j+1)
            end do
        end do
        call svd(design, u, s, vt, info)
        if (info /= linalg_status_success) then
            res%status = 2
            res%message = 'Hamilton regression SVD did not converge'
            return
        end if
        tolerance = real(max(m,k),dp)*epsilon(1.0_dp)*s(1)
        beta = 0.0_dp
        do j = 1, k
            if (s(j) > tolerance) then
                beta = beta + vt(j,:)*(dot_product(u(:,j),target)/s(j))
            end if
        end do
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        allocate(res%cycle(n),res%trend(n))
        res%cycle = nan
        res%trend = nan
        res%trend(nlag+horizon:n) = matmul(design,beta)
        res%cycle(nlag+horizon:n) = target-res%trend(nlag+horizon:n)
        if (.not. all(ieee_is_finite(res%cycle(nlag+horizon:n)))) then
            deallocate(res%cycle,res%trend)
            res%status = 3
            res%message = 'Hamilton filter produced nonfinite regression values'
            return
        end if
        res%first_index = nlag+horizon
        res%last_index = n
        res%status = 0
        res%message = 'OK'
    end function hamilton_filter_1d

    function hamilton_filter_2d(x, h, p) result(res)
        !! Apply Hamilton's filter independently to each column of x.
        real(dp), intent(in) :: x(:,:)       !! finite observations x variables
        integer, intent(in), optional :: h   !! forecast horizon (default 8)
        integer, intent(in), optional :: p   !! number of lags (default 4)
        type(filter_results_2d) :: res
        type(filter_results) :: col
        integer :: j

        if (size(x,2) < 1) then
            res%message = 'Hamilton filter requires at least one series'
            return
        end if
        do j = 1, size(x,2)
            col = hamilton_filter_1d(x(:,j), h=h, p=p)
            if (col%status /= 0) then
                res%status = col%status
                res%message = col%message
                return
            end if
            if (j == 1) then
                allocate(res%cycle(size(x,1),size(x,2)),res%trend(size(x,1),size(x,2)))
            end if
            res%cycle(:,j) = col%cycle
            res%trend(:,j) = col%trend
        end do
        res%first_index = col%first_index
        res%last_index = col%last_index
        res%status = 0
        res%message = 'OK'
    end function hamilton_filter_2d
end module statsmodels_filters
