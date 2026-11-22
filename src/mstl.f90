! SPDX-License-Identifier: BSD-3-Clause
! Multiple Seasonal-Trend decomposition using LOESS (MSTL).
! Reuses the BSD-3-Clause-licensed STL implementation in statsmodels_seasonal.
! Algorithm follows statsmodels 0.14.6, tsa/stl/mstl.py; see
! THIRD_PARTY_NOTICES.md and licenses/statsmodels-BSD-3-Clause.txt.
module statsmodels_mstl
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_seasonal, only: seasonal_decomposition_results, stl_decompose
    implicit none
    private
    integer, parameter :: dp = real64

    public :: mstl_fit, mstl_decompose, mstl_results

    type :: mstl_results
        real(dp), allocatable :: observed(:)       !! x, after optional Box-Cox transform (n)
        real(dp), allocatable :: trend(:)          !! trend of transformed series (n)
        real(dp), allocatable :: seasonal(:,:)     !! additive seasons (n, nperiods), sorted by period
        real(dp), allocatable :: resid(:)          !! observed - trend - sum(seasonal, dim=2)
        real(dp), allocatable :: robust_weights(:) !! weights of final STL call (n)
        integer, allocatable :: periods(:)        !! retained, ascending periods
        integer, allocatable :: windows(:)        !! STL seasonal smoothers paired with periods
        integer :: iterations = 0                 !! actual outer MSTL passes
        real(dp) :: boxcox_lambda = 0.0_dp         !! supplied or ML-estimated Box-Cox lambda
        logical :: boxcox_applied = .false.       !! true if Box-Cox applied
        integer :: status = 1                     !! 0 if successful
        character(len=180) :: message = 'Not evaluated'
    end type mstl_results

    interface mstl_fit
        module procedure mstl_decompose
    end interface mstl_fit

contains

    function mstl_decompose(x, periods, windows, iterate, lmbda, auto_lmbda, &
                            trend, low_pass, seasonal_deg, trend_deg, low_pass_deg, &
                            robust, seasonal_jump, trend_jump, low_pass_jump, &
                            inner_iter, outer_iter) result(res)
        !! MSTL for a finite one-dimensional series, matching statsmodels 0.14.6.
        !! Optional STL controls apply to every seasonal component.
        real(dp), intent(in) :: x(:)                !! observed time series (n)
        integer, intent(in) :: periods(:)           !! requested seasonal lengths (m)
        integer, intent(in), optional :: windows(:) !! smoothing spans for periods (m); default 11,15,...
        integer, intent(in), optional :: iterate    !! refinement passes, default 2; forced 1 for m=1
        real(dp), intent(in), optional :: lmbda     !! optional fixed Box-Cox lambda (zero means log)
        logical, intent(in), optional :: auto_lmbda !! estimate Box-Cox lambda by profile Gaussian ML
        integer, intent(in), optional :: trend     !! odd STL trend smoother length
        integer, intent(in), optional :: low_pass  !! odd STL low-pass smoother length
        integer, intent(in), optional :: seasonal_deg !! STL seasonal LOESS degree, 0 or 1
        integer, intent(in), optional :: trend_deg !! STL trend LOESS degree, 0 or 1
        integer, intent(in), optional :: low_pass_deg !! STL low-pass LOESS degree, 0 or 1
        logical, intent(in), optional :: robust    !! robust STL iterations (default false)
        integer, intent(in), optional :: seasonal_jump !! seasonal LOESS interpolation step
        integer, intent(in), optional :: trend_jump !! trend LOESS interpolation step
        integer, intent(in), optional :: low_pass_jump !! low-pass LOESS interpolation step
        integer, intent(in), optional :: inner_iter !! inner STL iteration count
        integer, intent(in), optional :: outer_iter !! outer STL robust iteration count
        type(mstl_results) :: res
        type(seasonal_decomposition_results) :: stl
        integer, allocatable :: ps(:), ws(:)
        real(dp), allocatable :: deseasonalized(:), y(:)
        logical :: boxcox_auto
        integer :: i, j, k, n, m, used, passes, pt, wt

        n = size(x)
        m = size(periods)
        if (n < 4 .or. m < 1) then
            res%message = 'MSTL requires observations and at least one seasonal period'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'MSTL requires finite observations'
            return
        end if
        if (any(periods < 2)) then
            res%message = 'MSTL seasonal periods must be at least two'
            return
        end if
        if (present(windows)) then
            if (size(windows) /= m) then
                res%message = 'MSTL periods and windows must have equal lengths'
                return
            end if
            if (any(windows < 3) .or. any(mod(windows,2) /= 1)) then
                res%message = 'MSTL seasonal windows must be odd and at least three'
                return
            end if
        end if
        passes = 2
        if (present(iterate)) passes = iterate
        if (passes < 1) then
            res%message = 'MSTL iterate must be positive'
            return
        end if
        boxcox_auto = .false.
        if (present(auto_lmbda)) boxcox_auto = auto_lmbda
        if (boxcox_auto .and. present(lmbda)) then
            res%message = 'Use either auto_lmbda or a fixed lmbda, not both'
            return
        end if
        if (present(lmbda)) then
            if (.not. ieee_is_finite(lmbda)) then
                res%message = 'MSTL Box-Cox lambda must be finite'
                return
            end if
        end if
        if (boxcox_auto .or. present(lmbda)) then
            if (boxcox_auto .and. &
                maxval(abs(x-x(1))) <= epsilon(1.0_dp)*max(1.0_dp,abs(x(1)))) then
                res%message = 'Automatic Box-Cox requires nonconstant data'
                return
            end if
            if (any(x <= 0.0_dp)) then
                res%message = 'Box-Cox preprocessing requires strictly positive observations'
                return
            end if
        end if

        allocate(ps(m),ws(m))
        ps = periods
        if (present(windows)) then
            ws = windows
            ! A supplied window follows its corresponding period when sorted.
            do i = 2,m
                pt = ps(i)
                wt = ws(i)
                j = i-1
                do while (j >= 1)
                    if (ps(j) <= pt) exit
                    ps(j+1) = ps(j)
                    ws(j+1) = ws(j)
                    j = j-1
                end do
                ps(j+1) = pt
                ws(j+1) = wt
            end do
        else
            ! statsmodels sorts periods before assigning default 11, 15, 19, ...
            do i=2,m
                pt=ps(i)
                j=i-1
                do while (j>=1)
                    if (ps(j)<=pt) exit
                    ps(j+1)=ps(j)
                    j=j-1
                end do
                ps(j+1)=pt
            end do
            do j=1,m
                ws(j)=7+4*j
            end do
        end if
        ! statsmodels discards periods >= n/2 (after sorting).
        used = 0
        do j=1,m
            if (real(ps(j),dp) < 0.5_dp*real(n,dp)) used=used+1
        end do
        if (used == 0) then
            res%message = 'All MSTL periods are at least half the sample length'
            return
        end if
        allocate(res%periods(used),res%windows(used))
        res%periods=ps(:used)
        res%windows=ws(:used)
        if (used == 1) passes=1
        allocate(res%observed(n),res%trend(n),res%resid(n), &
                 res%robust_weights(n),res%seasonal(n,used), &
                 deseasonalized(n),y(n))
        y=x
        if (boxcox_auto) then
            res%boxcox_lambda=boxcox_mle_lambda(x)
            if (.not. ieee_is_finite(res%boxcox_lambda)) then
                res%message='Box-Cox lambda estimation failed'
                return
            end if
            call boxcox_apply(x,res%boxcox_lambda,y)
            res%boxcox_applied=.true.
        else if (present(lmbda)) then
            res%boxcox_lambda=lmbda
            call boxcox_apply(x,lmbda,y)
            res%boxcox_applied=.true.
        end if
        if (.not. all(ieee_is_finite(y))) then
            res%message = 'Box-Cox transformation produced non-finite data'
            return
        end if
        res%observed=y
        deseasonalized=y
        res%seasonal=0.0_dp
        do k=1,passes
            do j=1,used
                ! Add back the previously estimated component before refitting it.
                deseasonalized=deseasonalized+res%seasonal(:,j)
                stl=stl_decompose(deseasonalized,period=res%periods(j), &
                    seasonal=res%windows(j),trend=trend,low_pass=low_pass, &
                    seasonal_deg=seasonal_deg,trend_deg=trend_deg, &
                    low_pass_deg=low_pass_deg,robust=robust, &
                    seasonal_jump=seasonal_jump,trend_jump=trend_jump, &
                    low_pass_jump=low_pass_jump,inner_iter=inner_iter,outer_iter=outer_iter)
                if (stl%status /= 0) then
                    res%message='MSTL STL component failed: '//trim(stl%message)
                    return
                end if
                res%seasonal(:,j)=stl%seasonal
                deseasonalized=deseasonalized-res%seasonal(:,j)
            end do
        end do
        res%trend=stl%trend
        res%resid=deseasonalized-res%trend
        res%robust_weights=stl%robust_weights
        res%iterations=passes
        res%status=0
        res%message='OK'
    end function mstl_decompose

    subroutine boxcox_apply(x,lmbda,y)
        !! Apply Box-Cox continuously at lambda=0 using log(x).
        real(dp), intent(in) :: x(:)         !! strictly positive observations
        real(dp), intent(in) :: lmbda       !! Box-Cox exponent
        real(dp), intent(out) :: y(:)        !! transformed data
        real(dp) :: z
        integer :: i
        do i=1,size(x)
            z=log(x(i))
            if (abs(lmbda) < 1.0e-6_dp) then
                y(i)=z*(1.0_dp+0.5_dp*lmbda*z*(1.0_dp+ &
                    lmbda*z/3.0_dp*(1.0_dp+0.25_dp*lmbda*z)))
            else
                y(i)=(exp(lmbda*z)-1.0_dp)/lmbda
            end if
        end do
    end subroutine boxcox_apply

    function boxcox_profile_llf(x,lmbda) result(value)
        !! Gaussian profile likelihood for estimating Box-Cox lambda.
        real(dp), intent(in) :: x(:)         !! strictly positive observed data
        real(dp), intent(in) :: lmbda       !! candidate power
        real(dp) :: value, mean_x, variance
        real(dp) :: transformed(size(x))
        call boxcox_apply(x,lmbda,transformed)
        if (.not. all(ieee_is_finite(transformed))) then
            value=-huge(value)
            return
        end if
        mean_x=sum(transformed)/real(size(x),dp)
        variance=sum((transformed-mean_x)**2)/real(size(x),dp)
        if (variance<=tiny(variance)) then
            value=-huge(value)
        else
            value=(lmbda-1.0_dp)*sum(log(x)) - &
                0.5_dp*real(size(x),dp)*log(variance)
        end if
    end function boxcox_profile_llf

    function boxcox_mle_lambda(x) result(best)
        !! One-dimensional golden-section maximization of Box-Cox profile LL.
        real(dp), intent(in) :: x(:)  !! positive observations
        real(dp) :: best, lo, hi, a, b, fa, fb
        real(dp), parameter :: golden=0.618033988749894848_dp
        integer :: j, k
        lo=-4.0_dp
        hi=4.0_dp
        ! If the maximum lies beyond the initial bracket, expand it.
        do k=1,5
            if (boxcox_profile_llf(x,hi) >= boxcox_profile_llf(x,hi-0.5_dp)) then
                hi=hi+4.0_dp
            else if (boxcox_profile_llf(x,lo) >= boxcox_profile_llf(x,lo+0.5_dp)) then
                lo=lo-4.0_dp
            else
                exit
            end if
        end do
        a=hi-golden*(hi-lo)
        b=lo+golden*(hi-lo)
        fa=boxcox_profile_llf(x,a)
        fb=boxcox_profile_llf(x,b)
        do j=1,110
            if (hi-lo < 3.0e-10_dp) exit
            if (fa<fb) then
                lo=a
                a=b
                fa=fb
                b=lo+golden*(hi-lo)
                fb=boxcox_profile_llf(x,b)
            else
                hi=b
                b=a
                fb=fa
                a=hi-golden*(hi-lo)
                fa=boxcox_profile_llf(x,a)
            end if
        end do
        best=0.5_dp*(lo+hi)
    end function boxcox_mle_lambda

end module statsmodels_mstl
