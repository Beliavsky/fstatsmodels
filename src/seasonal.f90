! SPDX-License-Identifier: BSD-3-Clause
! Classical seasonal decomposition and STL (Seasonal and Trend decomposition
! using LOESS) as in statsmodels.tsa.seasonal (Python statsmodels 0.14.6).
! STL is based on the Cleveland et al. (1990) algorithm. Implementation
! translated independently into Fortran from the mathematical routines in
! statsmodels' BSD-licensed Cython STL implementation (Kevin Sheppard 2019).
! Preserve BSD-3-Clause attribution; see THIRD_PARTY_NOTICES.md.
module statsmodels_seasonal
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: seasonal_decompose, stl_decompose, stl_fit, seasonal_decomposition_results, seasonal_decomposition_results_2d

    type :: seasonal_decomposition_results
        real(dp), allocatable :: observed(:)       !! original 1-D series
        real(dp), allocatable :: trend(:)          !! estimated trend
        real(dp), allocatable :: seasonal(:)       !! estimated seasonal component
        real(dp), allocatable :: resid(:)          !! residual component
        real(dp), allocatable :: robust_weights(:) !! STL robustness weights; absent for classical
        integer :: period = 0                     !! length of seasonal cycle
        integer :: status = 1                     !! 0: success
        character(len=180) :: message = 'Not evaluated'
    end type seasonal_decomposition_results

    type :: seasonal_decomposition_results_2d
        real(dp), allocatable :: observed(:,:)     !! time x series
        real(dp), allocatable :: trend(:,:)
        real(dp), allocatable :: seasonal(:,:)
        real(dp), allocatable :: resid(:,:)
        integer :: period = 0
        integer :: status = 1
        character(len=180) :: message = 'Not evaluated'
    end type seasonal_decomposition_results_2d

    interface seasonal_decompose
        module procedure seasonal_decompose_1d
        module procedure seasonal_decompose_2d
    end interface seasonal_decompose

    interface stl_fit
        module procedure stl_decompose
    end interface stl_fit

contains

    function seasonal_decompose_1d(x, period, model, filt, two_sided, extrapolate_trend) result(res)
        !! Moving-average seasonal decomposition as in statsmodels 0.14.6.
        real(dp), intent(in) :: x(:)                   !! observed data (n)
        integer, intent(in) :: period                  !! seasonal cycle length
        character(len=*), intent(in), optional :: model !! additive or multiplicative
        real(dp), intent(in), optional :: filt(:)      !! convolution weights (reverse time order)
        logical, intent(in), optional :: two_sided     !! centered if true (default)
        integer, intent(in), optional :: extrapolate_trend !! LS endpoint extension, 0 default
        type(seasonal_decomposition_results) :: res
        real(dp), allocatable :: f(:), averages(:)
        real(dp) :: nan, a
        logical :: multiplicative, centered
        integer :: n, l, p, i, j, h, ext, first, last

        n = size(x)
        p = period
        if (p < 1 .or. n < 2*p) then
            res%message = 'seasonal_decompose requires at least two complete seasonal cycles'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'seasonal_decompose requires finite observations'
            return
        end if
        multiplicative = .false.
        if (present(model)) then
            if (len_trim(model) == 0) then
                res%message = 'model must be additive or multiplicative'
                return
            end if
            select case (model(1:1))
            case ('m', 'M')
                multiplicative = .true.
            case ('a', 'A')
                multiplicative = .false.
            case default
                res%message = 'model must be additive or multiplicative'
                return
            end select
        end if
        if (multiplicative .and. any(x <= 0.0_dp)) then
            res%message = 'multiplicative seasonal decomposition requires positive data'
            return
        end if
        centered = .true.
        if (present(two_sided)) centered = two_sided
        ext = 0
        if (present(extrapolate_trend)) ext = extrapolate_trend
        if (ext < 0) then
            res%message = 'extrapolate_trend must be nonnegative'
            return
        end if
        if (present(filt)) then
            f = filt
            if (size(f) < 1 .or. size(f) > n) then
                res%message = 'invalid length for moving-average filter'
                return
            end if
            if (.not. all(ieee_is_finite(f))) then
                res%message = 'filter weights must be finite'
                return
            end if
        else
            if (mod(p,2) == 0) then
                allocate(f(p+1))
                f = 1.0_dp/real(p,dp)
                f(1) = 0.5_dp/real(p,dp)
                f(p+1) = f(1)
            else
                allocate(f(p))
                f = 1.0_dp/real(p,dp)
            end if
        end if
        l = size(f)
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        allocate(res%observed(n), res%trend(n), res%seasonal(n), res%resid(n), averages(p))
        res%observed = x
        res%trend = nan
        res%resid = nan
        if (centered) then
            h = (l + 1)/2 - 1            ! number of undefined leading elements
        else
            h = l - 1
        end if
        first = h+1
        last = first+n-l
        do i = first, last
            a = 0.0_dp
            do j = 1, l
                a = a + f(j)*x(i-h+l-j)
            end do
            res%trend(i) = a
        end do
        if (ext > 0) call extend_trend(res%trend, first, last, ext+1)
        averages = 0.0_dp
        do j = 1, p
            a = 0.0_dp
            h = 0
            do i = j, n, p
                if (.not. ieee_is_nan(res%trend(i))) then
                    if (multiplicative) then
                        if (abs(res%trend(i)) <= tiny(1.0_dp)) then
                            res%message = 'zero trend makes multiplicative decomposition undefined'
                            return
                        end if
                        a = a + x(i)/res%trend(i)
                    else
                        a = a + x(i)-res%trend(i)
                    end if
                    h = h+1
                end if
            end do
            if (h == 0) then
                res%message = 'insufficient nonmissing trend values for seasonal cycle'
                return
            end if
            averages(j) = a/real(h,dp)
        end do
        a = sum(averages)/real(p,dp)
        if (multiplicative) then
            if (abs(a) <= tiny(a)) then
                res%message = 'zero seasonal average makes multiplicative decomposition undefined'
                return
            end if
            averages = averages/a
        else
            averages = averages-a
        end if
        do i = 1, n
            res%seasonal(i) = averages(mod(i-1,p)+1)
            if (ieee_is_nan(res%trend(i))) cycle
            if (multiplicative) then
                res%resid(i) = x(i)/res%seasonal(i)/res%trend(i)
            else
                res%resid(i) = x(i)-res%seasonal(i)-res%trend(i)
            end if
        end do
        res%period = p
        res%status = 0
        res%message = 'OK'
    end function seasonal_decompose_1d

    subroutine extend_trend(t, first, last, npoints)
        !! Apply statsmodels' separate LS line fits to the valid endpoint spans.
        real(dp), intent(inout) :: t(:)  !! trend array, NaNs at endpoints
        integer, intent(in) :: first    !! index of first finite trend
        integer, intent(in) :: last     !! index of final finite trend
        integer, intent(in) :: npoints  !! maximum number of regression samples
        real(dp) :: slope, intercept
        integer :: i, a, b
        if (first > 1) then
            a = first
            b = min(first+npoints-1, last-1)
            call line_fit(t, a, b, slope, intercept)
            do i = 1, first-1
                t(i) = intercept+slope*real(i-1,dp)
            end do
        end if
        if (last < size(t)) then
            a = max(first, last-npoints)
            b = last-1
            call line_fit(t, a, b, slope, intercept)
            do i = last+1, size(t)
                t(i) = intercept+slope*real(i-1,dp)
            end do
        end if
    end subroutine extend_trend

    subroutine line_fit(y, a, b, slope, intercept)
        real(dp), intent(in) :: y(:)       !! observed trend
        integer, intent(in) :: a          !! inclusive first point
        integer, intent(in) :: b          !! inclusive last point
        real(dp), intent(out) :: slope    !! fitted line slope
        real(dp), intent(out) :: intercept !! fitted line intercept
        real(dp) :: xm, ym, ssx, ssxy
        integer :: i, nn
        nn = max(0,b-a+1)
        if (nn < 1) then
            slope = 0.0_dp
            intercept = y(a)
            return
        end if
        xm = real(a+b-2,dp)*0.5_dp
        ym = sum(y(a:b))/real(nn,dp)
        ssx = 0.0_dp
        ssxy = 0.0_dp
        do i=a,b
            ssx = ssx+(real(i-1,dp)-xm)**2
            ssxy = ssxy+(real(i-1,dp)-xm)*(y(i)-ym)
        end do
        slope = 0.0_dp
        if (ssx > 0.0_dp) slope = ssxy/ssx
        intercept = ym-slope*xm
    end subroutine line_fit

    function seasonal_decompose_2d(x, period, model, filt, two_sided, extrapolate_trend) result(res)
        real(dp), intent(in) :: x(:,:)             !! time x series matrix
        integer, intent(in) :: period              !! seasonal period
        character(len=*), intent(in), optional :: model !! additive/multiplicative
        real(dp), intent(in), optional :: filt(:)  !! shared convolution weights
        logical, intent(in), optional :: two_sided !! centered filter
        integer, intent(in), optional :: extrapolate_trend !! endpoint extrapolation
        type(seasonal_decomposition_results_2d) :: res
        type(seasonal_decomposition_results) :: tmp
        integer :: j, n, m
        n = size(x,1)
        m = size(x,2)
        if (m == 0) then
            res%message = 'seasonal_decompose requires at least one series'
            return
        end if
        allocate(res%observed(n,m), res%trend(n,m), res%seasonal(n,m), res%resid(n,m))
        res%observed = x
        do j = 1, m
            tmp = seasonal_decompose_1d(x(:,j), period, model, filt, two_sided, extrapolate_trend)
            if (tmp%status/=0) then
                res%message = tmp%message
                return
            end if
            res%trend(:,j) = tmp%trend
            res%seasonal(:,j) = tmp%seasonal
            res%resid(:,j) = tmp%resid
        end do
        res%period = period
        res%status = 0
        res%message = 'OK'
    end function seasonal_decompose_2d

    function stl_decompose(x, period, seasonal, trend, low_pass, seasonal_deg, trend_deg, &
                           low_pass_deg, robust, seasonal_jump, trend_jump, low_pass_jump, &
                           inner_iter, outer_iter) result(res)
        !! STL using seasonal-subseries LOESS and iterated robustness weights.
        real(dp), intent(in) :: x(:)                !! observed series, n >= 2
        integer, intent(in) :: period               !! integer period >= 2
        integer, intent(in), optional :: seasonal   !! odd seasonal window >= 3 (default 7)
        integer, intent(in), optional :: trend      !! odd trend window > period (auto default)
        integer, intent(in), optional :: low_pass   !! odd low-pass window > period (auto default)
        integer, intent(in), optional :: seasonal_deg !! polynomial degree, 0 or 1
        integer, intent(in), optional :: trend_deg  !! polynomial degree, 0 or 1
        integer, intent(in), optional :: low_pass_deg !! polynomial degree, 0 or 1
        logical, intent(in), optional :: robust     !! enable bisquare robust iteration
        integer, intent(in), optional :: seasonal_jump !! seasonal smoothing interpolation stride
        integer, intent(in), optional :: trend_jump !! trend smoothing interpolation stride
        integer, intent(in), optional :: low_pass_jump !! low-pass smoothing interpolation stride
        integer, intent(in), optional :: inner_iter !! number of inner iterations
        integer, intent(in), optional :: outer_iter !! robustness outer iterations
        type(seasonal_decomposition_results) :: res
        real(dp), allocatable :: adjusted(:), season_ext(:), smoothed(:), lp(:), &
            tmp(:), abs_resid(:), sorted_resid(:)
        real(dp) :: cmad, c1, c9
        logical :: use_robust, userw
        integer :: n, p, ns, nt, nl, sd, td, ld, sj, tj, lj, ni, no, iter, j, k, i
        n = size(x)
        p = period
        if (n < 2 .or. p < 2 .or. n < p) then
            res%message = 'STL requires at least one complete cycle and period >= 2'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message = 'STL requires finite observations'
            return
        end if
        ns = 7
        if (present(seasonal)) ns = seasonal
        if (ns < 3 .or. mod(ns,2) /= 1) then
            res%message = 'STL seasonal window must be odd and >= 3'
            return
        end if
        nt = ceiling(1.5_dp*real(p,dp)/(1.0_dp-1.5_dp/real(ns,dp)))
        if (mod(nt,2)==0) nt = nt+1
        if (present(trend)) nt = trend
        nl = p+1
        if (mod(nl,2)==0) nl = nl+1
        if (present(low_pass)) nl = low_pass
        if (nt<=p .or. mod(nt,2)/=1 .or. nt<3 .or. nl<=p .or. mod(nl,2)/=1 .or. nl<3) then
            res%message = 'STL trend and low-pass windows must be odd and exceed the period'
            return
        end if
        sd=1
        td=1
        ld=1
        if (present(seasonal_deg)) sd=seasonal_deg
        if (present(trend_deg)) td=trend_deg
        if (present(low_pass_deg)) ld=low_pass_deg
        if (min(sd,td,ld)<0 .or. max(sd,td,ld)>1) then
            res%message = 'STL polynomial degrees must be 0 or 1'
            return
        end if
        sj=1
        tj=1
        lj=1
        if (present(seasonal_jump)) sj=seasonal_jump
        if (present(trend_jump)) tj=trend_jump
        if (present(low_pass_jump)) lj=low_pass_jump
        if (sj<1 .or. tj<1 .or. lj<1) then
            res%message = 'STL jumps must be positive'
            return
        end if
        use_robust=.false.
        if (present(robust)) use_robust=robust
        ni=5
        no=0
        if (use_robust) then
            ni=2
            no=15
        end if
        if (present(inner_iter)) ni=inner_iter
        if (present(outer_iter)) no=outer_iter
        if (ni<1 .or. no<0) then
            res%message = 'STL iterations require inner_iter>=1, outer_iter>=0'
            return
        end if
        allocate(res%observed(n), res%trend(n), res%seasonal(n), &
            res%resid(n), res%robust_weights(n))
        allocate(adjusted(0:n-1), season_ext(0:n+2*p-1), smoothed(0:n-1), &
            lp(0:n-1), tmp(0:n-1), abs_resid(n), sorted_resid(n))
        res%observed = x
        res%seasonal=0.0_dp
        res%trend=0.0_dp
        res%robust_weights=1.0_dp
        userw=.false.
        do iter=0,no
            do k=1,ni
                adjusted = x-res%trend
                call stl_ss(adjusted,n,p,ns,sd,sj,userw,res%robust_weights,season_ext)
                call stl_fts(season_ext,n,p,lp)
                call stl_ess(lp,n,nl,ld,lj,.false.,res%robust_weights,smoothed)
                res%seasonal=season_ext(p:p+n-1)-smoothed
                adjusted=x-res%seasonal
                call stl_ess(adjusted,n,nt,td,tj,userw,res%robust_weights,tmp)
                res%trend=tmp
            end do
            if (iter==no) exit
            abs_resid=abs(x-res%trend-res%seasonal)
            sorted_resid=abs_resid
            call heapsort(sorted_resid)
            i=n/2+1
            j=n-i
            cmad=3.0_dp*(sorted_resid(i)+sorted_resid(j+1))
            if (cmad<=0.0_dp) then
                res%robust_weights=1.0_dp
            else
                c9=0.999_dp*cmad
                c1=0.001_dp*cmad
                do i=1,n
                    if (abs_resid(i)<=c1) then
                        res%robust_weights(i)=1.0_dp
                    else if (abs_resid(i)<=c9) then
                        res%robust_weights(i)=(1.0_dp-(abs_resid(i)/cmad)**2)**2
                    else
                        res%robust_weights(i)=0.0_dp
                    end if
                end do
            end if
            userw=.true.
        end do
        res%resid=x-res%trend-res%seasonal
        res%period=p
        res%status=0
        res%message='OK'
    end function stl_decompose

    subroutine stl_ss(y, n, p, ns, degree, jump, userw, rw, extended)
        !! Seasonal subseries LOESS; adds one extra value at each end of each subseries.
        integer, intent(in) :: n               !! number of original observations
        integer, intent(in) :: p               !! number of monthly/quarterly subseries
        integer, intent(in) :: ns              !! seasonal LOESS neighborhood
        integer, intent(in) :: degree          !! LOESS degree
        integer, intent(in) :: jump            !! interpolation stride
        logical, intent(in) :: userw           !! whether to use robustness weights
        real(dp), intent(in) :: y(0:)         !! detrended observations
        real(dp), intent(in) :: rw(:)         !! robust weights, 1-based
        real(dp), intent(out) :: extended(0:) !! output: seasonal subseries extended
        real(dp), allocatable :: ys(:), ext(:), weights(:), rws(:)
        real(dp) :: v
        integer :: k, i, j, m
        do j=0,p-1
            k=(n-(j+1))/p+1
            allocate(ys(0:k-1), ext(0:k+1), weights(0:k-1), rws(0:k-1))
            do i=0,k-1
                ys(i)=y(i*p+j)
                rws(i)=rw(i*p+j+1)
            end do
            call stl_ess(ys,k,ns,degree,jump,userw,rws,ext(1:))
            v=stl_est(ys,k,ns,degree,0,1,min(ns,k),weights,userw,rws)
            if (ieee_is_nan(v)) v=ext(1)
            ext(0)=v
            v=stl_est(ys,k,ns,degree,k+1,max(1,k-ns+1),k,weights,userw,rws)
            if (ieee_is_nan(v)) v=ext(k)
            ext(k+1)=v
            do m=0,k+1
                extended(m*p+j)=ext(m)
            end do
            deallocate(ys,ext,weights,rws)
        end do
    end subroutine stl_ss

    function stl_est(y,n,window,degree,xs,first,last,weight,userw,rw) result(estimated)
        !! Tricube local-polynomial fit evaluated at potentially extrapolated xs.
        real(dp), intent(in) :: y(0:)       !! observed subseries
        integer, intent(in) :: n           !! number of observations
        integer, intent(in) :: window      !! smoother span
        integer, intent(in) :: degree      !! local degree (0/1)
        integer, intent(in) :: xs          !! evaluation x, 1-based (may be 0/n+1)
        integer, intent(in) :: first       !! 1-based first neighborhood observation
        integer, intent(in) :: last        !! 1-based last neighborhood observation
        real(dp), intent(inout) :: weight(0:) !! reusable weight buffer
        logical, intent(in) :: userw       !! use robust weights if true
        real(dp), intent(in) :: rw(0:)     !! robust per-observation weights
        real(dp) :: estimated, h, h9, h1, a, b, c, r, rng
        integer :: j
        rng=real(n-1,dp)
        h=real(max(xs-first,last-xs),dp)
        if (window>n) h=h+real((window-n)/2,dp)
        h9=0.999_dp*h
        h1=0.001_dp*h
        a=0.0_dp
        do j=first-1,last-1
            weight(j)=0.0_dp
            r=abs(real(j+1-xs,dp))
            if (r<=h9) then
                if (r<=h1) then
                    weight(j)=1.0_dp
                else
                    weight(j)=(1.0_dp-(r/h)**3)**3
                end if
                if (userw) weight(j)=weight(j)*rw(j)
                a=a+weight(j)
            end if
        end do
        if (a<=0.0_dp) then
            estimated=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        do j=first-1,last-1
            weight(j)=weight(j)/a
        end do
        if (h>0.0_dp .and. degree>0) then
            a=0.0_dp
            do j=first-1,last-1
                a=a+weight(j)*real(j+1,dp)
            end do
            b=real(xs,dp)-a
            c=0.0_dp
            do j=first-1,last-1
                c=c+weight(j)*(real(j+1,dp)-a)**2
            end do
            if (sqrt(max(c,0.0_dp))>0.001_dp*rng) then
                b=b/c
                do j=first-1,last-1
                    weight(j)=weight(j)*(b*(real(j+1,dp)-a)+1.0_dp)
                end do
            end if
        end if
        estimated=0.0_dp
        do j=first-1,last-1
            estimated=estimated+weight(j)*y(j)
        end do
    end function stl_est

    subroutine stl_ess(y,n,window,degree,jump,userw,rw,ys)
        !! LOESS with optional skips and linear interpolation between fits.
        real(dp), intent(in) :: y(0:)         !! input series
        integer, intent(in) :: n             !! series length
        integer, intent(in) :: window        !! number of neighbors
        integer, intent(in) :: degree        !! polynomial degree
        integer, intent(in) :: jump          !! interpolation stride
        logical, intent(in) :: userw         !! use robustness weights
        real(dp), intent(in) :: rw(0:)       !! robust weights
        real(dp), intent(out) :: ys(0:)      !! fitted series
        real(dp), allocatable :: scratch(:)
        real(dp) :: delta
        integer :: newjump, i, j, k, left, right, nsh
        allocate(scratch(0:n-1))
        if (n<2) then
            ys(0)=y(0)
            return
        end if
        newjump=min(jump,n-1)
        left=1
        right=n
        if (window>=n) then
            i=0
            do while (i<n)
                ys(i)=stl_est(y,n,window,degree,i+1,left,right,scratch,userw,rw)
                if (ieee_is_nan(ys(i))) ys(i)=y(i)
                i=i+newjump
            end do
        else if (newjump==1) then
            nsh=(window+2)/2
            left=1
            right=window
            do i=0,n-1
                if (i+1>nsh .and. right/=n) then
                    left=left+1
                    right=right+1
                end if
                ys(i)=stl_est(y,n,window,degree,i+1,left,right,scratch,userw,rw)
                if (ieee_is_nan(ys(i))) ys(i)=y(i)
            end do
        else
            nsh=(window+1)/2
            i=0
            do while (i<n)
                if (i+1<nsh) then
                    left=1
                    right=window
                else if (i+1>=n-nsh+1) then
                    left=n-window+1
                    right=n
                else
                    left=i+2-nsh
                    right=window+i+1-nsh
                end if
                ys(i)=stl_est(y,n,window,degree,i+1,left,right,scratch,userw,rw)
                if (ieee_is_nan(ys(i))) ys(i)=y(i)
                i=i+newjump
            end do
        end if
        if (newjump==1) return
        i=0
        do while (i<n-newjump)
            delta=(ys(i+newjump)-ys(i))/real(newjump,dp)
            do j=i,i+newjump-1
                ys(j)=ys(i)+delta*real(j-i,dp)
            end do
            i=i+newjump
        end do
        k=((n-1)/newjump)*newjump+1
        if (k/=n) then
            ys(n-1)=stl_est(y,n,window,degree,n,left,right,scratch,userw,rw)
            if (ieee_is_nan(ys(n-1))) ys(n-1)=y(n-1)
            if (k/=n-1) then
                delta=(ys(n-1)-ys(k-1))/real(n-k,dp)
                do j=k,n-1
                    ys(j)=ys(k-1)+delta*real(j+1-k,dp)
                end do
            end if
        end if
    end subroutine stl_ess

    subroutine stl_ma(x,n,window,ys)
        !! Rolling moving-average, matching statsmodels STL's update order.
        real(dp), intent(in) :: x(0:)       !! n observations
        integer, intent(in) :: n           !! length of input
        integer, intent(in) :: window      !! length of filter
        real(dp), intent(out) :: ys(0:)     !! output n-window+1
        real(dp) :: v, inv
        integer :: i
        v=0.0_dp
        do i=0,window-1
            v=v+x(i)
        end do
        inv=real(window,dp)
        ys(0)=v/inv
        do i=1,n-window
            v=v+x(i+window-1)-x(i-1)
            ys(i)=v/inv
        end do
    end subroutine stl_ma

    subroutine stl_fts(extended,n,p,filtered)
        !! Apply (p,p,3) moving-average filter, yielding an n-vector.
        real(dp), intent(in) :: extended(0:) !! n+2p extended seasonal component
        integer, intent(in) :: n           !! original length
        integer, intent(in) :: p           !! period
        real(dp), intent(out) :: filtered(0:) !! low-pass signal, length n
        real(dp), allocatable :: tmp1(:), tmp2(:)
        allocate(tmp1(0:n+p),tmp2(0:n+1))
        call stl_ma(extended,n+2*p,p,tmp1)
        call stl_ma(tmp1,n+p+1,p,tmp2)
        call stl_ma(tmp2,n+2,3,filtered)
    end subroutine stl_fts

    subroutine heapsort(a)
        !! Ascending heapsort, O(n log n) robustness median support.
        real(dp), intent(inout) :: a(:)     !! values in ascending order on return
        real(dp) :: v
        integer :: n, i, endidx
        n=size(a)
        do i=n/2,1,-1
            call sift_down(a,i,n)
        end do
        do endidx=n,2,-1
            v=a(1)
            a(1)=a(endidx)
            a(endidx)=v
            call sift_down(a,1,endidx-1)
        end do
    end subroutine heapsort

    subroutine sift_down(a,first,last)
        real(dp), intent(inout) :: a(:) !! max heap
        integer, intent(in) :: first    !! first heap index
        integer, intent(in) :: last     !! heap size
        real(dp) :: v
        integer :: child, root
        root=first
        do while (2*root<=last)
            child=2*root
            if (child+1<=last) then
                if (a(child)<a(child+1)) child=child+1
            end if
            if (a(root)>=a(child)) exit
            v=a(root)
            a(root)=a(child)
            a(child)=v
            root=child
        end do
    end subroutine sift_down
end module statsmodels_seasonal
