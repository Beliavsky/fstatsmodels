! SPDX-License-Identifier: MIT
! LOWESS local-linear smoother and direct univariate kernel density estimation.
! Mathematical implementations of statsmodels.nonparametric public APIs.
! The KDE is a direct O(n * gridsize) estimator (no FFT approximation).
module statsmodels_nonparametric
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_kernel_censored_regression, only : censored_kernel_fit, &
        censored_kernel_cv, censored_kernel_bandwidth, censored_kernel_fit_auto, &
        censored_kernel_results, censored_kernel_cv_results, &
        censored_kernel_bandwidth_results, censored_kernel_weights
    use statsmodels_jonckheere_terpstra, only : jonckheere_terpstra, &
        jonckheere_terpstra_samples, jonckheere_terpstra_results, ordered_sample
    use statsmodels_stattools, only : medcouple, robust_skewness, &
        robust_kurtosis, expected_robust_kurtosis, &
        omni_normtest, omni_normtest_results
    use statsmodels_runs, only : runstest_1samp, runstest_2samp, &
        median_test_ksample, sign_test, runs_test_results, median_test_results, sign_test_results
    use statsmodels_rank_compare, only : rank_compare_2indep, rank_compare_2ordinal, &
        brunner_munzel, rank_compare_results, rank_prob_test_results, rank_tost_results, &
        samplesize_rank_compare_onetail, power_rank_compare_onetail, &
        rank_samplesize_results, rank_power_results
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp), sqrt2 = sqrt(2.0_dp)
    public :: rank_compare_2indep, rank_compare_2ordinal, brunner_munzel
    public :: rank_compare_results, rank_prob_test_results, rank_tost_results
    public :: medcouple, robust_skewness, robust_kurtosis, expected_robust_kurtosis, &
        omni_normtest, omni_normtest_results
    public :: runstest_1samp, runstest_2samp, median_test_ksample, sign_test
    public :: runs_test_results, median_test_results, sign_test_results
    public :: samplesize_rank_compare_onetail, power_rank_compare_onetail
    public :: rank_samplesize_results, rank_power_results
    public :: lowess_fit, lowess, lowess_results, kde_univariate_fit, kde_results
    public :: censored_kernel_fit, censored_kernel_cv, censored_kernel_bandwidth
    public :: censored_kernel_fit_auto, censored_kernel_results, censored_kernel_cv_results
    public :: censored_kernel_bandwidth_results, censored_kernel_weights
    public :: jonckheere_terpstra, jonckheere_terpstra_samples, &
        jonckheere_terpstra_results, ordered_sample

    type :: lowess_results
        real(dp), allocatable :: sorted_x(:)       !! sorted observed x, length n
        real(dp), allocatable :: fitted(:)         !! fitted at sorted observed x
        real(dp), allocatable :: fitted_original(:) !! fits in original observation order
        real(dp), allocatable :: robust_weights(:) !! final robustness weights in sorted order
        real(dp), allocatable :: eval_x(:)         !! supplied prediction positions, if any
        real(dp), allocatable :: eval_y(:)         !! predictions at eval_x, if any
        real(dp) :: frac = 2.0_dp / 3.0_dp
        real(dp) :: delta = 0.0_dp
        integer :: it = 3
        integer :: nobs = 0
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
    end type lowess_results

    type :: kde_results
        real(dp), allocatable :: sample(:)     !! retained sample (after optional clipping)
        real(dp), allocatable :: weights(:)    !! normalized positive sample weights
        real(dp), allocatable :: support(:)    !! equally spaced evaluation grid
        real(dp), allocatable :: density(:)    !! density on support
        real(dp) :: bw = 0.0_dp
        character(len=8) :: kernel = 'gau'
        integer :: nobs = 0
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: evaluate => kde_evaluate
        procedure :: cdf_at => kde_cdf_at
    end type kde_results

contains

    function lowess_fit(y, x, frac, it, delta, xvals) result(fit)
        !! Locally weighted linear regression with optional robust reweighting.
        !! Input observations may be unsorted; all values must be finite.
        real(dp), intent(in) :: y(:)                !! response, n observations
        real(dp), intent(in) :: x(:)                !! predictor, n observations
        real(dp), optional, intent(in) :: frac     !! local span fraction (0,1], default 2/3
        integer, optional, intent(in) :: it        !! robustness reweightings, default 3
        real(dp), optional, intent(in) :: delta    !! interpolation skip distance, default 0
        real(dp), optional, intent(in) :: xvals(:) !! evaluation positions; requires delta=0
        type(lowess_results) :: fit
        real(dp), allocatable :: xs(:), ys(:), ws(:), estimates(:), residuals(:), vals(:), tmp(:)
        integer, allocatable :: indices(:)
        integer :: n, k, i, iteration
        real(dp) :: med, cutoff, u

        n = size(x)
        fit%nobs = n
        if (size(y) /= n .or. n < 2) then
            fit%message = 'LOWESS requires x and y with same length >= 2'
            return
        end if
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) then
            fit%message = 'LOWESS requires finite observations'
            return
        end if
        if (present(xvals)) then
            if (.not. all(ieee_is_finite(xvals))) then
                fit%message = 'LOWESS evaluation positions must be finite'
                return
            end if
        end if
        if (present(frac)) fit%frac = frac
        if (present(it)) fit%it = it
        if (present(delta)) fit%delta = delta
        if (.not. ieee_is_finite(fit%frac) .or. fit%frac <= 0.0_dp .or. fit%frac > 1.0_dp) then
            fit%message = 'LOWESS frac must lie in (0,1]'
            return
        end if
        if (fit%it < 0 .or. .not.ieee_is_finite(fit%delta) .or. fit%delta < 0.0_dp) then
            fit%message = 'LOWESS it and delta must be nonnegative'
            return
        end if
        if (present(xvals) .and. fit%delta > 0.0_dp) then
            fit%message = 'LOWESS xvals cannot be combined with delta'
            return
        end if
        k = min(n,max(2,int(fit%frac*real(n,dp))))
        call stable_order(x,indices)
        xs = x(indices)
        ys = y(indices)
        allocate(ws(n), estimates(n), residuals(n), vals(n))
        ws = 1.0_dp
        do iteration=0,fit%it
            call lowess_curve(xs,ys,ws,k,fit%delta,estimates)
            if (iteration == fit%it) exit
            residuals = abs(ys-estimates)
            tmp = residuals
            call sort_real(tmp)
            med = percentile_sorted(tmp,0.5_dp)
            cutoff = 6.0_dp*med
            if (cutoff <= tiny(1.0_dp)) then
                ws = 1.0_dp
            else
                do i=1,n
                    u = min(1.0_dp, residuals(i)/cutoff)
                    ws(i) = (1.0_dp-u*u)**2
                end do
            end if
        end do
        fit%sorted_x = xs
        fit%fitted = estimates
        allocate(fit%fitted_original(n))
        fit%fitted_original(indices) = estimates
        fit%robust_weights = ws
        if (present(xvals)) then
            fit%eval_x = xvals
            allocate(fit%eval_y(size(xvals)))
            do i=1,size(xvals)
                fit%eval_y(i) = local_linear(xs,ys,ws,xvals(i),k)
            end do
        end if
        fit%status = 0
        fit%message = 'OK'
    end function lowess_fit

    function lowess(y, x, frac, it, delta) result(sorted_fit)
        !! statsmodels-style two-column sorted LOWESS result; empty on error.
        real(dp), intent(in) :: y(:)             !! observed responses
        real(dp), intent(in) :: x(:)             !! observed regressors
        real(dp), optional, intent(in) :: frac  !! local span (default 2/3)
        integer, optional, intent(in) :: it     !! robustness iterations (default 3)
        real(dp), optional, intent(in) :: delta !! interpolation threshold (default 0)
        real(dp), allocatable :: sorted_fit(:,:) !! (n,2) x and fitted response
        type(lowess_results) :: fit
        integer :: n
        fit = lowess_fit(y,x,frac,it,delta)
        if (fit%status /= 0) then
            allocate(sorted_fit(0,2))
            return
        end if
        n = size(fit%fitted)
        allocate(sorted_fit(n,2))
        sorted_fit(:,1) = fit%sorted_x
        sorted_fit(:,2) = fit%fitted
    end function lowess

    subroutine lowess_curve(x,y,robust,k,delta,fitted)
        real(dp), intent(in) :: x(:)             !! sorted regressors
        real(dp), intent(in) :: y(:)             !! sorted responses
        real(dp), intent(in) :: robust(:)        !! robustness weights
        integer, intent(in) :: k                !! nearest-neighbor span count
        real(dp), intent(in) :: delta           !! interpolation skip distance
        real(dp), intent(out) :: fitted(:)      !! sorted fitted responses
        integer :: n, first, last, j
        real(dp) :: fraction
        n = size(x)
        if (delta <= 0.0_dp) then
            do j=1,n
                fitted(j) = local_linear(x,y,robust,x(j),k)
            end do
            return
        end if
        first=1
        fitted(first)=local_linear(x,y,robust,x(first),k)
        do while(first<n)
            last=first+1
            do while(last<n)
                if (x(last+1)-x(first)>delta) exit
                last=last+1
            end do
            if (last==first) last=first+1
            fitted(last)=local_linear(x,y,robust,x(last),k)
            if (x(last)>x(first)) then
                do j=first+1,last-1
                    fraction=(x(j)-x(first))/(x(last)-x(first))
                    fitted(j)=(1.0_dp-fraction)*fitted(first)+fraction*fitted(last)
                end do
            else
                fitted(first+1:last-1)=fitted(first)
            end if
            first=last
        end do
    end subroutine lowess_curve

    real(dp) function local_linear(x,y,robust,at,k) result(value)
        !! Evaluate tricube-weighted local linear least squares at `at`.
        real(dp), intent(in) :: x(:)       !! sorted x observations
        real(dp), intent(in) :: y(:)       !! sorted responses
        real(dp), intent(in) :: robust(:)  !! nonnegative observation weights
        real(dp), intent(in) :: at        !! evaluation position
        integer, intent(in) :: k          !! number of nearest neighbors
        integer :: left, right, i, n
        real(dp) :: radius, d, u, w, total, xm, ym, xx, xy, offset
        n=size(x)
        left=1
        right=k
        do while(right < n)
            if (abs(x(right+1)-at) >= abs(x(left)-at)) exit
            left=left+1
            right=right+1
        end do
        radius=max(abs(x(left)-at),abs(x(right)-at))
        total=0.0_dp
        xm=0.0_dp
        ym=0.0_dp
        if (radius<=tiny(1.0_dp)) then
            do i=left,right
                w=robust(i)
                total=total+w
                ym=ym+w*y(i)
            end do
            if (total>tiny(1.0_dp)) then
                value=ym/total
            else
                value=sum(y(left:right))/real(k,dp)
            end if
            return
        end if
        do i=left,right
            d=abs(x(i)-at)/radius
            if (d>=1.0_dp) cycle
            u=1.0_dp-d**3
            w=robust(i)*u**3
            total=total+w
            xm=xm+w*x(i)
            ym=ym+w*y(i)
        end do
        if (total<=tiny(1.0_dp)) then
            ! Match local constant fallback in zero-effective-weight neighborhoods.
            value=sum(y(left:right))/real(k,dp)
            return
        end if
        xm=xm/total
        ym=ym/total
        xx=0.0_dp
        xy=0.0_dp
        do i=left,right
            d=abs(x(i)-at)/radius
            if (d>=1.0_dp) cycle
            u=1.0_dp-d**3
            w=robust(i)*u**3
            offset=x(i)-xm
            xx=xx+w*offset**2
            xy=xy+w*offset*(y(i)-ym)
        end do
        value=ym
        if (xx>epsilon(1.0_dp)*total*max(1.0_dp,abs(xm))**2) &
            value=ym+(xy/xx)*(at-xm)
    end function local_linear

    function kde_univariate_fit(x, kernel, bw_method, bw, gridsize, cut, adjust, weights, clip) result(fit)
        !! Direct, fixed-bandwidth kernel density estimation; fft=False analogue.
        real(dp), intent(in) :: x(:)                      !! observed sample
        character(len=*), optional, intent(in) :: kernel  !! gau,epa,uni,tri,biw,triw,cos
        character(len=*), optional, intent(in) :: bw_method !! normal_reference,scott,silverman
        real(dp), optional, intent(in) :: bw             !! positive explicit base bandwidth
        integer, optional, intent(in) :: gridsize        !! grid length, default max(50,n)
        real(dp), optional, intent(in) :: cut            !! grid extension in bandwidths, default 3
        real(dp), optional, intent(in) :: adjust         !! bandwidth multiplier, default 1
        real(dp), optional, intent(in) :: weights(:)     !! nonnegative observation weights
        real(dp), optional, intent(in) :: clip(2)        !! strict lower/upper clipping bounds
        type(kde_results) :: fit
        real(dp), allocatable :: a(:), w(:), sorted(:)
        real(dp) :: iqr, sigma, spread, lo, hi, adjustment, extend, coeff, total_weight
        integer :: i,n, count, m, g
        character(len=18) :: choice

        n=size(x)
        if (n<2 .or. .not. all(ieee_is_finite(x))) then
            fit%message='KDE requires at least two finite observations'
            return
        end if
        fit%kernel='gau'
        if (present(kernel)) fit%kernel=trim(kernel)
        select case(trim(fit%kernel))
        case('gau','epa','uni','tri','biw','triw','cos')
        case default
            fit%message='Unknown KDE kernel'
            return
        end select
        if (present(weights)) then
            if (size(weights)/=n) then
                fit%message='KDE weights must match x length'
                return
            end if
            if (.not.all(ieee_is_finite(weights)) .or. any(weights<0.0_dp)) then
                fit%message='KDE requires finite, nonnegative weights'
                return
            end if
        end if
        adjustment=1.0_dp
        if (present(adjust)) adjustment=adjust
        extend=3.0_dp
        if (present(cut)) extend=cut
        if (.not.ieee_is_finite(adjustment) .or. adjustment<=0.0_dp .or. &
            .not.ieee_is_finite(extend) .or. extend<0.0_dp) then
            fit%message='KDE adjust must be positive and cut nonnegative'
            return
        end if
        m=max(50,n)
        if (present(gridsize)) m=gridsize
        if (m<2) then
            fit%message='KDE gridsize must be >= 2'
            return
        end if
        if (present(clip)) then
            if (clip(1)>=clip(2)) then
                fit%message='KDE clip range must be increasing'
                return
            end if
        end if
        count=0
        do i=1,n
            if (present(clip)) then
                if (x(i)<=clip(1) .or. x(i)>=clip(2)) cycle
            end if
            count=count+1
        end do
        if (count<2) then
            fit%message='KDE clipping left fewer than two samples'
            return
        end if
        allocate(a(count),w(count))
        g=0
        do i=1,n
            if (present(clip)) then
                if (x(i)<=clip(1) .or. x(i)>=clip(2)) cycle
            end if
            g=g+1
            a(g)=x(i)
            w(g)=1.0_dp
            if (present(weights)) w(g)=weights(i)
        end do
        total_weight=sum(w)
        if (total_weight<=tiny(1.0_dp)) then
            fit%message='KDE requires positive total weight'
            return
        end if
        w=w/total_weight
        fit%nobs=count
        if (present(bw)) then
            fit%bw=bw
        else
            choice='normal_reference'
            if (present(bw_method)) choice=trim(bw_method)
            select case(trim(choice))
            case('normal_reference','scott','silverman')
            case default
                fit%message='Unknown KDE bandwidth method'
                return
            end select
            sorted=a
            call sort_real(sorted)
            iqr=percentile_sorted(sorted,0.75_dp)-percentile_sorted(sorted,0.25_dp)
            sigma=sqrt(sum((a-sum(a)/real(count,dp))**2)/real(count-1,dp))
            spread=min(sigma,iqr/1.349_dp)
            coeff=1.059_dp
            if (choice=='silverman') coeff=0.9_dp
            if (choice=='normal_reference') then
                select case(trim(fit%kernel))
                case('gau')
                    coeff=1.0592238410488122_dp
                case('epa')
                    coeff=2.344914356323711_dp
                case('uni')
                    coeff=1.8431099195302554_dp
                case('tri')
                    coeff=2.5760303892892913_dp
                case('biw')
                    coeff=2.777936682192678_dp
                case('triw')
                    coeff=3.154480796737293_dp
                case('cos')
                    coeff=2.409709532853482_dp
                end select
            end if
            fit%bw=coeff*spread*real(count,dp)**(-0.2_dp)
        end if
        fit%bw=fit%bw*adjustment
        if (.not.ieee_is_finite(fit%bw) .or. fit%bw<=0.0_dp) then
            fit%message='Invalid or zero KDE bandwidth'
            return
        end if
        lo=minval(a)-extend*fit%bw
        hi=maxval(a)+extend*fit%bw
        allocate(fit%support(m),fit%density(m))
        do i=1,m
            fit%support(i)=lo+(hi-lo)*real(i-1,dp)/real(m-1,dp)
        end do
        fit%sample=a
        fit%weights=w
        fit%density=fit%evaluate(fit%support)
        fit%status=0
        fit%message='OK'
    end function kde_univariate_fit

    function kde_evaluate(fit, positions) result(density)
        class(kde_results), intent(in) :: fit !! fitted KDE model
        real(dp), intent(in) :: positions(:)   !! evaluation positions
        real(dp), allocatable :: density(:)    !! estimated probability density
        integer :: j,i
        real(dp) :: t
        allocate(density(size(positions)))
        density=0.0_dp
        if (.not.allocated(fit%sample)) return
        if (fit%bw<=0.0_dp) return
        do j=1,size(positions)
            do i=1,size(fit%sample)
                t=(positions(j)-fit%sample(i))/fit%bw
                density(j)=density(j)+fit%weights(i)*kernel_value(t,fit%kernel)
            end do
        end do
        density=density/fit%bw
    end function kde_evaluate

    function kde_cdf_at(fit,positions) result(cdf)
        !! Exact fixed-bandwidth kernel-mixture CDF, not grid-based quadrature.
        class(kde_results), intent(in) :: fit !! fitted KDE model
        real(dp), intent(in) :: positions(:)   !! points at which CDF is desired
        real(dp), allocatable :: cdf(:)        !! kernel-mixture CDF on R
        integer :: j,i
        real(dp) :: t
        allocate(cdf(size(positions)))
        cdf=0.0_dp
        if (.not.allocated(fit%sample)) return
        if (fit%bw<=0.0_dp) return
        do j=1,size(positions)
            do i=1,size(fit%sample)
                t=(positions(j)-fit%sample(i))/fit%bw
                cdf(j)=cdf(j)+fit%weights(i)*kernel_cdf(t,fit%kernel)
            end do
        end do
    end function kde_cdf_at

    real(dp) function kernel_value(t,kernel) result(value)
        real(dp), intent(in) :: t            !! scaled difference
        character(len=*), intent(in) :: kernel !! short kernel label
        real(dp) :: z
        value=0.0_dp
        if (kernel=='gau') then
            if (abs(t)<38.0_dp) value=exp(-0.5_dp*t*t)/sqrt(2.0_dp*pi)
            return
        end if
        if (abs(t)>=1.0_dp) return
        z=1.0_dp-t*t
        select case(kernel)
        case('epa')
            value=0.75_dp*z
        case('uni')
            value=0.5_dp
        case('tri')
            value=1.0_dp-abs(t)
        case('biw')
            value=15.0_dp/16.0_dp*z*z
        case('triw')
            value=35.0_dp/32.0_dp*z**3
        case('cos')
            value=pi/4.0_dp*cos(pi*t/2.0_dp)
        end select
    end function kernel_value

    real(dp) function kernel_cdf(t,kernel) result(value)
        real(dp), intent(in) :: t            !! scaled evaluation position
        character(len=*), intent(in) :: kernel !! short kernel label
        if (kernel=='gau') then
            value=0.5_dp*erfc(-t/sqrt2)
            return
        end if
        if (t<=-1.0_dp) then
            value=0.0_dp
            return
        else if (t>=1.0_dp) then
            value=1.0_dp
            return
        end if
        select case(kernel)
        case('epa')
            value=0.5_dp+0.75_dp*(t-t**3/3.0_dp)
        case('uni')
            value=0.5_dp*(1.0_dp+t)
        case('tri')
            if (t<0.0_dp) then
                value=0.5_dp*(1.0_dp+t)**2
            else
                value=1.0_dp-0.5_dp*(1.0_dp-t)**2
            end if
        case('biw')
            value=0.5_dp+(15.0_dp/16.0_dp)*(t-2.0_dp*t**3/3.0_dp+t**5/5.0_dp)
        case('triw')
            value=0.5_dp+(35.0_dp/32.0_dp)*(t-t**3+3.0_dp*t**5/5.0_dp-t**7/7.0_dp)
        case('cos')
            value=0.5_dp+0.5_dp*sin(pi*t/2.0_dp)
        case default
            value=0.0_dp
        end select
    end function kernel_cdf

    subroutine stable_order(x,order)
        real(dp), intent(in) :: x(:)       !! array to sort by
        integer, allocatable, intent(out) :: order(:) !! stable ascending permutation
        integer :: i,j,key
        allocate(order(size(x)))
        do i=1,size(x)
            order(i)=i
        end do
        do i=2,size(x)
            key=order(i)
            j=i-1
            do while(j>=1)
                if (x(order(j))<=x(key)) exit
                order(j+1)=order(j)
                j=j-1
            end do
            order(j+1)=key
        end do
    end subroutine stable_order

    subroutine sort_real(x)
        real(dp), intent(inout) :: x(:) !! sorted in place, ascending
        integer :: i,j
        real(dp) :: temp
        do i=2,size(x)
            temp=x(i)
            j=i-1
            do while(j>=1)
                if (x(j)<=temp) exit
                x(j+1)=x(j)
                j=j-1
            end do
            x(j+1)=temp
        end do
    end subroutine sort_real

    real(dp) function percentile_sorted(x,p) result(value)
        real(dp), intent(in) :: x(:) !! ascending sorted array
        real(dp), intent(in) :: p    !! percentile as fraction in [0,1]
        real(dp) :: pos, fraction
        integer :: left
        pos=p*real(size(x)-1,dp)
        left=int(pos)+1
        if (left>=size(x)) then
            value=x(size(x))
            return
        end if
        fraction=pos-real(left-1,dp)
        value=(1.0_dp-fraction)*x(left)+fraction*x(left+1)
    end function percentile_sorted
end module statsmodels_nonparametric
