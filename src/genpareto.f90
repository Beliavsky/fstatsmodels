! SPDX-License-Identifier: MIT
! Generalized Pareto and POT methods inspired by statsmodels.sandbox.distributions.genpareto.
! Conventional shape xi = -c in the upstream genpareto2 distribution.
module statsmodels_genpareto
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use scifort_math, only : quiet_nan, negative_infinity, log1p_safe, expm1_safe
    implicit none
    private
    integer, parameter :: dp = real64
    public :: genpareto_pdf, genpareto_logpdf, genpareto_cdf, genpareto_sf, genpareto_logcdf, genpareto_logsf
    public :: genpareto_ppf, genpareto_isf, genpareto_moment, genpareto_entropy, genpareto_rvs
    public :: genpareto2_pdf, genpareto2_logpdf, genpareto2_cdf, genpareto2_sf, genpareto2_ppf, genpareto2_isf
    public :: paramstopot, paramsfrompot, meanexcess, meanexcess_emp, genpareto_fit, genpareto_fit_results
    public :: pot_fit, pot_results, pot_threshold_diagnostics, pot_threshold_result

    type :: genpareto_fit_results
        real(dp) :: shape = 0.0_dp, scale = 0.0_dp, loglike = 0.0_dp
        real(dp) :: cov(2,2) = 0.0_dp, bse(2) = 0.0_dp
        integer :: nobs = 0, status = 1, evaluations = 0
        logical :: converged = .false., at_boundary = .false., inference_valid = .false.
        character(:), allocatable :: message
    end type genpareto_fit_results

    type :: pot_results
        type(genpareto_fit_results) :: fit
        real(dp) :: threshold = 0.0_dp, exceedance_rate = 0.0_dp
        integer :: nobs = 0, nexceed = 0
    contains
        procedure :: sf => pot_sf
        procedure :: isf => pot_isf
        procedure :: var => pot_var
        procedure :: expected_shortfall => pot_expected_shortfall
        procedure :: return_level => pot_return_level
    end type pot_results

    type :: pot_threshold_result
        type(pot_results) :: model
        real(dp) :: empirical_mean_excess = 0.0_dp, modified_scale = 0.0_dp
    end type pot_threshold_result
contains
    pure real(dp) function posinf() result(v)
        v = ieee_value(0.0_dp,ieee_positive_inf)
    end function posinf

    pure elemental subroutine gpd_logs(x,shape,scale,loc,ls,lp)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp), intent(out) :: ls
        real(dp), intent(out) :: lp
        real(dp) :: b,a,y,z,t,l,endpt,delta
        a = 0.0_dp
        b = 1.0_dp
        if (present(loc)) a = loc
        if (present(scale)) b = scale
        ls = quiet_nan(0.0_dp)
        lp = ls
        if (.not. all(ieee_is_finite([shape,a,b])) .or. b <= 0.0_dp .or. ieee_is_nan(x)) return
        if (x < a) then
            ls = 0.0_dp
            lp = negative_infinity(0.0_dp)
            return
        end if
        y = x-a
        if (y == 0.0_dp) then
            ls = 0.0_dp
            lp = -log(b)
            return
        end if
        endpt = posinf()
        if (shape < 0.0_dp) then
            endpt = a-b/shape
            if (x >= endpt .and. ieee_is_finite(endpt)) then
                ls = negative_infinity(0.0_dp)
                lp = ls
                if (x == endpt) then
                    if (shape == -1.0_dp) lp = -log(b)
                    if (shape < -1.0_dp) lp = posinf()
                end if
                return
            end if
        end if
        if (.not. ieee_is_finite(x)) then
            ls = negative_infinity(0.0_dp)
            lp = ls
            return
        end if
        z = y/b
        if (shape == 0.0_dp) then
            ls = -z
            lp = ls-log(b)
            return
        end if
        t = shape*z
        if (.not. ieee_is_finite(t) .or. z == 0.0_dp) then
            ! Avoid overflow/underflow in the standardization or product.
            if (ieee_is_finite(y)) then
                l = log(abs(shape))+log(y)-log(b)
            else
                l = log(abs(shape))+log(max(abs(x),abs(a)))+log1p_safe(min(abs(x),abs(a))/max(abs(x),abs(a)))-log(b)
            end if
            if (shape < 0.0_dp) then
                if (l >= 0.0_dp) then
                    ls = negative_infinity(0.0_dp)
                    lp = ls
                    return
                end if
                if (l < -log(2.0_dp)) then
                    l = log1p_safe(-exp(l))
                else
                    l = log(-expm1_safe(l))
                end if
            else if (l > 0.0_dp) then
                l = l+log1p_safe(exp(-l))
            else
                l = log1p_safe(exp(l))
            end if
            ls = -l/shape
        else if (t <= -1.0_dp) then
            ! Rounding can put an interior point at t=-1.
            delta = (endpt-x)/(-b/shape)
            if (delta <= 0.0_dp) then
                ls = negative_infinity(0.0_dp)
                lp = ls
                return
            end if
            l = log(delta)
            ls = -l/shape
        else if (t == 0.0_dp) then
            l = 0.0_dp
            ls = -z
        else
            l = log1p_safe(t)
            if (abs(t) < 0.5_dp) then
                ls = -z*(l/t)
            else
                ls = -l/shape
            end if
        end if
        lp = ls-l-log(b)
    end subroutine gpd_logs

    pure elemental real(dp) function genpareto_logpdf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp) :: ls
        call gpd_logs(x,shape,scale,loc,ls,v)
    end function genpareto_logpdf

    pure elemental real(dp) function genpareto_logsf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp) :: lp
        call gpd_logs(x,shape,scale,loc,v,lp)
    end function genpareto_logsf

    pure elemental real(dp) function genpareto_pdf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = exp(genpareto_logpdf(x,shape,scale,loc))
    end function genpareto_pdf

    pure elemental real(dp) function genpareto_sf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = exp(genpareto_logsf(x,shape,scale,loc))
    end function genpareto_sf

    pure elemental real(dp) function genpareto_cdf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = -expm1_safe(genpareto_logsf(x,shape,scale,loc))
    end function genpareto_cdf

    pure elemental real(dp) function genpareto_logcdf(x,shape,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp) :: ls
        ls = genpareto_logsf(x,shape,scale,loc)
        v = quiet_nan(0.0_dp)
        if (ieee_is_nan(ls)) return
        if (ls == 0.0_dp) then
            v = negative_infinity(0.0_dp)
        else if (ls < -log(2.0_dp)) then
            v = log1p_safe(-exp(ls))
        else
            v = log(-expm1_safe(ls))
        end if
    end function genpareto_logcdf

    pure elemental real(dp) function quantile_logtail(ls,shape,scale,loc) result(v)
        real(dp), intent(in) :: ls
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp) :: a,b,t,w,z
        a = 0.0_dp
        b = 1.0_dp
        if (present(loc)) a = loc
        if (present(scale)) b = scale
        v = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([shape,a,b])) .or. b <= 0.0_dp .or. ieee_is_nan(ls) .or. ls > 0.0_dp) return
        if (ls == negative_infinity(0.0_dp)) then
            v = posinf()
            if (shape < 0.0_dp) v = a-b/shape
            return
        end if
        if (shape == 0.0_dp) then
            v = a-b*ls
            return
        end if
        t = -shape*ls
        if (t == 0.0_dp) then
            v = a-b*ls
        else if (abs(t) < 0.5_dp) then
            v = a-b*ls*(expm1_safe(t)/t)
        else if (t > 50.0_dp) then
            ! Combine the scale before exponentiation to avoid intermediate overflow.
            w = log(b)-log(shape)+t+log1p_safe(-exp(-t))
            v = a+exp(w)
        else
            z = expm1_safe(t)
            v = a+(b/shape)*z
        end if
    end function quantile_logtail

    pure elemental real(dp) function genpareto_ppf(p,shape,scale,loc) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = quiet_nan(0.0_dp)
        if (.not. ieee_is_finite(p) .or. p < 0.0_dp .or. p > 1.0_dp) return
        if (p == 1.0_dp) then
            v = quantile_logtail(negative_infinity(0.0_dp),shape,scale,loc)
        else
            v = quantile_logtail(log1p_safe(-p),shape,scale,loc)
        end if
    end function genpareto_ppf

    pure elemental real(dp) function genpareto_isf(p,shape,scale,loc) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = quiet_nan(0.0_dp)
        if (.not. ieee_is_finite(p) .or. p < 0.0_dp .or. p > 1.0_dp) return
        if (p == 0.0_dp) then
            v = quantile_logtail(negative_infinity(0.0_dp),shape,scale,loc)
        else
            v = quantile_logtail(log(p),shape,scale,loc)
        end if
    end function genpareto_isf

    pure elemental real(dp) function genpareto_moment(n,shape,scale) result(v)
        integer, intent(in) :: n
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp) :: b,l
        integer :: i
        b = 1.0_dp
        if (present(scale)) b = scale
        v = quiet_nan(0.0_dp)
        if (n < 0 .or. .not. all(ieee_is_finite([shape,b])) .or. b <= 0.0_dp) return
        if (real(n,dp)*shape >= 1.0_dp) then
            v = posinf()
            return
        end if
        l = 0.0_dp
        do i=1,n
            l = l+log(b)+log(real(i,dp))-log1p_safe(-real(i,dp)*shape)
        end do
        v = exp(l)
    end function genpareto_moment

    pure elemental real(dp) function genpareto_entropy(shape,scale) result(v)
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp) :: b
        b = 1.0_dp
        if (present(scale)) b = scale
        v = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([shape,b])) .or. b <= 0.0_dp) return
        v = 1.0_dp+shape+log(b)
    end function genpareto_entropy

    function genpareto_rvs(n,shape,scale,loc) result(v)
        integer, intent(in) :: n
        real(dp), intent(in) :: shape
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        real(dp), allocatable :: v(:)
        if (n < 0) error stop 'genpareto_rvs: negative sample size'
        allocate(v(n))
        call random_number(v)
        v = genpareto_ppf(v,shape,scale,loc)
    end function genpareto_rvs

    pure elemental real(dp) function genpareto2_pdf(x,c,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_pdf(x,-c,scale,loc)
    end function genpareto2_pdf

    pure elemental real(dp) function genpareto2_logpdf(x,c,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_logpdf(x,-c,scale,loc)
    end function genpareto2_logpdf

    pure elemental real(dp) function genpareto2_cdf(x,c,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_cdf(x,-c,scale,loc)
    end function genpareto2_cdf

    pure elemental real(dp) function genpareto2_sf(x,c,scale,loc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_sf(x,-c,scale,loc)
    end function genpareto2_sf

    pure elemental real(dp) function genpareto2_ppf(p,c,scale,loc) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_ppf(p,-c,scale,loc)
    end function genpareto2_ppf

    pure elemental real(dp) function genpareto2_isf(p,c,scale,loc) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: c
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: loc
        v = genpareto_isf(p,-c,scale,loc)
    end function genpareto2_isf

    pure elemental subroutine paramstopot(thresh,shape,scale,shape_pot,scale_pot,legacy_sign)
        real(dp), intent(in) :: thresh
        real(dp), intent(in) :: shape
        real(dp), intent(in) :: scale
        real(dp), intent(out) :: shape_pot
        real(dp), intent(out) :: scale_pot
        logical, intent(in), optional :: legacy_sign
        real(dp) :: xi
        xi = shape
        if (present(legacy_sign)) then
            if (legacy_sign) xi = -shape
        end if
        shape_pot = shape
        scale_pot = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([thresh,shape,scale])) .or. scale <= 0.0_dp .or. thresh < 0.0_dp) return
        if (scale+xi*thresh > 0.0_dp) scale_pot = scale+xi*thresh
    end subroutine paramstopot

    pure elemental subroutine paramsfrompot(thresh,shape,scalepot,shape_original,scale_original,legacy_sign)
        real(dp), intent(in) :: thresh
        real(dp), intent(in) :: shape
        real(dp), intent(in) :: scalepot
        real(dp), intent(out) :: shape_original
        real(dp), intent(out) :: scale_original
        logical, intent(in), optional :: legacy_sign
        real(dp) :: xi
        xi = shape
        if (present(legacy_sign)) then
            if (legacy_sign) xi = -shape
        end if
        shape_original = shape
        scale_original = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([thresh,shape,scalepot])) .or. scalepot <= 0.0_dp .or. thresh < 0.0_dp) return
        if (scalepot-xi*thresh > 0.0_dp) scale_original = scalepot-xi*thresh
    end subroutine paramsfrompot

    pure elemental real(dp) function meanexcess(thresh,shape,scale,legacy_sign) result(v)
        real(dp), intent(in) :: thresh
        real(dp), intent(in) :: shape
        real(dp), intent(in) :: scale
        logical, intent(in), optional :: legacy_sign
        real(dp) :: xi,b,s
        xi = shape
        if (present(legacy_sign)) then
            if (legacy_sign) xi = -shape
        end if
        call paramstopot(thresh,xi,scale,s,b)
        v = quiet_nan(0.0_dp)
        if (ieee_is_nan(b)) return
        v = posinf()
        if (xi < 1.0_dp) v = b/(1.0_dp-xi)
    end function meanexcess

    pure recursive subroutine sort_data(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (hi <= lo) return
        mid = lo+(hi-lo)/2
        call sort_data(x,work,lo,mid)
        call sort_data(x,work,mid+1,hi)
        i = lo
        j = mid+1
        do k=lo,hi
            if (i > mid) then
                work(k) = x(j)
                j = j+1
            else if (j > hi) then
                work(k) = x(i)
                i = i+1
            else if (x(i) <= x(j)) then
                work(k) = x(i)
                i = i+1
            else
                work(k) = x(j)
                j = j+1
            end if
        end do
        x(lo:hi) = work(lo:hi)
    end subroutine sort_data

    subroutine meanexcess_emp(data,threshold,excess,conditional_mean,counts,inclusive)
        real(dp), intent(in) :: data(:)
        real(dp), allocatable, intent(out) :: threshold(:)
        real(dp), allocatable, intent(out) :: excess(:)
        real(dp), allocatable, intent(out) :: conditional_mean(:)
        integer, allocatable, intent(out), optional :: counts(:)
        logical, intent(in), optional :: inclusive
        real(dp), allocatable :: work(:)
        integer :: n,i,j,k,m
        real(dp) :: tail_excess,delta,incmean
        logical :: incl
        n = size(data)
        if (.not. all(ieee_is_finite(data))) error stop 'meanexcess_emp: nonfinite observations'
        allocate(threshold(n),excess(n),conditional_mean(n),work(n))
        if (present(counts)) allocate(counts(n))
        if (n == 0) return
        incl = .false.
        if (present(inclusive)) incl = inclusive
        threshold = data
        call sort_data(threshold,work,1,n)
        ! Group equal thresholds and use a stable recurrence for the mean of differences.
        j = n
        tail_excess = 0.0_dp
        m = 0
        do while (j >= 1)
            i = j
            do while (i > 1)
                if (threshold(i-1) /= threshold(j)) exit
                i = i-1
            end do
            if (m > 0) then
                delta = threshold(j+1)-threshold(j)
                tail_excess = tail_excess+delta
            end if
            k = j-i+1
            incmean = tail_excess*(real(m,dp)/real(m+k,dp))
            if (incl) then
                excess(i:j) = incmean
                if (present(counts)) counts(i:j) = m+k
            else
                excess(i:j) = quiet_nan(0.0_dp)
                if (m > 0) excess(i:j) = tail_excess
                if (present(counts)) counts(i:j) = m
            end if
            conditional_mean(i:j) = threshold(i:j)+excess(i:j)
            tail_excess = incmean
            m = m+k
            j = i-1
        end do
    end subroutine meanexcess_emp

    ! Profile over t = xi / beta after scaling exceedances by their maximum.
    ! For fixed t, beta = mean(log(1+t*x))/t, xi = t*beta.
    ! z=log(1+t) is scanned for stationary minima; the two shape boundaries
    ! are also optimized independently over scale.
    function genpareto_fit(exceedances,shape_lower,shape_upper,fixed_shape) result(fit)
        real(dp), intent(in) :: exceedances(:)
        real(dp), intent(in), optional :: shape_lower
        real(dp), intent(in), optional :: shape_upper
        real(dp), intent(in), optional :: fixed_shape
        type(genpareto_fit_results) :: fit
        integer, parameter :: ngrid = 160
        real(dp), parameter :: zmin = -32.0_dp,zmax = 700.0_dp
        real(dp), allocatable :: x(:)
        real(dp) :: lo,hi,mx,nn,zl,zh,z,zprev,dprev,d,f,b,s,best,bestb,bests
        real(dp) :: l,r,mid,der,scale0,shape0,eps
        integer :: n,i,j
        logical :: edge,search_edge,locked
        n = size(exceedances)
        fit%nobs = n
        fit%cov = quiet_nan(0.0_dp)
        fit%bse = quiet_nan(0.0_dp)
        fit%loglike = quiet_nan(0.0_dp)
        fit%shape = quiet_nan(0.0_dp)
        fit%scale = quiet_nan(0.0_dp)
        fit%message = 'invalid input or shape bounds'
        if (n < 3 .or. .not. all(ieee_is_finite(exceedances))) return
        if (any(exceedances <= 0.0_dp)) return
        lo = -0.9_dp
        hi = 5.0_dp
        if (present(shape_lower)) lo = shape_lower
        if (present(shape_upper)) hi = shape_upper
        if (.not. all(ieee_is_finite([lo,hi])) .or. lo <= -1.0_dp .or. hi <= lo) return
        locked = present(fixed_shape)
        if (locked) then
            if (.not. ieee_is_finite(fixed_shape) .or. fixed_shape <= -1.0_dp) return
        end if
        mx = maxval(exceedances)
        x = exceedances/mx
        if (any(x <= 0.0_dp)) then
            fit%message = 'exceedance dynamic range exceeds normalized floating-point range'
            return
        end if
        if (maxval(x)-minval(x) <= 16.0_dp*epsilon(1.0_dp) .and. .not. locked) then
            fit%message = 'constant exceedances; free-shape fit not identified reliably'
            return
        end if
        nn = real(n,dp)
        eps = epsilon(1.0_dp)
        best = huge(1.0_dp)
        bestb = 0.0_dp
        bests = 0.0_dp
        edge = .false.
        search_edge = .false.
        if (locked) then
            call fixed_fit(fixed_shape)
        else
            call fixed_fit(lo)
            call fixed_fit(hi)
            zl = z_for_shape(lo)
            zh = z_for_shape(hi)
            if (zl < zh) then
                zprev = zl
                call profile(zprev,f,b,s,dprev)
                call consider(s,b,.false.,.true.)
                do i=1,ngrid
                    z = zl+(zh-zl)*real(i,dp)/real(ngrid,dp)
                    call profile(z,f,b,s,d)
                    if (dprev <= 0.0_dp .and. d >= 0.0_dp) then
                        l = zprev
                        r = z
                        do j=1,70
                            mid = l+0.5_dp*(r-l)
                            if (mid == l .or. mid == r) exit
                            call profile(mid,f,scale0,shape0,der)
                            if (der > 0.0_dp) then
                                r = mid
                            else
                                l = mid
                            end if
                        end do
                        call profile(l+0.5_dp*(r-l),f,scale0,shape0,der)
                        call consider(shape0,scale0,.false.,.false.)
                    end if
                    if (i == ngrid) call consider(s,b,.false.,.true.)
                    dprev = d
                    zprev = z
                end do
            end if
        end if
        if (best == huge(1.0_dp)) then
            fit%message = 'no feasible finite likelihood in search'
            return
        end if
        fit%shape = bests
        fit%scale = bestb*mx
        fit%loglike = -nn*(best+log(mx))
        if (.not. all(ieee_is_finite([fit%scale,fit%loglike])) .or. fit%scale <= 0.0_dp) then
            fit%message = 'fitted scale or likelihood outside floating-point range'
            return
        end if
        if (.not. locked) then
            if (abs(bests-lo) <= 1.0e-8_dp*max(1.0_dp,abs(lo)) .or. &
                abs(bests-hi) <= 1.0e-8_dp*max(1.0_dp,abs(hi))) then
                edge = .true.
                search_edge = .false.
            end if
        end if
        fit%at_boundary = edge
        fit%converged = .not. search_edge
        fit%status = 0
        fit%message = 'profile likelihood fit'
        if (locked) fit%message = 'fixed-shape likelihood fit'
        if (edge) fit%message = 'constrained shape boundary solution'
        if (search_edge) then
            fit%status = 2
            fit%message = 'profile search range exhausted'
        end if
        ! Expected information for iid exceedances, shape > -1/2.
        if (fit%converged .and. .not. edge .and. bests > -0.5_dp) then
            if (locked) then
                fit%cov = 0.0_dp
                fit%cov(2,2) = ((fit%scale/sqrt(nn))*sqrt(1.0_dp+2.0_dp*bests))**2
            else
                fit%cov(1,1) = ((1.0_dp+bests)/sqrt(nn))**2
                fit%cov(1,2) = -(fit%scale/nn)*(1.0_dp+bests)
                fit%cov(2,1) = fit%cov(1,2)
                fit%cov(2,2) = ((fit%scale/sqrt(nn))*sqrt(2.0_dp*(1.0_dp+bests)))**2
            end if
            fit%bse = sqrt([fit%cov(1,1),fit%cov(2,2)])
            fit%inference_valid = all(ieee_is_finite(fit%cov))
        end if
    contains
        subroutine profile(z0,val,beta,xi,deriv)
            real(dp), intent(in) :: z0
            real(dp), intent(out) :: val
            real(dp), intent(out) :: beta
            real(dp), intent(out) :: xi
            real(dp), intent(out) :: deriv
            real(dp) :: t,et,db,sl,w,xx,logterm,dxi
            integer :: k
            fit%evaluations = fit%evaluations+1
            t = expm1_safe(z0)
            et = exp(z0)
            beta = 0.0_dp
            db = 0.0_dp
            dxi = 0.0_dp
            sl = 0.0_dp
            if (abs(t) < 0.001_dp) then
                do k=1,n
                    xx = x(k)
                    w = t*xx
                    beta = beta+xx*(1.0_dp+w*(-0.5_dp+w*(1.0_dp/3.0_dp+w*(-0.25_dp+ &
                        w*(0.2_dp+w*(-1.0_dp/6.0_dp+w/7.0_dp))))))
                    db = db+xx*xx*(-0.5_dp+w*(2.0_dp/3.0_dp+w*(-0.75_dp+ &
                        w*(0.8_dp+w*(-5.0_dp/6.0_dp+w*6.0_dp/7.0_dp)))))
                    dxi = dxi+xx/(1.0_dp+w)
                end do
                beta = beta/nn
                db = db/nn
                dxi = dxi/nn
                xi = t*beta
            else
                do k=1,n
                    xx = x(k)
                    if (z0 < -0.5_dp) then
                        w = (1.0_dp-xx)+xx*et
                        logterm = log(w)
                    else
                        w = 1.0_dp+t*xx
                        logterm = log1p_safe(t*xx)
                    end if
                    sl = sl+logterm
                    dxi = dxi+xx/w
                end do
                xi = sl/nn
                beta = xi/t
                dxi = dxi/nn
                ! Avoid forming d(beta)/dt when beta and 1/t are both tiny.
                deriv = (et*dxi)*(1.0_dp+1.0_dp/xi)-et/t
            end if
            if (abs(t) < 0.001_dp) deriv = et*(db/beta+dxi)
            val = log(beta)+1.0_dp+xi
        end subroutine profile

        real(dp) function z_for_shape(target) result(zz)
            real(dp), intent(in) :: target
            real(dp) :: a0,a1,bb,ss,ff,dd
            integer :: k
            a0 = zmin
            a1 = zmax
            do k=1,65
                zz = a0+0.5_dp*(a1-a0)
                call profile(zz,ff,bb,ss,dd)
                if (ss > target) then
                    a1 = zz
                else
                    a0 = zz
                end if
            end do
            zz = a0+0.5_dp*(a1-a0)
        end function z_for_shape

        subroutine consider(xi,beta,boundary,limited)
            real(dp), intent(in) :: xi
            real(dp), intent(in) :: beta
            logical, intent(in) :: boundary
            logical, intent(in) :: limited
            real(dp) :: val
            fit%evaluations = fit%evaluations+1
            if (.not. all(ieee_is_finite([xi,beta])) .or. beta <= 0.0_dp) return
            if (.not. locked) then
                if (xi < lo-1.0e-10_dp .or. xi > hi+1.0e-10_dp) return
            end if
            if (xi < 0.0_dp .and. beta <= -xi) return
            val = -sum(genpareto_logpdf(x,xi,beta))/nn
            if (.not. ieee_is_finite(val)) return
            if (val < best) then
                best = val
                bestb = beta
                bests = xi
                edge = boundary
                search_edge = limited
            end if
        end subroutine consider

        subroutine fixed_fit(xi)
            real(dp), intent(in) :: xi
            real(dp) :: a0,a1,bb,ss,base,w
            integer :: k
            if (xi == 0.0_dp) then
                call consider(xi,sum(x)/nn,.not. locked,.false.)
                return
            end if
            base = max(0.0_dp,-xi)
            a0 = log(tiny(1.0_dp))
            if (base > 0.0_dp) a0 = log(max(tiny(1.0_dp),8.0_dp*eps*base))
            a1 = 0.0_dp
            ! Strictly decreasing scale score for xi > -1 and positive exceedances.
            ! Search the logarithm of the distance from the scale support boundary.
            do k=1,100
                w = a0+0.5_dp*(a1-a0)
                if (w == a0 .or. w == a1) exit
                bb = base+exp(w)
                fit%evaluations = fit%evaluations+1
                ss = (1.0_dp+xi)*sum(x/(bb+xi*x))/nn-1.0_dp
                if (ss > 0.0_dp) then
                    a0 = w
                else
                    a1 = w
                end if
            end do
            call consider(xi,base+exp(a0+0.5_dp*(a1-a0)),.not. locked,.false.)
        end subroutine fixed_fit
    end function genpareto_fit

    function pot_fit(data,threshold,shape_lower,shape_upper,fixed_shape) result(model)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: threshold
        real(dp), intent(in), optional :: shape_lower
        real(dp), intent(in), optional :: shape_upper
        real(dp), intent(in), optional :: fixed_shape
        type(pot_results) :: model
        real(dp), allocatable :: x(:)
        model%nobs = size(data)
        model%threshold = threshold
        if (.not. ieee_is_finite(threshold) .or. .not. all(ieee_is_finite(data)) .or. size(data) == 0) then
            model%fit%message = 'invalid sample or threshold'
            return
        end if
        x = pack(data,data > threshold)-threshold
        model%nexceed = size(x)
        model%exceedance_rate = real(size(x),dp)/real(size(data),dp)
        model%fit = genpareto_fit(x,shape_lower,shape_upper,fixed_shape)
    end function pot_fit

    pure elemental real(dp) function pot_sf(self,x) result(v)
        class(pot_results), intent(in) :: self
        real(dp), intent(in) :: x
        v = quiet_nan(0.0_dp)
        if (.not. self%fit%converged .or. ieee_is_nan(x) .or. x < self%threshold) return
        v = self%exceedance_rate*genpareto_sf(x,self%fit%shape,self%fit%scale,self%threshold)
    end function pot_sf

    pure elemental real(dp) function pot_isf(self,p) result(v)
        class(pot_results), intent(in) :: self
        real(dp), intent(in) :: p
        v = quiet_nan(0.0_dp)
        if (.not. self%fit%converged .or. .not. ieee_is_finite(p)) return
        if (p < 0.0_dp .or. p > self%exceedance_rate .or. self%exceedance_rate <= 0.0_dp) return
        if (p == 0.0_dp) then
            v = genpareto_isf(0.0_dp,self%fit%shape,self%fit%scale,self%threshold)
        else
            v = quantile_logtail(log(p/self%exceedance_rate),self%fit%shape,self%fit%scale,self%threshold)
        end if
    end function pot_isf

    pure elemental real(dp) function pot_var(self,p) result(v)
        class(pot_results), intent(in) :: self
        real(dp), intent(in) :: p
        v = quiet_nan(0.0_dp)
        if (.not. ieee_is_finite(p) .or. p < 0.0_dp .or. p > 1.0_dp) return
        if (p < 1.0_dp-self%exceedance_rate) return
        v = self%isf(min(1.0_dp-p,self%exceedance_rate))
    end function pot_var

    pure elemental real(dp) function pot_expected_shortfall(self,p) result(v)
        class(pot_results), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp) :: q,b,t
        v = quiet_nan(0.0_dp)
        if (.not. ieee_is_finite(p) .or. p < 0.0_dp .or. p >= 1.0_dp) return
        q = self%var(p)
        if (ieee_is_nan(q)) return
        if (self%fit%shape >= 1.0_dp) then
            v = posinf()
            return
        end if
        t = min(1.0_dp,(1.0_dp-p)/self%exceedance_rate)
        b = exp(log(self%fit%scale)-self%fit%shape*log(t))
        v = q+b/(1.0_dp-self%fit%shape)
    end function pot_expected_shortfall

    pure elemental real(dp) function pot_return_level(self,period) result(v)
        class(pot_results), intent(in) :: self
        real(dp), intent(in) :: period
        real(dp) :: ls
        v = quiet_nan(0.0_dp)
        if (.not. self%fit%converged .or. ieee_is_nan(period) .or. period <= 0.0_dp) return
        if (self%exceedance_rate <= 0.0_dp) return
        ls = -log(period)-log(self%exceedance_rate)
        if (ls > 8.0_dp*epsilon(1.0_dp)) return
        v = quantile_logtail(min(ls,0.0_dp),self%fit%shape,self%fit%scale,self%threshold)
    end function pot_return_level

    function pot_threshold_diagnostics(data,thresholds,shape_lower,shape_upper) result(diag)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: thresholds(:)
        real(dp), intent(in), optional :: shape_lower
        real(dp), intent(in), optional :: shape_upper
        type(pot_threshold_result), allocatable :: diag(:)
        real(dp), allocatable :: y(:)
        integer :: i
        allocate(diag(size(thresholds)))
        do i=1,size(thresholds)
            diag(i)%model = pot_fit(data,thresholds(i),shape_lower,shape_upper)
            diag(i)%empirical_mean_excess = quiet_nan(0.0_dp)
            diag(i)%modified_scale = quiet_nan(0.0_dp)
            if (diag(i)%model%nexceed > 0) then
                y = pack(data,data > thresholds(i))-thresholds(i)
                diag(i)%empirical_mean_excess = sum(y/real(size(y),dp))
            end if
            if (diag(i)%model%fit%converged) then
                diag(i)%modified_scale = diag(i)%model%fit%scale-diag(i)%model%fit%shape*thresholds(i)
            end if
        end do
    end function pot_threshold_diagnostics
end module statsmodels_genpareto
