! SPDX-License-Identifier: MIT
! Independent implementation of the Azzalini skew-normal and Azzalini-Capitanio
! skew-t distributions (statsmodels.sandbox.distributions.extras).
module statsmodels_skew_distributions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : log1p_safe, expm1_safe, quiet_nan, positive_infinity, &
        negative_infinity, valid_loc_scale
    use scifort_normal, only : normal_logcdf, normal_logpdf, normal_ppf
    use scifort_student_t, only : t_logcdf, t_logpdf, t_ppf
    use scifort_incomplete_beta, only : betainc
    use scifort_log_gamma, only : log_beta
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp), log2 = log(2.0_dp), loghalf = -log2
    real(dp), parameter :: normal_df = huge(1.0_dp)
    public :: skewnorm_pdf, skewnorm_logpdf, skewnorm_cdf, skewnorm_sf, skewnorm_logcdf, skewnorm_logsf
    public :: skewnorm_ppf, skewnorm_isf, skewnorm_stats, skewnorm_rvs
    public :: acskewt_pdf, acskewt_logpdf, acskewt_cdf, acskewt_sf, acskewt_logcdf, acskewt_logsf
    public :: acskewt_ppf, acskewt_isf, acskewt_stats, acskewt_rvs, skew_distribution_stats

    type :: skew_distribution_stats
        real(dp) :: mean, variance, skewness, excess_kurtosis
    end type skew_distribution_stats

contains

    pure subroutine location_scale(loc, scale, mu, sigma)
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp), intent(out) :: mu
        real(dp), intent(out) :: sigma
        mu = 0.0_dp
        sigma = 1.0_dp
        if (present(loc)) mu = loc
        if (present(scale)) sigma = scale
    end subroutine location_scale

    pure logical function valid(df, a, mu, sigma)
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: sigma
        valid = df > 0.0_dp .and. ieee_is_finite(a) .and. valid_loc_scale(mu, sigma)
    end function valid

    pure logical function is_normal(df)
        real(dp), intent(in) :: df
        is_normal = df == normal_df .or. .not. ieee_is_finite(df)
    end function is_normal

    pure real(dp) function log1m(l) result(v)
        real(dp), intent(in) :: l
        if (l >= 0.0_dp) then
            v = negative_infinity(l)
        else if (l < loghalf) then
            v = log1p_safe(-exp(l))
        else
            v = log(-expm1_safe(l))
        end if
    end function log1m

    pure real(dp) function logadd(l1, l2) result(v)
        real(dp), intent(in) :: l1
        real(dp), intent(in) :: l2
        v = max(l1, l2)
        if (ieee_is_finite(v)) v = v + log1p_safe(exp(min(l1,l2)-v))
    end function logadd

    pure real(dp) function std_logpdf(x, df, a) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp) :: z
        if (ieee_is_nan(x)) then
            v = x
        else if (.not. ieee_is_finite(x)) then
            v = negative_infinity(x)
        else if (is_normal(df)) then
            v = normal_logpdf(x)
            if (a /= 0.0_dp) v = v + log2 + normal_logcdf(a*x)
        else
            v = t_logpdf(x, df)
            if (a /= 0.0_dp) then
                z = a*(x/hypot(x,sqrt(df)))*sqrt(df+1.0_dp)
                v = v + log2 + t_logcdf(z, df+1.0_dp)
            end if
        end if
    end function std_logpdf

    pure real(dp) function logcosh(x) result(v)
        real(dp), intent(in) :: x
        if (abs(x) < 1.0_dp) then
            v = log1p_safe(2.0_dp*sinh(0.5_dp*x)**2)
        else
            v = abs(x) + log1p_safe(exp(-2.0_dp*abs(x))) - log2
        end if
    end function logcosh

    pure real(dp) function cosh_difference(v, u) result(d)
        ! log(cosh(v+u)/cosh(v)) for v,u >= 0, avoiding subtraction of close logs.
        real(dp), intent(in) :: v
        real(dp), intent(in) :: u
        if (u < 1.0_dp) then
            d = log1p_safe(2.0_dp*sinh(u/2.0_dp)**2+tanh(v)*sinh(u))
        else
            d = u + log1p_safe(exp(-2.0_dp*(v+u))) - log1p_safe(exp(-2.0_dp*v))
        end if
    end function cosh_difference

    pure real(dp) function at_zero(a) result(p)
        real(dp), intent(in) :: a
        if (a > 1.0_dp) then
            p = atan(1.0_dp/a)/pi
        else
            p = 0.5_dp-atan(a)/pi
        end if
    end function at_zero

    pure real(dp) function restricted_tail(r, df, a) result(l)
        ! F(-r; a), r >= 0, a >= 0. Integrate a positive, decreasing kernel
        ! in rescaled normal coordinates or t=sqrt(df)*sinh(v). The t change
        ! of variable makes the far-tail decay exponential even for df < 1.
        real(dp), intent(in) :: r
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp) :: h, baseh, v0, lc0, pref, b, left, right, area, part, whole, cutoff, decay
        integer :: k
        logical :: normal
        if (r == 0.0_dp) then
            l = log(at_zero(a))
            return
        end if
        normal = is_normal(df)
        if (a == 0.0_dp) then
            if (normal) then
                l = normal_logcdf(-r)
            else
                l = t_logcdf(-r,df)
            end if
            return
        end if
        if (normal) then
            b = hypot(1.0_dp,a)
            h = (1.0_dp/b)/(1.0_dp+b*r)
            lc0 = normal_logcdf(-a*r)
            pref = log2+normal_logpdf(r)+lc0
            v0 = 0.0_dp
            cutoff = 128.0_dp
        else
            if (r > huge(r)*min(1.0_dp,sqrt(df))) then
                v0 = log(r)-0.5_dp*log(df)+log2
            else
                v0 = asinh(r/sqrt(df))
            end if
            lc0 = t_logcdf(-a*sqrt(df+1.0_dp)*tanh(v0),df+1.0_dp)
            pref = log2-log_beta(df/2.0_dp,0.5_dp)-df*logcosh(v0)+lc0
            baseh = 1.0_dp/(min(sqrt(df),df)+df*tanh(v0))
            h = min(baseh,max(v0,(1.0_dp/a)/sqrt(df+1.0_dp)))
            cutoff = 60.0_dp+max(0.0_dp,log(baseh)-log(h))
        end if
        if (.not. ieee_is_finite(pref) .or. h <= 0.0_dp) then
            l = negative_infinity(r)
            return
        end if
        left = 0.0_dp
        right = 1.0_dp
        area = 0.0_dp
        do k = 1, 1024
            whole = gauss(left,right)
            part = refine(left,right,whole,0)
            area = area+part
            if (normal) then
                if (right >= cutoff) exit
            else
                decay = df*cosh_difference(v0,h*right)
                if (decay >= cutoff) exit
                if (area > 0.0_dp .and. part <= 1.0e-15_dp*area .and. decay > 40.0_dp) exit
            end if
            left = right
            right = 2.0_dp*right
        end do
        l = pref+log(h)+log(area)
    contains
        pure real(dp) function kernel(s) result(f)
            real(dp), intent(in) :: s
            real(dp) :: u, q, delta, lt, ar, au
            u = h*s
            if (normal) then
                ar = a*r
                au = a*u
                delta = -u*(r+0.5_dp*u)-au*(ar+0.5_dp*au)
                lt = log(erfc_scaled((ar+au)/sqrt(2.0_dp))/erfc_scaled(ar/sqrt(2.0_dp)))
                f = exp(min(0.0_dp,delta+lt))
                return
            else
                delta = -df*cosh_difference(v0,u)
                q = -a*sqrt(df+1.0_dp)*tanh(v0+u)
                lt = t_logcdf(q,df+1.0_dp)
            end if
            f = exp(min(0.0_dp,delta+lt-lc0))
        end function kernel

        pure real(dp) function gauss(lo,hi) result(f)
            real(dp), intent(in) :: lo
            real(dp), intent(in) :: hi
            real(dp), parameter :: nodes(4) = [0.183434642495649805_dp,0.525532409916328986_dp, &
                0.796666477413626740_dp,0.960289856497536232_dp]
            real(dp), parameter :: weights(4) = [0.362683783378361983_dp,0.313706645877887287_dp, &
                0.222381034453374471_dp,0.101228536290376259_dp]
            real(dp) :: mid, half
            integer :: i
            half = (hi-lo)/2.0_dp
            mid = lo+half
            f = 0.0_dp
            do i=1,4
                f = f+weights(i)*(kernel(mid-half*nodes(i))+kernel(mid+half*nodes(i)))
            end do
            f = half*f
        end function gauss

        recursive pure real(dp) function refine(lo,hi,old,depth) result(f)
            real(dp), intent(in) :: lo
            real(dp), intent(in) :: hi
            real(dp), intent(in) :: old
            integer, intent(in) :: depth
            real(dp) :: mid, fl, fr
            mid = lo+(hi-lo)/2.0_dp
            fl = gauss(lo,mid)
            fr = gauss(mid,hi)
            f = fl+fr
            if (depth >= 14) return
            if (abs(f-old) <= 2.0e-12_dp*abs(f)+1.0e-18_dp) return
            f = refine(lo,mid,fl,depth+1)+refine(mid,hi,fr,depth+1)
        end function refine
    end function restricted_tail

    pure subroutine std_logtails(x, df, a, lc, ls)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        real(dp) :: r, shape, l, s, small, base, central, q
        if (ieee_is_nan(x)) then
            lc = x
            ls = x
            return
        end if
        if (.not. ieee_is_finite(x)) then
            lc = 0.0_dp
            ls = negative_infinity(x)
            if (x < 0.0_dp) then
                lc = ls
                ls = 0.0_dp
            end if
            return
        end if
        if (x == 0.0_dp) then
            lc = log(at_zero(abs(a)))
            ls = log1m(lc)
            if (a < 0.0_dp) then
                l = lc
                lc = ls
                ls = l
            end if
            return
        end if
        if (a == 0.0_dp) then
            if (is_normal(df)) then
                lc = normal_logcdf(x)
                ls = normal_logcdf(-x)
            else
                lc = t_logcdf(x,df)
                ls = t_logcdf(-x,df)
            end if
            return
        end if
        r = abs(x)
        shape = a
        if (x > 0.0_dp) shape = -a
        small = restricted_tail(r,df,abs(shape))
        if (shape >= 0.0_dp) then
            l = small
            s = log1m(l)
        else
            ! f(x;a)+f(x;-a)=2 f_symmetric(x). Avoid cancellation in
            ! either tail by using the central symmetric probability near 0.
            if (is_normal(df)) then
                base = log2+normal_logcdf(-r)
            else
                base = log2+t_logcdf(-r,df)
            end if
            if (.not. ieee_is_finite(base)) then
                l = base
            else
                l = base+log1m(min(loghalf,small-base))
            end if
            if (l <= loghalf) then
                s = log1m(l)
            else
                if (is_normal(df)) then
                    central = erf(r/sqrt(2.0_dp))
                else if (r < 1.0e-6_dp*min(1.0_dp,sqrt(df))) then
                    central = 2.0_dp*exp(t_logpdf(0.0_dp,df))*r
                else
                    q = (r/hypot(r,sqrt(df)))**2
                    central = betainc(0.5_dp,df/2.0_dp,q)
                end if
                s = logadd(log(central),small)
                l = log1m(s)
            end if
        end if
        lc = l
        ls = s
        if (x > 0.0_dp) then
            lc = s
            ls = l
        end if
    end subroutine std_logtails

    pure real(dp) function logdensity(x, df, a, loc, scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: mu, sigma
        call location_scale(loc,scale,mu,sigma)
        v = quiet_nan(x)
        if (valid(df,a,mu,sigma)) v = std_logpdf((x-mu)/sigma,df,a)-log(sigma)
    end function logdensity

    pure real(dp) function logprob(x, df, a, loc, scale, upper) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        logical, intent(in) :: upper
        real(dp) :: mu, sigma, lc, ls
        call location_scale(loc,scale,mu,sigma)
        v = quiet_nan(x)
        if (.not. valid(df,a,mu,sigma)) return
        call std_logtails((x-mu)/sigma,df,a,lc,ls)
        v = lc
        if (upper) v = ls
    end function logprob

    pure real(dp) function quantile(p,df,a,loc,scale,upper) result(x)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        logical, intent(in) :: upper
        real(dp) :: mu, sigma, lo, hi, mid, lp, lc, ls, shape, signx, q
        integer :: k
        call location_scale(loc,scale,mu,sigma)
        x = quiet_nan(p)
        if (.not. valid(df,a,mu,sigma) .or. ieee_is_nan(p)) return
        if (p < 0.0_dp .or. p > 1.0_dp) return
        signx = 1.0_dp
        if (upper) signx = -1.0_dp
        if (p == 0.0_dp) then
            x = signx*negative_infinity(p)
            return
        else if (p == 1.0_dp) then
            x = signx*positive_infinity(p)
            return
        end if
        q = p
        if (q > 0.5_dp) then
            q = 1.0_dp-q
            signx = -signx
        end if
        shape = signx*a
        if (a == 0.0_dp) then
            if (is_normal(df)) then
                x = mu+sigma*signx*normal_ppf(q)
            else
                x = mu+sigma*signx*t_ppf(q,df)
            end if
            return
        end if
        lp = log(q)
        lo = 0.0_dp
        hi = 0.0_dp
        if (q < at_zero(shape)) then
            lo = -1.0_dp
            do k=1,1025
                call std_logtails(lo,df,shape,lc,ls)
                if (lc <= lp) exit
                hi = lo
                if (lo <= -huge(lo)/2.0_dp) then
                    lo = -huge(lo)
                    call std_logtails(lo,df,shape,lc,ls)
                    if (lc > lp) then
                        x = signx*negative_infinity(p)
                        return
                    end if
                    exit
                end if
                lo = 2.0_dp*lo
            end do
        else if (q > at_zero(shape)) then
            hi = 1.0_dp
            do k=1,1025
                call std_logtails(hi,df,shape,lc,ls)
                if (lc >= lp) exit
                lo = hi
                if (hi >= huge(hi)/2.0_dp) then
                    hi = huge(hi)
                    call std_logtails(hi,df,shape,lc,ls)
                    if (lc < lp) then
                        x = signx*positive_infinity(p)
                        return
                    end if
                    exit
                end if
                hi = 2.0_dp*hi
            end do
        else
            x = mu
            return
        end if
        do k=1,1100
            mid = lo/2.0_dp+hi/2.0_dp
            if (mid == lo .or. mid == hi) exit
            call std_logtails(mid,df,shape,lc,ls)
            if (lc < lp) then
                lo = mid
            else
                hi = mid
            end if
            if (hi-lo <= 4.0e-13_dp*max(abs(lo),abs(hi))) exit
        end do
        x = mu+sigma*signx*(lo/2.0_dp+hi/2.0_dp)
    end function quantile

    pure function distribution_stats(df,a,loc,scale) result(out)
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        type(skew_distribution_stats) :: out
        real(dp) :: mu,sigma,delta,m1,m2,m3,m4,var,fac,nan
        call location_scale(loc,scale,mu,sigma)
        nan = quiet_nan(a)
        out = skew_distribution_stats(nan,nan,nan,nan)
        if (.not. valid(df,a,mu,sigma)) return
        delta = a/hypot(1.0_dp,a)
        m1 = sqrt(2.0_dp/pi)*delta
        m2 = 1.0_dp
        m3 = m1*(3.0_dp-delta**2)
        m4 = 3.0_dp
        if (.not. is_normal(df)) then
            if (df <= 1.0_dp) return
            fac = exp(0.5_dp*log(df/2.0_dp)+log_beta((df-1.0_dp)/2.0_dp,0.5_dp)-0.5_dp*log(pi))
            m1 = m1*fac
            out%mean = mu+sigma*m1
            if (df <= 2.0_dp) then
                out%variance = positive_infinity(df)
                return
            end if
            m2 = 1.0_dp+2.0_dp/(df-2.0_dp)
            if (df > 3.0_dp) m3 = m3*fac*(1.0_dp+3.0_dp/(df-3.0_dp))
            if (df > 4.0_dp) m4 = 3.0_dp*m2*(1.0_dp+4.0_dp/(df-4.0_dp))
        end if
        var = m2-m1*m1
        out%mean = mu+sigma*m1
        out%variance = (sigma*sqrt(var))**2
        if (df > 3.0_dp) out%skewness = (m3-3.0_dp*m1*m2+2.0_dp*m1**3)/var**1.5_dp
        if (df > 4.0_dp) then
            out%excess_kurtosis = (m4-4.0_dp*m1*m3+6.0_dp*m1*m1*m2-3.0_dp*m1**4)/var**2-3.0_dp
        else
            out%excess_kurtosis = positive_infinity(df)
        end if
    end function distribution_stats

    real(dp) function gaussian_draw() result(x)
        real(dp) :: u(2)
        call random_number(u)
        x = sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))*cos(2.0_dp*pi*u(2))
    end function gaussian_draw

    recursive real(dp) function log_gamma_draw(shape) result(x)
        real(dp), intent(in) :: shape
        real(dp) :: d,c,z,v,u
        if (shape < 1.0_dp) then
            call random_number(u)
            x = log_gamma_draw(shape+1.0_dp)+log(max(u,tiny(u)))/shape
            return
        end if
        d = shape-1.0_dp/3.0_dp
        c = 1.0_dp/sqrt(9.0_dp*d)
        do
            z = gaussian_draw()
            v = 1.0_dp+c*z
            if (v <= 0.0_dp) cycle
            v = v**3
            call random_number(u)
            if (u < 1.0_dp-0.0331_dp*z**4) exit
            if (log(max(u,tiny(u))) < 0.5_dp*z*z+d*(1.0_dp-v+log(v))) exit
        end do
        x = log(d)+log(v)
    end function log_gamma_draw

    function random_draws(n,df,a,loc,scale) result(x)
        integer, intent(in) :: n
        real(dp), intent(in) :: df
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: x(max(0,n)),mu,sigma,h,delta,z,lg
        integer :: i
        call location_scale(loc,scale,mu,sigma)
        if (.not. valid(df,a,mu,sigma)) then
            x = quiet_nan(a)
            return
        end if
        h = hypot(1.0_dp,a)
        delta = a/h
        do i=1,n
            z = delta*abs(gaussian_draw())+gaussian_draw()/h
            if (.not. is_normal(df)) then
                lg = 0.5_dp*(log(df/2.0_dp)-log_gamma_draw(df/2.0_dp))
                if (z /= 0.0_dp) z = sign(exp(log(abs(z))+lg),z)
            end if
            x(i) = mu+sigma*z
        end do
    end function random_draws

    pure elemental function skewnorm_logpdf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logdensity(x,normal_df,alpha,loc,scale)
    end function skewnorm_logpdf

    pure elemental function skewnorm_pdf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logdensity(x,normal_df,alpha,loc,scale))
    end function skewnorm_pdf

    pure elemental function skewnorm_logcdf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logprob(x,normal_df,alpha,loc,scale,.false.)
    end function skewnorm_logcdf

    pure elemental function skewnorm_logsf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logprob(x,normal_df,alpha,loc,scale,.true.)
    end function skewnorm_logsf

    pure elemental function skewnorm_cdf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logprob(x,normal_df,alpha,loc,scale,.false.))
    end function skewnorm_cdf

    pure elemental function skewnorm_sf(x,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logprob(x,normal_df,alpha,loc,scale,.true.))
    end function skewnorm_sf

    pure elemental function skewnorm_ppf(p,alpha,loc,scale) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = quantile(p,normal_df,alpha,loc,scale,.false.)
    end function skewnorm_ppf

    pure elemental function skewnorm_isf(p,alpha,loc,scale) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = quantile(p,normal_df,alpha,loc,scale,.true.)
    end function skewnorm_isf

    pure elemental function skewnorm_stats(alpha,loc,scale) result(v)
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        type(skew_distribution_stats) :: v
        v = distribution_stats(normal_df,alpha,loc,scale)
    end function skewnorm_stats

    function skewnorm_rvs(n,alpha,loc,scale) result(v)
        integer, intent(in) :: n
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v(max(0,n))
        v = random_draws(n,normal_df,alpha,loc,scale)
    end function skewnorm_rvs

    pure elemental function acskewt_logpdf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logdensity(x,df,alpha,loc,scale)
    end function acskewt_logpdf

    pure elemental function acskewt_pdf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logdensity(x,df,alpha,loc,scale))
    end function acskewt_pdf

    pure elemental function acskewt_logcdf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logprob(x,df,alpha,loc,scale,.false.)
    end function acskewt_logcdf

    pure elemental function acskewt_logsf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = logprob(x,df,alpha,loc,scale,.true.)
    end function acskewt_logsf

    pure elemental function acskewt_cdf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logprob(x,df,alpha,loc,scale,.false.))
    end function acskewt_cdf

    pure elemental function acskewt_sf(x,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = exp(logprob(x,df,alpha,loc,scale,.true.))
    end function acskewt_sf

    pure elemental function acskewt_ppf(p,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = quantile(p,df,alpha,loc,scale,.false.)
    end function acskewt_ppf

    pure elemental function acskewt_isf(p,df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v
        v = quantile(p,df,alpha,loc,scale,.true.)
    end function acskewt_isf

    pure elemental function acskewt_stats(df,alpha,loc,scale) result(v)
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        type(skew_distribution_stats) :: v
        v = distribution_stats(df,alpha,loc,scale)
    end function acskewt_stats

    function acskewt_rvs(n,df,alpha,loc,scale) result(v)
        integer, intent(in) :: n
        real(dp), intent(in) :: df
        real(dp), intent(in) :: alpha
        real(dp), intent(in), optional :: loc
        real(dp), intent(in), optional :: scale
        real(dp) :: v(max(0,n))
        v = random_draws(n,df,alpha,loc,scale)
    end function acskewt_rvs
end module statsmodels_skew_distributions
