! SPDX-License-Identifier: MIT
! Generalization of statsmodels.sandbox.distributions.try_max.MaxDist.
! The kth smallest of n iid continuous variates has CDF I_F(k,n-k+1).
module statsmodels_order_statistics
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : log1p_safe, expm1_safe, negative_infinity, positive_infinity, quiet_nan
    use scifort_log_gamma, only : log_beta
    use scifort_incomplete_beta, only : incomplete_beta_xy, beta_inverse_xy, log_beta_kernel
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: loghalf = -0.693147180559945309417232121458176568_dp
    public :: order_statistic_distribution, order_statistic_scalar_callback, order_statistic_logtails_callback
    public :: order_statistic_logtails, order_statistic_logdensity

    abstract interface
        function order_statistic_scalar_callback(x, params) result(value)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(in) :: params(:)
            real(dp) :: value
        end function
        subroutine order_statistic_logtails_callback(x, params, lc, ls)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(in) :: params(:)
            real(dp), intent(out) :: lc
            real(dp), intent(out) :: ls
        end subroutine
    end interface

    type :: order_statistic_distribution
        private
        integer :: n = 0, k = 0
        real(dp) :: lower = 0.0_dp, upper = 0.0_dp
        real(dp), allocatable :: params(:)
        procedure(order_statistic_scalar_callback), pointer, nopass :: base_pdf => null(), base_logpdf => null()
        procedure(order_statistic_scalar_callback), pointer, nopass :: base_cdf => null(), base_sf => null()
        procedure(order_statistic_scalar_callback), pointer, nopass :: base_ppf => null(), base_isf => null()
        procedure(order_statistic_logtails_callback), pointer, nopass :: base_logtails => null()
    contains
        procedure :: init
        procedure :: support
        procedure :: logtails => distribution_logtails
        procedure :: cdf
        procedure :: sf
        procedure :: logcdf
        procedure :: logsf
        procedure :: pdf
        procedure :: logpdf
        procedure :: ppf
        procedure :: isf
        procedure :: rvs
    end type
contains
    pure elemental function logcomplement(v) result(w)
        real(dp), intent(in) :: v
        real(dp) :: w
        if (v < loghalf) then
            w = log1p_safe(-exp(v))
        else
            w = log(-expm1_safe(v))
        end if
    end function

    pure subroutine reconcile(lc, ls, ok)
        real(dp), intent(inout) :: lc
        real(dp), intent(inout) :: ls
        logical, intent(out) :: ok
        ok = .false.
        if (ieee_is_nan(lc).or.ieee_is_nan(ls)) return
        if (lc > 0.0_dp.or.ls > 0.0_dp) return
        if (abs(exp(lc)+exp(ls)-1.0_dp) > 128.0_dp*epsilon(1.0_dp)) return
        if (lc <= ls) then
            ls = logcomplement(lc)
        else
            lc = logcomplement(ls)
        end if
        ok = .true.
    end subroutine

    pure function logprob(v) result(lv)
        real(dp), intent(in) :: v
        real(dp) :: lv
        lv = quiet_nan(v)
        if (ieee_is_nan(v)) return
        if (v < 0.0_dp.or.v > 1.0_dp) return
        if (v == 0.0_dp) then
            lv = negative_infinity(v)
        else
            lv = log(v)
        end if
    end function

    pure elemental subroutine order_statistic_logtails(logf, logs, n, k, lc, ls)
        real(dp), intent(in) :: logf, logs
        integer, intent(in) :: n, k
        real(dp), intent(out) :: lc, ls
        real(dp) :: a,b,lf,lg,x,y,p,q,small_limit
        logical :: ok
        lc = quiet_nan(0.0_dp)
        ls = lc
        if (n < 1.or.k < 1.or.k > n) return
        lf = logf
        lg = logs
        call reconcile(lf,lg,ok)
        if (.not.ok) return
        if (n == 1) then
            lc = lf
            ls = lg
            return
        end if
        a = real(k,dp)
        b = real(n-k,dp)+1.0_dp
        ! If F or S is very small, the leading term of the incomplete
        ! beta integral is accurate even if exp(logf) underflows.
        small_limit = log(epsilon(1.0_dp)/real(n,dp))
        if (lf < small_limit) then
            lc = a*lf-log(a)-log_beta(a,b)
            ls = logcomplement(lc)
        else if (lg < small_limit) then
            ls = b*lg-log(b)-log_beta(a,b)
            lc = logcomplement(ls)
        else if (k == n) then
            lc = a*lf
            ls = logcomplement(lc)
        else if (k == 1) then
            ls = b*lg
            lc = logcomplement(ls)
        else
            x = exp(lf)
            y = exp(lg)
            call incomplete_beta_xy(a,b,x,y,p,q,lc,ls)
        end if
    end subroutine

    ! The log density of the kth smallest variate, given the three base
    ! log probabilities. A zero weight never multiplies negative infinity.
    pure elemental function order_statistic_logdensity(logf, logs, logpdf, n, k) result(v)
        real(dp), intent(in) :: logf, logs, logpdf
        integer, intent(in) :: n, k
        real(dp) :: v,a,b,lf,lg,x,y
        logical :: ok
        v = quiet_nan(0.0_dp)
        if (n < 1.or.k < 1.or.k > n.or.ieee_is_nan(logpdf)) return
        lf = logf
        lg = logs
        call reconcile(lf,lg,ok)
        if (.not.ok) return
        a = real(k,dp)
        b = real(n-k,dp)+1.0_dp
        if (k > 1.and..not.ieee_is_finite(lf).or.k < n.and..not.ieee_is_finite(lg)) then
            ! At a support endpoint with an infinite base density the limit
            ! depends on the base law, and cannot be inferred from these inputs.
            if (logpdf == positive_infinity(0.0_dp)) return
            v = negative_infinity(0.0_dp)
            return
        end if
        if (.not.ieee_is_finite(logpdf)) then
            v = logpdf
            return
        end if
        x = exp(lf)
        y = exp(lg)
        if (min(x,y) >= tiny(1.0_dp).and.a >= 2.0_dp.and.b >= 2.0_dp) then
            ! Stable near the peak even for large n, avoiding cancellation
            ! between log beta and the two large weighted log probabilities.
            v = logpdf+log_beta_kernel(a,b,x,y)-lf-lg
        else
            v = logpdf-log_beta(a,b)
            if (k > 1) v = v+(a-1.0_dp)*lf
            if (k < n) v = v+(b-1.0_dp)*lg
        end if
    end function

    subroutine init(self,n,k,params,lower,upper,status,base_pdf,base_logpdf,base_cdf,base_sf,base_logtails,base_ppf,base_isf)
        class(order_statistic_distribution), intent(out) :: self
        integer, intent(in) :: n,k
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: lower,upper
        integer, intent(out) :: status
        procedure(order_statistic_scalar_callback), optional :: base_pdf,base_logpdf,base_cdf,base_sf,base_ppf,base_isf
        procedure(order_statistic_logtails_callback), optional :: base_logtails
        status = 1
        if (n < 1.or.k < 1.or.k > n) return
        if (.not.all(ieee_is_finite(params))) return
        if (ieee_is_nan(lower).or.ieee_is_nan(upper)) return
        if (lower >= upper) return
        if (.not.present(base_cdf).and..not.present(base_sf).and..not.present(base_logtails)) return
        if (.not.present(base_pdf).and..not.present(base_logpdf)) return
        self%n = n
        self%k = k
        self%params = params
        self%lower = lower
        self%upper = upper
        if (present(base_pdf)) self%base_pdf => base_pdf
        if (present(base_logpdf)) self%base_logpdf => base_logpdf
        if (present(base_cdf)) self%base_cdf => base_cdf
        if (present(base_sf)) self%base_sf => base_sf
        if (present(base_logtails)) self%base_logtails => base_logtails
        if (present(base_ppf)) self%base_ppf => base_ppf
        if (present(base_isf)) self%base_isf => base_isf
        status = 0
    end subroutine

    subroutine support(self,lower,upper)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(out) :: lower,upper
        lower = quiet_nan(0.0_dp)
        upper = lower
        if (self%n == 0) return
        lower = self%lower
        upper = self%upper
    end subroutine

    subroutine base_tails(self,x,lc,ls)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc,ls
        logical :: ok
        if (x <= self%lower) then
            lc = negative_infinity(0.0_dp)
            ls = 0.0_dp
        else if (x >= self%upper) then
            lc = 0.0_dp
            ls = negative_infinity(0.0_dp)
        else if (associated(self%base_logtails)) then
            call self%base_logtails(x,self%params,lc,ls)
        else if (associated(self%base_cdf)) then
            lc = logprob(self%base_cdf(x,self%params))
            if (associated(self%base_sf)) then
                ls = logprob(self%base_sf(x,self%params))
            else
                ls = logcomplement(lc)
            end if
        else
            ls = logprob(self%base_sf(x,self%params))
            lc = logcomplement(ls)
        end if
        call reconcile(lc,ls,ok)
        if (.not.ok) then
            lc = quiet_nan(x)
            ls = lc
        end if
    end subroutine

    subroutine distribution_logtails(self,x,lc,ls)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc,ls
        real(dp) :: lf,lg
        lc = quiet_nan(x)
        ls = lc
        if (self%n == 0.or.ieee_is_nan(x)) return
        call base_tails(self,x,lf,lg)
        call order_statistic_logtails(lf,lg,self%n,self%k,lc,ls)
    end subroutine

    function logcdf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,s
        call self%logtails(x,v,s)
    end function

    function logsf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,c
        call self%logtails(x,c,v)
    end function

    function cdf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logcdf(x))
    end function

    function sf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logsf(x))
    end function

    function logpdf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,lf,lg,lp,f
        v = quiet_nan(x)
        if (self%n == 0.or.ieee_is_nan(x)) return
        if (x < self%lower.or.x > self%upper.or..not.ieee_is_finite(x)) then
            v = negative_infinity(x)
            return
        end if
        call base_tails(self,x,lf,lg)
        if (associated(self%base_logpdf)) then
            lp = self%base_logpdf(x,self%params)
        else
            f = self%base_pdf(x,self%params)
            if (ieee_is_nan(f).or.f < 0.0_dp) return
            lp = log(f)
        end if
        v = order_statistic_logdensity(lf,lg,lp,self%n,self%k)
    end function

    function pdf(self,x) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logpdf(x))
    end function

    function ppf(self,p) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp) :: v
        v = quiet_nan(p)
        if (self%n == 0.or.ieee_is_nan(p)) return
        if (p < 0.0_dp.or.p > 1.0_dp) return
        v = quantile(self,p,1.0_dp-p)
    end function

    function isf(self,q) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: q
        real(dp) :: v
        v = quiet_nan(q)
        if (self%n == 0.or.ieee_is_nan(q)) return
        if (q < 0.0_dp.or.q > 1.0_dp) return
        v = quantile(self,1.0_dp-q,q)
    end function

    function quantile(self,p,q) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: p,q
        real(dp) :: v,f,s,lf,ls,a,b
        if (p == 0.0_dp) then
            v = self%lower
            return
        else if (q == 0.0_dp) then
            v = self%upper
            return
        end if
        a = real(self%k,dp)
        b = real(self%n-self%k,dp)+1.0_dp
        if (self%k == self%n) then
            lf = log(p)/a
            if (q < p) lf = log1p_safe(-q)/a
            f = exp(lf)
            s = -expm1_safe(lf)
        else if (self%k == 1) then
            ls = log(q)/b
            if (p < q) ls = log1p_safe(-p)/b
            s = exp(ls)
            f = -expm1_safe(ls)
        else
            call beta_inverse_xy(a,b,p,q,f,s)
        end if
        ! Prefer the inverse of the smaller base tail. The other coordinate
        ! may already have rounded to one. If neither accurate inverse is
        ! available, solve in observation space using the log tails.
        v = quiet_nan(0.0_dp)
        if (f <= s) then
            if (associated(self%base_ppf).and.f >= tiny(1.0_dp)) v = self%base_ppf(f,self%params)
        else
            if (associated(self%base_isf).and.s >= tiny(1.0_dp)) v = self%base_isf(s,self%params)
        end if
        if (ieee_is_finite(v)) then
            if (v >= self%lower.and.v <= self%upper) return
        end if
        v = bisect_quantile(self,p,q)
    end function

    subroutine compare_tail(self,x,target,upper,above,ok)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: x,target
        logical, intent(in) :: upper
        logical, intent(out) :: above,ok
        real(dp) :: lc,ls
        call self%logtails(x,lc,ls)
        ok = .not.ieee_is_nan(lc).and..not.ieee_is_nan(ls)
        above = .false.
        if (.not.ok) return
        if (upper) then
            above = ls <= target
        else
            above = lc >= target
        end if
    end subroutine

    function bisect_quantile(self,p,q) result(v)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(in) :: p,q
        real(dp) :: v,lo,hi,m,step,target,bound
        integer :: i
        logical :: upper,above,ok
        v = quiet_nan(0.0_dp)
        upper = q < p
        target = log(min(p,q))
        bound = huge(1.0_dp)
        lo = max(self%lower,-bound)
        hi = min(self%upper,bound)
        ! Start near the origin, then expand exponentially towards the
        ! appropriate endpoint. This avoids 1000 bisections for ordinary data.
        m = min(hi,max(lo,0.0_dp))
        call compare_tail(self,m,target,upper,above,ok)
        if (.not.ok) return
        step = max(1.0_dp,abs(m)*epsilon(1.0_dp))
        if (above) then
            hi = m
            do i = 1, 1100
                if (hi < -bound+step) then
                    m = lo
                else
                    m = max(lo,hi-step)
                end if
                call compare_tail(self,m,target,upper,above,ok)
                if (.not.ok) return
                if (.not.above) exit
                hi = m
                if (hi == lo) then
                    v = self%lower
                    return
                end if
                step = min(bound/2.0_dp,step)*2.0_dp
            end do
            lo = m
        else
            lo = m
            do i = 1, 1100
                if (lo > bound-step) then
                    m = hi
                else
                    m = min(hi,lo+step)
                end if
                call compare_tail(self,m,target,upper,above,ok)
                if (.not.ok) return
                if (above) exit
                lo = m
                if (lo == hi) then
                    v = self%upper
                    return
                end if
                step = min(bound/2.0_dp,step)*2.0_dp
            end do
            hi = m
        end if
        do i = 1, 2200
            if (lo < 0.0_dp.and.hi > 0.0_dp) then
                m = lo/2.0_dp+hi/2.0_dp
            else
                m = lo+(hi-lo)/2.0_dp
            end if
            if (m <= lo.or.m >= hi) exit
            call compare_tail(self,m,target,upper,above,ok)
            if (.not.ok) return
            if (above) then
                hi = m
            else
                lo = m
            end if
        end do
        v = hi
    end function

    subroutine rvs(self,x)
        class(order_statistic_distribution), intent(in) :: self
        real(dp), intent(out) :: x(:)
        real(dp) :: u
        integer :: i
        if (self%n == 0) then
            x = quiet_nan(0.0_dp)
            return
        end if
        do i = 1,size(x)
            do
                call random_number(u)
                if (u > 0.0_dp.and.u < 1.0_dp) exit
            end do
            x(i) = self%ppf(u)
        end do
    end subroutine
end module statsmodels_order_statistics
