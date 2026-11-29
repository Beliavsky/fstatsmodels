! SPDX-License-Identifier: MIT
! Change-of-variables distributions: statsmodels.sandbox.distributions.extras
! Transf_gen and TransfTwo_gen, independently implemented.
module statsmodels_transformed_distribution
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_positive_inf, ieee_negative_inf, ieee_quiet_nan
    use scifort_math, only : log1p_safe, expm1_safe
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: tol = 128.0_dp*epsilon(1.0_dp)
    public :: transformed_distribution, transformed_scalar_callback, transformed_logtails_callback

    abstract interface
        function transformed_scalar_callback(x, params) result(value)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(in) :: params(:)
            real(dp) :: value
        end function
        subroutine transformed_logtails_callback(x, params, lc, ls)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(in) :: params(:)
            real(dp), intent(out) :: lc
            real(dp), intent(out) :: ls
        end subroutine
    end interface

    type :: transformed_distribution
        private
        integer :: kind = 0 ! 1 increasing, 2 decreasing, 3 U-shaped, 4 hump-shaped
        real(dp) :: xl = 0.0_dp, xr = 0.0_dp, xt = 0.0_dp
        real(dp) :: yl = 0.0_dp, yr = 0.0_dp, yt = 0.0_dp, a = 0.0_dp, b = 0.0_dp
        real(dp), allocatable :: params(:)
        procedure(transformed_scalar_callback), pointer, nopass :: forward => null(), inverse => null()
        procedure(transformed_scalar_callback), pointer, nopass :: derivative => null()
        procedure(transformed_scalar_callback), pointer, nopass :: inverse_right => null(), derivative_right => null()
        procedure(transformed_scalar_callback), pointer, nopass :: base_pdf => null(), base_cdf => null()
        procedure(transformed_scalar_callback), pointer, nopass :: base_sf => null(), base_ppf => null(), base_isf => null()
        procedure(transformed_logtails_callback), pointer, nopass :: base_logtails => null()
    contains
        procedure :: init_monotone
        procedure :: init_two_branch
        procedure :: support
        procedure :: transform
        procedure :: pdf
        procedure :: cdf
        procedure :: sf
        procedure :: logcdf
        procedure :: logsf
        procedure :: logtails => transformed_logtails
        procedure :: ppf
        procedure :: isf
    end type
contains
    function nan() result(x)
        real(dp) :: x
        x = ieee_value(0.0_dp, ieee_quiet_nan)
    end function

    function neginf() result(x)
        real(dp) :: x
        x = ieee_value(0.0_dp, ieee_negative_inf)
    end function

    subroutine initialize_base(self, params, lower, upper, forward, base_pdf, status, &
                               base_cdf, base_sf, base_logtails, base_ppf, base_isf)
        class(transformed_distribution), intent(out) :: self
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: lower
        real(dp), intent(in) :: upper
        procedure(transformed_scalar_callback) :: forward, base_pdf
        integer, intent(out) :: status
        procedure(transformed_scalar_callback), optional :: base_cdf, base_sf, base_ppf, base_isf
        procedure(transformed_logtails_callback), optional :: base_logtails
        status = 1
        if (.not.all(ieee_is_finite(params))) return
        if (ieee_is_nan(lower).or.ieee_is_nan(upper)) return
        if (lower >= upper) return
        if (.not.present(base_cdf).and..not.present(base_logtails)) return
        self%params = params
        self%xl = lower
        self%xr = upper
        self%forward => forward
        self%base_pdf => base_pdf
        if (present(base_cdf)) self%base_cdf => base_cdf
        if (present(base_sf)) self%base_sf => base_sf
        if (present(base_logtails)) self%base_logtails => base_logtails
        if (present(base_ppf)) self%base_ppf => base_ppf
        if (present(base_isf)) self%base_isf => base_isf
        self%yl = forward(lower, params)
        self%yr = forward(upper, params)
        if (ieee_is_nan(self%yl).or.ieee_is_nan(self%yr)) return
        status = 0
    end subroutine

    subroutine init_monotone(self, params, lower, upper, forward, inverse, derivative, base_pdf, status, &
                             decreasing, base_cdf, base_sf, base_logtails, base_ppf, base_isf)
        class(transformed_distribution), intent(out) :: self
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: lower
        real(dp), intent(in) :: upper
        procedure(transformed_scalar_callback) :: forward, inverse, derivative, base_pdf
        integer, intent(out) :: status
        logical, intent(in), optional :: decreasing
        procedure(transformed_scalar_callback), optional :: base_cdf, base_sf, base_ppf, base_isf
        procedure(transformed_logtails_callback), optional :: base_logtails
        logical :: decr
        call initialize_base(self, params, lower, upper, forward, base_pdf, status, &
                             base_cdf, base_sf, base_logtails, base_ppf, base_isf)
        if (status /= 0) return
        status = 1
        decr = .false.
        if (present(decreasing)) decr = decreasing
        if (decr) then
            if (self%yl <= self%yr) return
            self%kind = 2
        else
            if (self%yl >= self%yr) return
            self%kind = 1
        end if
        self%a = min(self%yl, self%yr)
        self%b = max(self%yl, self%yr)
        self%inverse => inverse
        self%derivative => derivative
        status = 0
    end subroutine

    subroutine init_two_branch(self, params, lower, upper, turning, forward, inverse_left, inverse_right, &
                               derivative_left, derivative_right, base_pdf, status, hump, base_cdf, base_sf, base_logtails)
        class(transformed_distribution), intent(out) :: self
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: lower
        real(dp), intent(in) :: upper
        real(dp), intent(in) :: turning
        procedure(transformed_scalar_callback) :: forward, inverse_left, inverse_right
        procedure(transformed_scalar_callback) :: derivative_left, derivative_right, base_pdf
        integer, intent(out) :: status
        logical, intent(in), optional :: hump
        procedure(transformed_scalar_callback), optional :: base_cdf, base_sf
        procedure(transformed_logtails_callback), optional :: base_logtails
        logical :: is_hump
        call initialize_base(self, params, lower, upper, forward, base_pdf, status, base_cdf, base_sf, base_logtails)
        if (status /= 0) return
        status = 1
        if (.not.ieee_is_finite(turning)) return
        if (turning <= lower.or.turning >= upper) return
        self%xt = turning
        self%yt = forward(turning, params)
        if (.not.ieee_is_finite(self%yt)) return
        is_hump = .false.
        if (present(hump)) is_hump = hump
        if (is_hump) then
            if (self%yt <= max(self%yl,self%yr)) return
            self%kind = 4
            self%a = min(self%yl,self%yr)
            self%b = self%yt
        else
            if (self%yt >= min(self%yl,self%yr)) return
            self%kind = 3
            self%a = self%yt
            self%b = max(self%yl,self%yr)
        end if
        self%inverse => inverse_left
        self%inverse_right => inverse_right
        self%derivative => derivative_left
        self%derivative_right => derivative_right
        status = 0
    end subroutine

    subroutine support(self, lower, upper)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(out) :: lower
        real(dp), intent(out) :: upper
        lower = nan()
        upper = nan()
        if (self%kind == 0) return
        lower = self%a
        upper = self%b
    end subroutine

    function transform(self, x) result(y)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: y
        y = nan()
        if (self%kind == 0.or.ieee_is_nan(x)) return
        if (x < self%xl.or.x > self%xr) return
        y = self%forward(x, self%params)
    end function

    function logprob(p) result(v)
        real(dp), intent(in) :: p
        real(dp) :: v
        v = nan()
        if (.not.ieee_is_finite(p)) return
        if (p < 0.0_dp.or.p > 1.0_dp) return
        if (p == 0.0_dp) then
            v = neginf()
        else
            v = log(p)
        end if
    end function

    function logcomplement(l) result(v)
        real(dp), intent(in) :: l
        real(dp) :: v
        if (ieee_is_nan(l).or.l > 0.0_dp) then
            v = nan()
        else if (l == 0.0_dp) then
            v = neginf()
        else if (l < log(0.5_dp)) then
            v = log1p_safe(-exp(l))
        else
            v = log(-expm1_safe(l))
        end if
    end function

    function logadd(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp) :: v, m
        m = max(a,b)
        if (m == neginf()) then
            v = m
        else
            v = m + log1p_safe(exp(min(a,b)-m))
        end if
    end function

    function logdiff(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp) :: v
        v = nan()
        if (a < b) return
        if (a == b) then
            v = neginf()
        else
            v = a + logcomplement(b-a)
        end if
    end function

    subroutine reconcile(lc,ls,ok)
        real(dp), intent(inout) :: lc
        real(dp), intent(inout) :: ls
        logical, intent(out) :: ok
        ok = .false.
        if (ieee_is_nan(lc).or.ieee_is_nan(ls)) return
        if (lc > tol.or.ls > tol) return
        if (abs(exp(lc)+exp(ls)-1.0_dp) > tol) return
        lc = min(lc,0.0_dp)
        ls = min(ls,0.0_dp)
        if (lc < ls) then
            ls = logcomplement(lc)
        else
            lc = logcomplement(ls)
        end if
        ok = .true.
    end subroutine

    subroutine base_tails(self, x, lc, ls, ok)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        logical, intent(out) :: ok
        real(dp) :: p
        ok = .false.
        lc = nan()
        ls = nan()
        if (ieee_is_nan(x)) return
        if (x <= self%xl) then
            lc = neginf()
            ls = 0.0_dp
        else if (x >= self%xr) then
            lc = 0.0_dp
            ls = neginf()
        else if (associated(self%base_logtails)) then
            call self%base_logtails(x,self%params,lc,ls)
        else
            p = self%base_cdf(x,self%params)
            lc = logprob(p)
            if (associated(self%base_sf)) then
                ls = logprob(self%base_sf(x,self%params))
            else if (.not.ieee_is_nan(lc)) then
                ls = logcomplement(lc)
            end if
        end if
        call reconcile(lc,ls,ok)
    end subroutine

    ! Clamp inverse roots to their respective supports. An inactive branch
    ! uses its base endpoint, without evaluating an out-of-domain inverse.
    function branch_root(self,y,right) result(x)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        logical, intent(in) :: right
        real(dp) :: x, edge, endpoint, l, r, v
        if (right) then
            edge = self%yr
            endpoint = self%xr
            l = self%xt
            r = self%xr
        else
            edge = self%yl
            endpoint = self%xl
            l = self%xl
            r = self%xt
        end if
        if (y == self%yt) then
            x = self%xt
        else if ((self%kind == 3.and.y >= edge).or.(self%kind == 4.and.y <= edge)) then
            x = endpoint
        else
            if (right) then
                v = self%inverse_right(y,self%params)
            else
                v = self%inverse(y,self%params)
            end if
            x = checked_root(v,l,r)
        end if
    end function

    function checked_root(v,l,r) result(x)
        real(dp), intent(in) :: v
        real(dp), intent(in) :: l
        real(dp), intent(in) :: r
        real(dp) :: x
        x = nan()
        if (ieee_is_nan(v)) return
        if (v < l) then
            if (.not.ieee_is_finite(v)) return
            if (abs(v-l) > tol*max(abs(v),abs(l),tiny(1.0_dp))) return
        else if (v > r) then
            if (.not.ieee_is_finite(v)) return
            if (abs(v-r) > tol*max(abs(v),abs(r),tiny(1.0_dp))) return
        end if
        x = min(r,max(l,v))
    end function

    subroutine transformed_logtails(self,y,lc,ls)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        real(dp) :: x1,x2,l1,l2,s1,s2,inside,outside
        logical :: ok
        lc = nan()
        ls = nan()
        if (self%kind == 0.or.ieee_is_nan(y)) return
        if (y <= self%a) then
            lc = neginf()
            ls = 0.0_dp
        else if (y >= self%b) then
            lc = 0.0_dp
            ls = neginf()
        else if (self%kind <= 2) then
            x1 = checked_root(self%inverse(y,self%params),self%xl,self%xr)
            call base_tails(self,x1,l1,s1,ok)
            if (.not.ok) return
            if (self%kind == 1) then
                lc = l1
                ls = s1
            else
                lc = s1
                ls = l1
            end if
        else
            x1 = branch_root(self,y,.false.)
            x2 = branch_root(self,y,.true.)
            call base_tails(self,x1,l1,s1,ok)
            if (.not.ok) return
            call base_tails(self,x2,l2,s2,ok)
            if (.not.ok) return
            if (l1 > l2.or.s1 < s2) return
            ! Choose the subtraction with smaller leading probability.
            if (l2 <= s1) then
                inside = logdiff(l2,l1)
            else
                inside = logdiff(s1,s2)
            end if
            outside = logadd(l1,s2)
            if (self%kind == 3) then
                lc = inside
                ls = outside
            else
                lc = outside
                ls = inside
            end if
            call reconcile(lc,ls,ok)
            if (.not.ok) then
                lc = nan()
                ls = nan()
            end if
        end if
    end subroutine

    function logcdf(self,y) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp) :: v,s
        call self%logtails(y,v,s)
    end function

    function logsf(self,y) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp) :: v,c
        call self%logtails(y,c,v)
    end function

    function cdf(self,y) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp) :: v
        v = exp(self%logcdf(y))
    end function

    function sf(self,y) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp) :: v
        v = exp(self%logsf(y))
    end function

    function density_term(self,x,jac) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: jac
        real(dp) :: v,f
        v = nan()
        if (ieee_is_nan(x).or.ieee_is_nan(jac)) return
        if (.not.ieee_is_finite(x)) then
            v = 0.0_dp
            return
        end if
        f = self%base_pdf(x,self%params)
        if (ieee_is_nan(f).or.f < 0.0_dp) return
        ! An indeterminate 0*infinity requires a problem-specific limit.
        if ((f == 0.0_dp.and..not.ieee_is_finite(jac)).or. &
            (jac == 0.0_dp.and..not.ieee_is_finite(f))) return
        v = f*abs(jac)
    end function

    function pdf(self,y) result(v)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp) :: v,x,j
        v = nan()
        if (self%kind == 0.or.ieee_is_nan(y)) return
        v = 0.0_dp
        if (y < self%a.or.y > self%b.or..not.ieee_is_finite(y)) return
        if (self%kind <= 2) then
            if (y == self%yl) then
                x = self%xl
            else if (y == self%yr) then
                x = self%xr
            else
                x = checked_root(self%inverse(y,self%params),self%xl,self%xr)
            end if
            if (.not.ieee_is_finite(x).and..not.ieee_is_nan(x)) return
            j = self%derivative(y,self%params)
            v = density_term(self,x,j)
        else
            if (y >= min(self%yt,self%yl).and.y <= max(self%yt,self%yl)) then
                x = branch_root(self,y,.false.)
                if (ieee_is_finite(x).or.ieee_is_nan(x)) then
                    j = self%derivative(y,self%params)
                    v = density_term(self,x,j)
                end if
            end if
            if (y >= min(self%yt,self%yr).and.y <= max(self%yt,self%yr)) then
                x = branch_root(self,y,.true.)
                if (ieee_is_finite(x).or.ieee_is_nan(x)) then
                    j = self%derivative_right(y,self%params)
                    v = v + density_term(self,x,j)
                end if
            end if
        end if
    end function

    ! Is x at or above the quantile? Always compare the smaller target tail.
    subroutine crosses(self,x,target,upper_tail,above,ok)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: target
        logical, intent(in) :: upper_tail
        logical, intent(out) :: above
        logical, intent(out) :: ok
        real(dp) :: lc,ls
        call self%logtails(x,lc,ls)
        ok = .not.ieee_is_nan(lc).and..not.ieee_is_nan(ls)
        above = .false.
        if (.not.ok) return
        if (upper_tail) then
            above = ls <= target
        else
            above = lc >= target
        end if
    end subroutine

    function quantile(self,p,survival,status) result(y)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        logical, intent(in) :: survival
        integer, intent(out) :: status
        real(dp) :: y,l,r,m,target,x,q,lim
        logical :: upper_tail,base_upper,above,ok,direct
        integer :: i
        y = nan()
        status = 1
        if (self%kind == 0.or..not.ieee_is_finite(p)) return
        if (p < 0.0_dp.or.p > 1.0_dp) return
        status = 0
        if (p == 0.0_dp.or.p == 1.0_dp) then
            if ((p == 0.0_dp).neqv.survival) then
                y = self%a
            else
                y = self%b
            end if
            return
        end if
        upper_tail = survival
        q = p
        if (p > 0.5_dp) then
            upper_tail = .not.upper_tail
            q = 1.0_dp-p
        end if
        if (self%kind <= 2) then
            base_upper = upper_tail.neqv.(self%kind == 2)
            direct = .false.
            if (base_upper.and.associated(self%base_isf)) then
                x = self%base_isf(q,self%params)
                direct = .true.
            else if (.not.base_upper.and.associated(self%base_ppf)) then
                x = self%base_ppf(q,self%params)
                direct = .true.
            end if
            if (direct) then
                x = checked_root(x,self%xl,self%xr)
                if (.not.ieee_is_nan(x)) then
                    y = checked_root(self%forward(x,self%params),self%a,self%b)
                    if (.not.ieee_is_nan(y)) then
                        if (.not.ieee_is_finite(y)) status = 2
                        return
                    end if
                end if
            end if
        end if
        status = 2
        target = log(q)
        lim = huge(1.0_dp)
        l = self%a
        r = self%b
        if (.not.ieee_is_finite(l)) l = -1.0_dp
        if (.not.ieee_is_finite(r)) r = 1.0_dp
        if (l >= r) then
            if (.not.ieee_is_finite(self%a)) then
                l = -max(1.0_dp,abs(r))
                ! If the finite endpoint is already extremely negative, use the largest finite bracket.
                if (l == r) l = 2.0_dp*max(l,-0.5_dp*lim)
            else
                r = max(1.0_dp,abs(l))
                if (r == l) r = 2.0_dp*min(r,0.5_dp*lim)
            end if
        end if
        do i=1,1100
            call crosses(self,l,target,upper_tail,above,ok)
            if (.not.ok) return
            if (.not.above) exit
            if (l == self%a) exit
            if (l <= -lim) then
                y = self%a
                return
            end if
            l = max(-lim,2.0_dp*max(l,-0.5_dp*lim))
        end do
        do i=1,1100
            call crosses(self,r,target,upper_tail,above,ok)
            if (.not.ok) return
            if (above) exit
            if (r >= lim) then
                y = self%b
                return
            end if
            r = min(lim,2.0_dp*min(r,0.5_dp*lim))
        end do
        do i=1,2200
            ! This midpoint avoids overflow, even across opposite signs.
            if (l >= 0.0_dp.or.r <= 0.0_dp) then
                m = l + 0.5_dp*(r-l)
            else
                m = 0.5_dp*l + 0.5_dp*r
            end if
            if (m <= l.or.m >= r) exit
            call crosses(self,m,target,upper_tail,above,ok)
            if (.not.ok) return
            if (above) then
                r = m
            else
                l = m
            end if
        end do
        y = r
        status = 0
    end function

    function ppf(self,p,status) result(y)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        integer, intent(out), optional :: status
        real(dp) :: y
        integer :: info
        y = quantile(self,p,.false.,info)
        if (present(status)) status = info
    end function

    function isf(self,p,status) result(y)
        class(transformed_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        integer, intent(out), optional :: status
        real(dp) :: y
        integer :: info
        y = quantile(self,p,.true.,info)
        if (present(status)) status = info
    end function
end module statsmodels_transformed_distribution
