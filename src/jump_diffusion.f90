! SPDX-License-Identifier: MIT
! Compound Poisson processes and Merton normal-jump diffusions.
! Motivated by statsmodels.sandbox.tsa.diffusion.CompoundPoisson.
module statsmodels_jump_diffusion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, negative_infinity, log1p_safe, expm1_safe
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp), max_rate_dt = 10000.0_dp
    real(dp), parameter :: log_rtol = log(2.0e-14_dp)
    integer, parameter :: max_terms = 100000
    public :: compound_poisson_simulate, compound_poisson_cumulants, compound_poisson_cf
    public :: compound_jump_callback, compound_jump_cf_callback, poisson_random
    public :: merton_jump_model, merton_jump_fit, merton_jump_results

    abstract interface
        function compound_jump_callback() result(jump)
            import dp
            real(dp) :: jump
        end function compound_jump_callback
        function compound_jump_cf_callback(u) result(v)
            import dp
            real(dp), intent(in) :: u
            complex(dp) :: v
        end function compound_jump_cf_callback
    end interface

    ! X is log price: dX = drift dt + sigma dW + J dN.
    type :: merton_jump_model
        real(dp) :: drift = 0.0_dp, sigma = 1.0_dp, rate = 0.0_dp
        real(dp) :: jump_mean = 0.0_dp, jump_sd = 1.0_dp
    contains
        procedure :: valid => merton_valid
        procedure :: logpdf => merton_logpdf
        procedure :: pdf => merton_pdf
        procedure :: logcdf => merton_logcdf
        procedure :: logsf => merton_logsf
        procedure :: cdf => merton_cdf
        procedure :: sf => merton_sf
        procedure :: cumulants => merton_cumulants
        procedure :: moments => merton_moments
        procedure :: price_moments => merton_price_moments
        procedure :: cf => merton_cf
        procedure :: simulate => merton_simulate
        procedure :: loglike => merton_loglike
    end type merton_jump_model

    type :: merton_jump_results
        type(merton_jump_model) :: model
        real(dp) :: loglike = 0.0_dp
        integer :: status = 1, iterations = 0, evaluations = 0, ntrans = 0
        logical :: converged = .false., at_boundary = .false.
        character(:), allocatable :: message
    end type merton_jump_results
contains
    pure logical function valid_rate(rate,dt) result(ok)
        real(dp), intent(in) :: rate
        real(dp), intent(in) :: dt
        ok = ieee_is_finite(rate) .and. ieee_is_finite(dt) .and. rate >= 0.0_dp .and. dt >= 0.0_dp
    end function valid_rate

    ! Cumulant of order k is lambda*dt*E(J**k).
    pure function compound_poisson_cumulants(rate,dt,jump_raw_moments) result(c)
        real(dp), intent(in) :: rate
        real(dp), intent(in) :: dt
        real(dp), intent(in) :: jump_raw_moments(:)
        real(dp) :: c(size(jump_raw_moments))
        c = quiet_nan(0.0_dp)
        if (.not. valid_rate(rate,dt)) return
        if (rate == 0.0_dp .or. dt == 0.0_dp) then
            c = 0.0_dp
        else
            c = rate*dt*jump_raw_moments
        end if
    end function compound_poisson_cumulants

    function compound_poisson_cf(u,rate,dt,jump_cf) result(v)
        real(dp), intent(in) :: u
        real(dp), intent(in) :: rate
        real(dp), intent(in) :: dt
        procedure(compound_jump_cf_callback) :: jump_cf
        complex(dp) :: v
        v = cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),dp)
        if (.not. valid_rate(rate,dt) .or. .not. ieee_is_finite(u)) return
        if (u == 0.0_dp .or. dt == 0.0_dp .or. rate == 0.0_dp) then
            v = cmplx(1.0_dp,0.0_dp,dp)
        else
            v = exp(rate*dt*(jump_cf(u)-1.0_dp))
        end if
    end function compound_poisson_cf

    ! Exact Poisson draw: product inversion for small means; transformed
    ! rejection (Hoermann PTRS) for large means. No normal approximation.
    integer function poisson_random(lambda) result(k)
        real(dp), intent(in) :: lambda
        real(dp) :: a,b,ia,vr,u,v,us,p,limit
        k = -1
        if (.not. ieee_is_finite(lambda) .or. lambda < 0.0_dp .or. lambda > max_rate_dt) return
        if (lambda == 0.0_dp) then
            k = 0
        else if (lambda < 30.0_dp) then
            p = 1.0_dp
            limit = exp(-lambda)
            do
                call random_number(u)
                p = p*u
                k = k+1
                if (p <= limit) exit
            end do
        else
            b = 0.931_dp+2.53_dp*sqrt(lambda)
            a = -0.059_dp+0.02483_dp*b
            ia = 1.1239_dp+1.1328_dp/(b-3.4_dp)
            vr = 0.9277_dp-3.6224_dp/(b-2.0_dp)
            do
                call random_number(u)
                call random_number(v)
                u = u-0.5_dp
                us = 0.5_dp-abs(u)
                if (us <= 0.0_dp) cycle
                ! Avoid integer overflow for an extremely small uniform draw.
                p = (2.0_dp*a/us+b)*u+lambda+0.43_dp
                if (p < 0.0_dp .or. p >= real(huge(k),dp)) cycle
                k = floor(p)
                if (us >= 0.07_dp .and. v <= vr) exit
                if (us < 0.013_dp .and. v > us) cycle
                if (log(max(v,tiny(v))*ia/(a/(us*us)+b)) <= &
                    -lambda+real(k,dp)*log(lambda)-log_gamma(real(k,dp)+1.0_dp)) exit
            end do
        end if
    end function poisson_random

    real(dp) function standard_normal() result(z)
        real(dp) :: u,v
        call random_number(u)
        call random_number(v)
        z = sqrt(-2.0_dp*log(max(u,tiny(u))))*cos(2.0_dp*pi*v)
    end function standard_normal

    pure logical function valid_grid(t,npaths,rate,x0) result(ok)
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), intent(in) :: rate
        real(dp), intent(in) :: x0
        ok = .false.
        if (size(t) < 1 .or. npaths < 1 .or. .not. ieee_is_finite(x0)) return
        if (.not. valid_rate(rate,0.0_dp) .or. .not. all(ieee_is_finite(t))) return
        if (any(t(2:) <= t(:size(t)-1))) return
        if (any(.not. ieee_is_finite(t(2:)-t(:size(t)-1)))) return
        if (any(rate*(t(2:)-t(:size(t)-1)) > max_rate_dt)) return
        ok = .true.
    end function valid_grid

    function compound_poisson_simulate(rate,t,npaths,jump,x0,counts) result(paths)
        real(dp), intent(in) :: rate
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        procedure(compound_jump_callback) :: jump
        real(dp), intent(in), optional :: x0
        integer, allocatable, intent(out), optional :: counts(:,:)
        real(dp), allocatable :: paths(:,:)
        real(dp) :: initial,s
        integer :: i,j,k,n
        initial = 0.0_dp
        if (present(x0)) initial = x0
        if (.not. valid_grid(t,npaths,rate,initial)) then
            allocate(paths(0,0))
            if (present(counts)) allocate(counts(0,0))
            return
        end if
        allocate(paths(size(t),npaths))
        if (present(counts)) allocate(counts(size(t)-1,npaths))
        paths(1,:) = initial
        do j=1,npaths
            do i=2,size(t)
                n = poisson_random(rate*(t(i)-t(i-1)))
                s = paths(i-1,j)
                do k=1,n
                    s = s+jump()
                end do
                paths(i,j) = s
                if (present(counts)) counts(i-1,j) = n
            end do
        end do
    end function compound_poisson_simulate

    pure logical function merton_valid(self) result(ok)
        class(merton_jump_model), intent(in) :: self
        ok = all(ieee_is_finite([self%drift,self%sigma,self%rate,self%jump_mean,self%jump_sd])) .and. &
            self%sigma > 0.0_dp .and. self%rate >= 0.0_dp .and. self%jump_sd >= 0.0_dp
    end function merton_valid

    pure elemental real(dp) function logadd(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        if (a == negative_infinity(a)) then
            v = b
        else if (b == negative_infinity(b)) then
            v = a
        else
            v = max(a,b)+log1p_safe(exp(-abs(a-b)))
        end if
    end function logadd

    ! Log-sum of Poisson-weighted normal components. After the Poisson
    ! mode, the remaining mass is bounded by a geometric series; the
    ! density is bounded by the no-jump normal's peak. Stop only when
    ! this bound is small RELATIVE to the accumulated density or tail.
    pure real(dp) function mixture(self,r,dt,mode) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        integer, intent(in) :: mode
        real(dp) :: lam,base,sd0,sd,m,lw,lt,upper,bound,ratio,acc,ll,correction,increment,next_lw
        integer :: n
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp .or. ieee_is_nan(r)) return
        if (dt == 0.0_dp) then
            if (mode == 0) return
            v = negative_infinity(0.0_dp)
            if ((mode == 1 .and. r >= 0.0_dp) .or. (mode == 2 .and. r < 0.0_dp)) v = 0.0_dp
            return
        end if
        lam = self%rate*dt
        if (lam > max_rate_dt) return
        base = self%drift*dt
        sd0 = self%sigma*sqrt(dt)
        if (.not. ieee_is_finite(base) .or. .not. ieee_is_finite(sd0) .or. sd0 <= 0.0_dp) return
        if (.not. ieee_is_finite(r)) then
            v = negative_infinity(0.0_dp)
            if ((mode == 1 .and. r > 0.0_dp) .or. (mode == 2 .and. r < 0.0_dp)) v = 0.0_dp
            return
        end if
        if (lam == 0.0_dp .or. (self%jump_mean == 0.0_dp .and. self%jump_sd == 0.0_dp)) then
            select case(mode)
            case(0)
                v = normal_logpdf(r,base,sd0)
            case(1)
                v = normal_logcdf(r,base,sd0)
            case(2)
                v = normal_logsf(r,base,sd0)
            end select
            return
        end if
        ll = log(lam)
        lw = -lam
        correction = 0.0_dp
        upper = 0.0_dp
        if (mode == 0) upper = -log(sd0)-0.5_dp*log(2.0_dp*pi)
        acc = negative_infinity(0.0_dp)
        do n=0,max_terms-1
            sd = sd0
            if (n > 0) sd = hypot(sd0,sqrt(real(n,dp))*self%jump_sd)
            m = base+real(n,dp)*self%jump_mean
            select case(mode)
            case(0)
                lt = normal_logpdf(r,m,sd)
            case(1)
                lt = normal_logcdf(r,m,sd)
            case(2)
                lt = normal_logsf(r,m,sd)
            end select
            if (ieee_is_nan(lt)) return
            acc = logadd(acc,lw+lt)
            ! Compensated log-weight recursion limits accumulated rounding
            ! error for large expected jump counts.
            increment = (ll-log(real(n+1,dp)))-correction
            next_lw = lw+increment
            correction = (next_lw-lw)-increment
            lw = next_lw
            ratio = lam/real(n+2,dp)
            if (ratio < 1.0_dp .and. ieee_is_finite(acc)) then
                bound = lw-log1p_safe(-ratio)+upper
                if (bound-acc < log_rtol) then
                    v = acc
                    if (mode /= 0) v = min(0.0_dp,v)
                    return
                end if
            end if
        end do
    end function mixture

    pure elemental real(dp) function merton_logpdf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,0)
    end function merton_logpdf

    pure elemental real(dp) function merton_pdf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logpdf(r,dt))
    end function merton_pdf

    pure elemental real(dp) function merton_logcdf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,1)
        if (v > -log(2.0_dp)) v = log1p_safe(-exp(mixture(self,r,dt,2)))
    end function merton_logcdf

    pure elemental real(dp) function merton_logsf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,2)
        if (v > -log(2.0_dp)) v = log1p_safe(-exp(mixture(self,r,dt,1)))
    end function merton_logsf

    pure elemental real(dp) function merton_cdf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logcdf(r,dt))
    end function merton_cdf

    pure elemental real(dp) function merton_sf(self,r,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logsf(r,dt))
    end function merton_sf

    pure function merton_cumulants(self,dt) result(c)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp) :: c(4),m,s,l
        c = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. valid_rate(self%rate,dt)) return
        if (dt == 0.0_dp) then
            c = 0.0_dp
            return
        end if
        m = self%jump_mean
        s = self%jump_sd**2
        l = self%rate*dt
        c = [self%drift*dt,self%sigma**2*dt,0.0_dp,0.0_dp]
        if (l > 0.0_dp) c = c+l*[m,m*m+s,m*(m*m+3.0_dp*s),m**4+6.0_dp*m*m*s+3.0_dp*s*s]
    end function merton_cumulants

    pure subroutine merton_moments(self,dt,mean,variance)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: c(4)
        c = self%cumulants(dt)
        mean = c(1)
        variance = c(2)
    end subroutine merton_moments

    pure subroutine merton_price_moments(self,x0,dt,mean,variance)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: x0 ! initial positive price, not log price
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: a,b,j,l,s,m
        mean = quiet_nan(0.0_dp)
        variance = mean
        if (.not. self%valid() .or. .not. valid_rate(self%rate,dt)) return
        if (.not. ieee_is_finite(x0) .or. x0 <= 0.0_dp) return
        if (dt == 0.0_dp) then
            mean = x0
            variance = 0.0_dp
            return
        end if
        s = self%sigma**2*dt
        l = self%rate*dt
        a = log(x0)+self%drift*dt+0.5_dp*s
        b = s
        if (l > 0.0_dp) then
            m = self%jump_mean+0.5_dp*self%jump_sd**2
            j = expm1_safe(m)
            a = a+l*j
            b = b+l*(j*j+exp(2.0_dp*m)*expm1_safe(self%jump_sd**2))
        end if
        mean = exp(a)
        ! Avoid intermediate underflow/overflow from squaring the mean.
        if (b > 50.0_dp) then
            variance = exp(2.0_dp*a+b+log1p_safe(-exp(-b)))
        else if (b > 0.0_dp) then
            variance = exp(2.0_dp*a+log(expm1_safe(b)))
        else
            variance = 0.0_dp
        end if
    end subroutine merton_price_moments

    pure elemental complex(dp) function merton_cf(self,u,dt) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: u
        real(dp), intent(in) :: dt
        complex(dp) :: e,delta
        real(dp) :: a,b,ea
        v = cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),dp)
        if (.not. self%valid() .or. .not. valid_rate(self%rate,dt) .or. .not. ieee_is_finite(u)) return
        if (dt == 0.0_dp .or. u == 0.0_dp) then
            v = cmplx(1.0_dp,0.0_dp,dp)
            return
        end if
        e = cmplx(-0.5_dp*(self%sigma*u)**2*dt,self%drift*u*dt,dp)
        if (self%rate > 0.0_dp) then
            a = -0.5_dp*(self%jump_sd*u)**2
            b = self%jump_mean*u
            ea = exp(a)
            ! Stable complex exp(a+i*b)-1 near the origin.
            delta = cmplx(expm1_safe(a)-2.0_dp*ea*sin(0.5_dp*b)**2,ea*sin(b),dp)
            e = e+self%rate*dt*delta
        end if
        v = exp(e)
    end function merton_cf

    function merton_simulate(self,x0,t,npaths,counts) result(paths)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: x0 ! initial LOG price
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        integer, allocatable, intent(out), optional :: counts(:,:)
        real(dp), allocatable :: paths(:,:)
        real(dp) :: d,m,s
        integer :: i,j,n
        if (.not. self%valid() .or. .not. valid_grid(t,npaths,self%rate,x0)) then
            allocate(paths(0,0))
            if (present(counts)) allocate(counts(0,0))
            return
        end if
        allocate(paths(size(t),npaths))
        if (present(counts)) allocate(counts(size(t)-1,npaths))
        paths(1,:) = x0
        do j=1,npaths
            do i=2,size(t)
                d = t(i)-t(i-1)
                n = poisson_random(self%rate*d)
                m = self%drift*d+real(n,dp)*self%jump_mean
                s = hypot(self%sigma*sqrt(d),self%jump_sd*sqrt(real(n,dp)))
                paths(i,j) = paths(i-1,j)+m+s*standard_normal()
                if (present(counts)) counts(i-1,j) = n
            end do
        end do
    end function merton_simulate

    pure real(dp) function merton_loglike(self,x,t) result(v)
        class(merton_jump_model), intent(in) :: self
        real(dp), intent(in) :: x(:) ! log prices, not simple returns
        real(dp), intent(in) :: t(:)
        integer :: i
        real(dp) :: d,l
        v = quiet_nan(0.0_dp)
        if (size(x) /= size(t) .or. size(x) < 2) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(t))) return
        if (.not. self%valid()) return
        v = 0.0_dp
        do i=2,size(x)
            d = t(i)-t(i-1)
            if (d <= 0.0_dp) then
                v = quiet_nan(0.0_dp)
                return
            end if
            l = self%logpdf(x(i)-x(i-1),d)
            if (.not. ieee_is_finite(l)) then
                v = l
                return
            end if
            v = v+l
        end do
    end function merton_loglike

    ! Local bounded transformed-parameter Nelder-Mead. Positive parameters
    ! are optimized on a log scale; bounds are in physical units.
    function merton_jump_fit(x,t,start,free,lower,upper,max_iter,tol) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        type(merton_jump_model), intent(in) :: start
        logical, intent(in), optional :: free(5)
        real(dp), intent(in), optional :: lower(5)
        real(dp), intent(in), optional :: upper(5)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(merton_jump_results) :: fit
        real(dp) :: p(5),lo(5),hi(5),sc(5),zlo(5),zhi(5),eps,dtavg,s0,v0,bestval
        real(dp), allocatable :: simplex(:,:),f(:),center(:),r(:),e(:),c(:),tmp(:),dx(:),dt(:)
        real(dp) :: fr,fe,fc,diam,step
        logical :: active(5)
        integer :: idx(5),m,i,j,k,n,limit,iter,worst,best
        fit%model = start
        fit%message = 'Invalid input, start, or parameter bounds'
        fit%loglike = quiet_nan(0.0_dp)
        n = size(x)-1
        if (n < 1 .or. size(t) /= size(x) .or. .not. start%valid()) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(t))) return
        dt = t(2:)-t(:n)
        dx = x(2:)-x(:n)
        if (any(dt <= 0.0_dp) .or. .not. all(ieee_is_finite(dt)) .or. .not. all(ieee_is_finite(dx))) return
        active = .true.
        if (present(free)) active = free
        p = [start%drift,start%sigma,start%rate,start%jump_mean,start%jump_sd]
        m = 0
        do i=1,5
            if (.not. active(i)) cycle
            if ((i == 2 .or. i == 3 .or. i == 5) .and. p(i) <= 0.0_dp) return
            m = m+1
            idx(m) = i
        end do
        fit%ntrans = n
        if (n < max(1,m)) return
        limit = 1500
        if (present(max_iter)) limit = max_iter
        eps = 1.0e-7_dp
        if (present(tol)) eps = tol
        if (limit < 1 .or. .not. ieee_is_finite(eps) .or. eps <= 0.0_dp) return
        dtavg = sum(dt)/real(n,dp)
        s0 = max(start%sigma*sqrt(dtavg),start%jump_sd,abs(start%jump_mean),sqrt(sum(dx**2)/real(n,dp)))
        v0 = max(abs(start%drift),s0/dtavg)
        sc = [v0,1.0_dp,1.0_dp,s0,1.0_dp]
        if (any(sc <= 0.0_dp) .or. .not. all(ieee_is_finite(sc))) return
        lo = [p(1)-100.0_dp*v0,p(2)*exp(-8.0_dp),p(3)*exp(-8.0_dp),p(4)-100.0_dp*s0,p(5)*exp(-8.0_dp)]
        hi = [p(1)+100.0_dp*v0,p(2)*exp(8.0_dp),min(p(3)*exp(8.0_dp),max_rate_dt/maxval(dt)), &
            p(4)+100.0_dp*s0,p(5)*exp(8.0_dp)]
        if (present(lower)) lo = lower
        if (present(upper)) hi = upper
        hi(3) = min(hi(3),max_rate_dt/maxval(dt))
        zlo = 0.0_dp
        zhi = 0.0_dp
        do j=1,m
            i = idx(j)
            if (.not. ieee_is_finite(lo(i)) .or. .not. ieee_is_finite(hi(i))) return
            if (lo(i) >= hi(i) .or. p(i) < lo(i) .or. p(i) > hi(i)) return
            if (i == 2 .or. i == 3 .or. i == 5) then
                if (lo(i) <= 0.0_dp) return
                zlo(j) = log(lo(i))-log(p(i))
                zhi(j) = log(hi(i))-log(p(i))
            else
                zlo(j) = (lo(i)-p(i))/sc(i)
                zhi(j) = (hi(i)-p(i))/sc(i)
            end if
        end do
        allocate(simplex(m,m+1),f(m+1),center(m),r(m),e(m),c(m),tmp(m))
        simplex = 0.0_dp
        f(1) = objective(simplex(:,1))
        if (f(1) == huge(0.0_dp)) return
        if (m == 0) then
            fit%loglike = -f(1)*real(n,dp)
            fit%status = 0
            fit%converged = .true.
            fit%message = 'All parameters fixed'
            return
        end if
        do j=1,m
            step = min(0.2_dp,zhi(j))
            if (step < min(0.1_dp,-zlo(j))) step = max(-0.2_dp,zlo(j))
            simplex(j,j+1) = step
            f(j+1) = objective(simplex(:,j+1))
        end do
        do iter=1,limit
            fit%iterations = iter
            do i=1,m
                k = minloc(f(i:),dim=1)+i-1
                if (k == i) cycle
                fr = f(i); f(i) = f(k); f(k) = fr
                tmp = simplex(:,i); simplex(:,i) = simplex(:,k); simplex(:,k) = tmp
            end do
            worst = m+1
            diam = maxval(abs(simplex(:,2:)-spread(simplex(:,1),2,m)))
            if (diam <= eps .and. f(worst)-f(1) <= eps*max(1.0_dp,abs(f(1)))) then
                fit%converged = .true.
                exit
            end if
            center = sum(simplex(:,:m),dim=2)/real(m,dp)
            r = clip(2.0_dp*center-simplex(:,worst))
            fr = objective(r)
            if (fr < f(1)) then
                e = clip(center+2.0_dp*(r-center))
                fe = objective(e)
                if (fe < fr) then
                    simplex(:,worst) = e; f(worst) = fe
                else
                    simplex(:,worst) = r; f(worst) = fr
                end if
            else if (fr < f(m)) then
                simplex(:,worst) = r; f(worst) = fr
            else
                if (fr < f(worst)) then
                    c = clip(center+0.5_dp*(r-center))
                else
                    c = clip(center+0.5_dp*(simplex(:,worst)-center))
                end if
                fc = objective(c)
                if (fc < min(fr,f(worst))) then
                    simplex(:,worst) = c; f(worst) = fc
                else
                    do j=2,m+1
                        simplex(:,j) = 0.5_dp*(simplex(:,1)+simplex(:,j))
                        f(j) = objective(simplex(:,j))
                    end do
                end if
            end if
        end do
        best = minloc(f,dim=1)
        bestval = f(best)
        fit%model = decode(simplex(:,best))
        fit%loglike = -bestval*real(n,dp)
        fit%at_boundary = any(simplex(:,best)-zlo(:m) <= 10.0_dp*eps .or. &
            zhi(:m)-simplex(:,best) <= 10.0_dp*eps)
        fit%status = 2
        fit%message = 'Iteration budget exhausted'
        if (fit%converged) then
            fit%status = 0
            fit%message = 'Converged to a local solution'
        end if
    contains
        pure function clip(z) result(w)
            real(dp), intent(in) :: z(:)
            real(dp) :: w(size(z))
            w = max(zlo(:m),min(zhi(:m),z))
        end function clip
        pure function decode(z) result(model)
            real(dp), intent(in) :: z(:)
            type(merton_jump_model) :: model
            real(dp) :: pp(5)
            integer :: jj,ii
            pp = p
            do jj=1,m
                ii = idx(jj)
                if (ii == 2 .or. ii == 3 .or. ii == 5) then
                    pp(ii) = max(lo(ii),min(hi(ii),exp(log(p(ii))+z(jj))))
                else
                    pp(ii) = p(ii)+sc(ii)*z(jj)
                end if
            end do
            model = merton_jump_model(pp(1),pp(2),pp(3),pp(4),pp(5))
        end function decode
        real(dp) function objective(z) result(v)
            real(dp), intent(in) :: z(:)
            type(merton_jump_model) :: model
            real(dp) :: l
            integer :: jj
            fit%evaluations = fit%evaluations+1
            model = decode(z)
            v = 0.0_dp
            do jj=1,n
                l = model%logpdf(dx(jj),dt(jj))
                if (.not. ieee_is_finite(l)) then
                    v = huge(0.0_dp)
                    return
                end if
                v = v-l/real(n,dp)
            end do
            if (.not. ieee_is_finite(v)) v = huge(0.0_dp)
        end function objective
    end function merton_jump_fit
end module statsmodels_jump_diffusion
