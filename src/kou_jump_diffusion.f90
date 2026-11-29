! SPDX-License-Identifier: MIT
! Double-exponential jump diffusion, motivated by
! statsmodels.sandbox.tsa.diffusion2.JumpDiffusionKou (statsmodels 0.14.6).
module statsmodels_kou_jump_diffusion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use scifort_math, only : quiet_nan, negative_infinity, log1p_safe, expm1_safe
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf
    use statsmodels_jump_diffusion, only : poisson_random
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: max_count = 512, max_series = 8192
    real(dp), parameter :: pi = acos(-1.0_dp), log_tol = log(2.0e-12_dp)
    real(dp), parameter :: sqrt2 = sqrt(2.0_dp), max_rate_dt = 10000.0_dp
    public :: kou_jump_model, kou_jump_results, kou_jump_fit

    ! Log price process: drift*dt + sigma*dW + compound Poisson jumps.
    ! Positive exponential mean up_scale; negative exponential mean -down_scale.
    type :: kou_jump_model
        real(dp) :: drift = 0.0_dp, sigma = 1.0_dp, rate = 0.0_dp
        real(dp) :: p = 0.5_dp, up_scale = 1.0_dp, down_scale = 1.0_dp
    contains
        procedure :: valid => kou_valid
        procedure :: pdf => kou_pdf
        procedure :: logpdf => kou_logpdf
        procedure :: cdf => kou_cdf
        procedure :: sf => kou_sf
        procedure :: logcdf => kou_logcdf
        procedure :: logsf => kou_logsf
        procedure :: cf => kou_cf
        procedure :: cumulants => kou_cumulants
        procedure :: moments => kou_moments
        procedure :: price_moments => kou_price_moments
        procedure :: simulate => kou_simulate
        procedure :: loglike => kou_loglike
    end type kou_jump_model

    type :: kou_jump_results
        type(kou_jump_model) :: model
        real(dp) :: loglike = 0.0_dp
        integer :: status = 1, iterations = 0, evaluations = 0, ntrans = 0
        logical :: converged = .false., at_boundary = .false.
        character(:), allocatable :: message
    end type kou_jump_results
contains
    pure logical function kou_valid(self) result(ok)
        class(kou_jump_model), intent(in) :: self
        ok = all(ieee_is_finite([self%drift,self%sigma,self%rate,self%p,self%up_scale,self%down_scale])) .and. &
            self%sigma > 0.0_dp .and. self%rate >= 0.0_dp .and. self%p >= 0.0_dp .and. self%p <= 1.0_dp .and. &
            self%up_scale > 0.0_dp .and. self%down_scale > 0.0_dp
    end function kou_valid

    pure real(dp) function logadd(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        if (a == negative_infinity(0.0_dp)) then
            v = b
        else if (b == negative_infinity(0.0_dp)) then
            v = a
        else
            v = max(a,b)+log1p_safe(exp(-abs(a-b)))
        end if
    end function logadd

    pure real(dp) function logdiff(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        v = negative_infinity(0.0_dp)
        if (ieee_is_nan(a) .or. ieee_is_nan(b)) then
            v = quiet_nan(0.0_dp)
            return
        end if
        if (b == negative_infinity(0.0_dp)) then
            v = a
        else if (b < a) then
            v = a+log(-expm1_safe(b-a))
        end if
    end function logdiff

    ! Bound the upper Poisson tail via its first omitted term and a geometric series.
    pure real(dp) function poisson_logbound(m,n) result(v)
        real(dp), intent(in) :: m
        integer, intent(in) :: n
        real(dp) :: r
        v = negative_infinity(0.0_dp)
        if (m == 0.0_dp) return
        r = m/real(n+2,dp)
        v = 0.0_dp
        if (r >= 1.0_dp) return
        v = min(0.0_dp,-m+real(n+1,dp)*log(m)-log_gamma(real(n+2,dp))-log1p_safe(-r))
    end function poisson_logbound

    pure integer function poisson_cut(m,goal) result(n)
        real(dp), intent(in) :: m
        real(dp), intent(in) :: goal
        n = 0
        if (m == 0.0_dp) return
        if (.not. ieee_is_finite(m) .or. m >= real(max_count,dp)) then
            n = max_count+1
            return
        end if
        n = max(0,int(m))
        do while (n <= max_count)
            if (poisson_logbound(m,n) <= goal) return
            n = n+1
        end do
    end function poisson_cut

    ! Conditional on independent positive/negative Poisson counts, the difference
    ! of the two integer-shape gamma clocks is a nonnegative mixture of signed
    ! Erlangs. Race exponential waiting times until one clock is exhausted;
    ! memorylessness gives the remaining Erlang shape. Accumulate in log space.
    pure subroutine signed_weights(lp,lm,up,down,np,nm,wp,wm,w0)
        real(dp), intent(in) :: lp
        real(dp), intent(in) :: lm
        real(dp), intent(in) :: up
        real(dp), intent(in) :: down
        integer, intent(in) :: np
        integer, intent(in) :: nm
        real(dp), intent(out) :: wp(np)
        real(dp), intent(out) :: wm(nm)
        real(dp), intent(out) :: w0
        real(dp) :: a(0:np),b(0:nm),w(0:np,0:nm),v,pa,pb,norm
        integer :: i,j
        a = negative_infinity(0.0_dp)
        b = negative_infinity(0.0_dp)
        a(0) = -lp
        b(0) = -lm
        if (lp > 0.0_dp) then
            do i=1,np
                a(i) = a(i-1)+log(lp)-log(real(i,dp))
            end do
        end if
        if (lm > 0.0_dp) then
            do j=1,nm
                b(j) = b(j-1)+log(lm)-log(real(j,dp))
            end do
        end if
        norm = logadd(log(up),log(down))
        pa = log(down)-norm ! positive clock completes first
        pb = log(up)-norm
        w = negative_infinity(0.0_dp)
        do j=nm,0,-1
            do i=np,0,-1
                v = logadd(w(i,j),a(i)+b(j))
                w(i,j) = v
                if (i == 0 .or. j == 0) cycle
                w(i-1,j) = logadd(w(i-1,j),v+pa)
                w(i,j-1) = logadd(w(i,j-1),v+pb)
            end do
        end do
        wp = w(1:,0)
        wm = w(0,1:)
        w0 = w(0,0)
    end subroutine signed_weights

    ! q(k) = scale*pdf of Normal(0,s^2)+Erlang(k,scale), at r.
    ! Write x=r/s, c=s/scale, h=x-c. The recurrence is based on
    ! H(j)=integral_0^infty y^j phi(y-h)dy; R(j)=H(j)/H(j-1).
    ! Forward recurrence for h>=0; use a stable backward continued fraction
    ! when h<0 and subtraction would amplify errors.
    pure subroutine erlang_q(x,c,n,q,ok)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        integer, intent(in) :: n
        real(dp), intent(out) :: q(n)
        logical, intent(out) :: ok
        real(dp) :: h,a,r,rat(max(1,n-1)),lc,bound
        integer :: j,k
        ok = .false.
        if (n < 1) return
        h = x-c
        if (h >= 0.0_dp) then
            q(1) = -c*(x-0.5_dp*c)+normal_logcdf(h)
        else
            q(1) = -0.5_dp*x*x+log(0.5_dp*erfc_scaled(-h/sqrt2))
        end if
        if (n == 1) then
            ok = ieee_is_finite(q(1))
            return
        end if
        a = -h
        if (h >= 0.0_dp .or. (a <= 4.0_dp .and. a*sqrt(real(n,dp)) <= 3.0_dp)) then
            if (h >= 0.0_dp) then
                r = h+exp(normal_logpdf(h)-normal_logcdf(h))
            else
                r = h+sqrt(2.0_dp/pi)/erfc_scaled(a/sqrt2)
            end if
            rat(1) = r
            do j=2,n-1
                r = h+real(j-1,dp)/r
                rat(j) = r
            end do
        else
            bound = (sqrt(real(n,dp))+20.0_dp/a)**2
            k = max(n+12,ceiling(bound))
            if (k > 500000) return
            r = 2.0_dp*real(k+1,dp)/(hypot(a,2.0_dp*sqrt(real(k+1,dp)))+a)
            do j=k,1,-1
                r = real(j,dp)/(r+a)
                if (j < n) rat(j) = r
            end do
        end if
        if (any(rat <= 0.0_dp) .or. .not. all(ieee_is_finite(rat))) return
        lc = log(c)
        do j=2,n
            q(j) = q(j-1)+lc+log(rat(j-1))-log(real(j-1,dp))
        end do
        ok = all(ieee_is_finite(q))
    end subroutine erlang_q

    ! Mode 0: density; 1: CDF; 2: SF. For a positive Erlang,
    ! SF(k)=Phi(-x)+sum_{j=1}^k q(j), CDF(k)=sum_{j>k} q(j).
    ! Use direct positive tail summation when CDF subtraction loses precision.
    pure subroutine erlang_values(x,c,scale,n,mode,v,ok)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: c
        real(dp), intent(in) :: scale
        integer, intent(in) :: n
        integer, intent(in) :: mode
        real(dp), intent(out) :: v(n)
        logical, intent(out) :: ok
        real(dp), allocatable :: q(:)
        real(dp) :: accum,base,h,r,bound,tail
        integer :: j,m
        logical :: need_tail
        ok = .true.
        if (n == 0) return
        ok = .false.
        if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(c)) return
        if (abs(x) > 1.0e7_dp .or. c <= 0.0_dp .or. c > 1.0e7_dp) return
        allocate(q(n))
        call erlang_q(x,c,n,q,ok)
        if (.not. ok) return
        if (mode == 0) then
            v = q-log(scale)
            return
        end if
        accum = negative_infinity(0.0_dp)
        need_tail = .false.
        base = normal_logcdf(x)
        do j=1,n
            accum = logadd(accum,q(j))
            if (mode == 2) then
                v(j) = min(0.0_dp,logadd(normal_logsf(x),accum))
            else if (accum-base <= -log(2.0_dp)) then
                v(j) = logdiff(base,accum)
            else
                need_tail = .true.
            end if
        end do
        if (.not. need_tail) return
        h = x-c
        m = min(max_series,n+64)
        do
            deallocate(q)
            allocate(q(m))
            call erlang_q(x,c,m,q,ok)
            if (.not. ok) return
            tail = negative_infinity(0.0_dp)
            do j=m,n+1,-1
                tail = logadd(tail,q(j))
            end do
            ! H(j)/H(j-1) is increasing in j by log convexity of moments.
            ! Hence q(j+1)/q(j) <= c*(h+sqrt(h^2+4*j))/(2*j), decreasing in j.
            if (h >= 0.0_dp) then
                r = c*(0.5_dp*h+0.5_dp*hypot(h,2.0_dp*sqrt(real(m,dp))))/real(m,dp)
            else
                r = 2.0_dp*c/(hypot(h,2.0_dp*sqrt(real(m,dp)))-h)
            end if
            if (r < 1.0_dp) then
                bound = q(m)+log(r)-log1p_safe(-r)
                if (bound-tail <= log_tol-4.0_dp) exit
            end if
            if (m == max_series) then
                ok = .false.
                return
            end if
            m = min(max_series,n+2*(m-n))
        end do
        do j=n,1,-1
            v(j) = min(0.0_dp,tail)
            tail = logadd(tail,q(j))
        end do
    end subroutine erlang_values

    ! Choose exponential tilt to tighten the bound on omitted Poisson counts.
    ! For r centered about drift, K is the cumulant generating function.
    pure subroutine tilt_parameters(r,s,lp,lm,up,down,mode,ap,am,logfactor)
        real(dp), intent(in) :: r
        real(dp), intent(in) :: s
        real(dp), intent(in) :: lp
        real(dp), intent(in) :: lm
        real(dp), intent(in) :: up
        real(dp), intent(in) :: down
        integer, intent(in) :: mode
        real(dp), intent(out) :: ap
        real(dp), intent(out) :: am
        real(dp), intent(out) :: logfactor
        real(dp) :: lo,hi,t,mean,d1,d2,deriv,a,b
        integer :: j
        mean = lp*up-lm*down
        t = 0.0_dp
        if ((r < mean .and. mode /= 2) .or. (r > mean .and. mode /= 1)) then
            lo = -(1.0_dp-1.0e-10_dp)/down
            hi = (1.0_dp-1.0e-10_dp)/up
            if (lm == 0.0_dp) lo = min(0.0_dp,(r-lp*up)/s**2)
            if (lp == 0.0_dp) hi = max(0.0_dp,(r+lm*down)/s**2)
            if (r < mean) hi = 0.0_dp
            if (r > mean) lo = 0.0_dp
            do j=1,64
                t = lo+0.5_dp*(hi-lo)
                d1 = 1.0_dp-t*up
                d2 = 1.0_dp+t*down
                deriv = (s*t)*s
                if (lp > 0.0_dp) deriv = deriv+lp*up/d1**2
                if (lm > 0.0_dp) deriv = deriv-lm*down/d2**2
                if (deriv < r) then
                    lo = t
                else
                    hi = t
                end if
            end do
        end if
        a = t*up
        b = t*down
        ap = 0.0_dp
        am = 0.0_dp
        if (lp > 0.0_dp) ap = lp/(1.0_dp-a)
        if (lm > 0.0_dp) am = lm/(1.0_dp+b)
        logfactor = 0.5_dp*(s*t)**2+ap*a-am*b-t*r
        if (mode == 0) logfactor = logfactor-log(s)-0.5_dp*log(2.0_dp*pi)
    end subroutine tilt_parameters

    pure real(dp) function mixture(self,r,dt,mode) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        integer, intent(in) :: mode
        real(dp) :: s,y,x,lp,lm,ap,am,fac,w0,acc,bound,goal,base,cu,cd
        real(dp), allocatable :: wp(:),wm(:),vp(:),vm(:)
        integer :: np,nm,j,k,other
        logical :: ok
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt <= 0.0_dp .or. ieee_is_nan(r)) return
        if (.not. ieee_is_finite(r)) then
            v = negative_infinity(0.0_dp)
            if ((mode == 1 .and. r > 0.0_dp) .or. (mode == 2 .and. r < 0.0_dp)) v = 0.0_dp
            return
        end if
        s = self%sigma*sqrt(dt)
        y = r-self%drift*dt
        x = y/s
        if (.not. all(ieee_is_finite([s,y,x])) .or. s <= 0.0_dp) return
        select case(mode)
        case(0)
            base = normal_logpdf(x)-log(s)
        case(1)
            base = normal_logcdf(x)
        case default
            base = normal_logsf(x)
        end select
        if (self%rate == 0.0_dp) then
            v = base
            return
        end if
        if (self%rate*dt > max_rate_dt) return
        lp = (self%rate*dt)*self%p
        lm = (self%rate*dt)*(1.0_dp-self%p)
        cu = s/self%up_scale
        cd = s/self%down_scale
        if (.not. all(ieee_is_finite([cu,cd])) .or. min(cu,cd) < 1.0e-12_dp .or. max(cu,cd) > 1.0e7_dp) return
        if (abs(x) > 1.0e7_dp) return
        call tilt_parameters(y,s,lp,lm,self%up_scale,self%down_scale,mode,ap,am,fac)
        if (.not. all(ieee_is_finite([ap,am,fac]))) return
        other = mode
        if (mode > 0) other = 3-mode
        goal = log_tol-8.0_dp
        do k=1,5
            np = poisson_cut(ap,goal)
            nm = poisson_cut(am,goal)
            if (max(np,nm) > max_count) return
            allocate(wp(np),wm(nm),vp(np),vm(nm))
            call signed_weights(lp,lm,self%up_scale,self%down_scale,np,nm,wp,wm,w0)
            call erlang_values(x,cu,self%up_scale,np,mode,vp,ok)
            if (.not. ok) return
            call erlang_values(-x,cd,self%down_scale,nm,other,vm,ok)
            if (.not. ok) return
            acc = w0+base
            do j=1,np
                acc = logadd(acc,wp(j)+vp(j))
            end do
            do j=1,nm
                acc = logadd(acc,wm(j)+vm(j))
            end do
            bound = fac+logadd(poisson_logbound(ap,np),poisson_logbound(am,nm))
            if (bound-acc <= log_tol) then
                v = acc
                if (mode > 0) v = min(0.0_dp,v)
                return
            end if
            goal = min(goal-8.0_dp,goal+acc-bound+log_tol-4.0_dp)
            deallocate(wp,wm,vp,vm)
        end do
    end function mixture

    pure elemental real(dp) function kou_logpdf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,0)
    end function kou_logpdf

    pure elemental real(dp) function kou_pdf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logpdf(r,dt))
    end function kou_pdf

    pure elemental real(dp) function kou_logcdf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,1)
        if (v > -log(2.0_dp)) v = logdiff(0.0_dp,mixture(self,r,dt,2))
    end function kou_logcdf

    pure elemental real(dp) function kou_logsf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = mixture(self,r,dt,2)
        if (v > -log(2.0_dp)) v = logdiff(0.0_dp,mixture(self,r,dt,1))
    end function kou_logsf

    pure elemental real(dp) function kou_cdf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logcdf(r,dt))
    end function kou_cdf

    pure elemental real(dp) function kou_sf(self,r,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp), intent(in) :: dt
        v = exp(self%logsf(r,dt))
    end function kou_sf

    pure elemental complex(dp) function kou_cf(self,u,dt) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: u
        real(dp), intent(in) :: dt
        complex(dp) :: z,a,b,e
        v = cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp .or. .not. ieee_is_finite(u)) return
        if (u == 0.0_dp .or. dt == 0.0_dp) then
            v = cmplx(1.0_dp,0.0_dp,dp)
            return
        end if
        z = cmplx(0.0_dp,u,dp)
        a = z*self%up_scale
        b = -z*self%down_scale
        e = z*self%drift*dt-0.5_dp*(self%sigma*u)**2*dt
        if (self%rate > 0.0_dp) e = e+self%rate*dt*(self%p*a/(1.0_dp-a)+(1.0_dp-self%p)*b/(1.0_dp-b))
        v = exp(e)
    end function kou_cf

    pure function kou_cumulants(self,dt) result(c)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp) :: c(4),fact,l
        integer :: j
        c = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp) return
        c = [self%drift*dt,self%sigma**2*dt,0.0_dp,0.0_dp]
        l = self%rate*dt
        if (l == 0.0_dp) return
        fact = 1.0_dp
        do j=1,4
            fact = fact*real(j,dp)
            c(j) = c(j)+l*fact*(self%p*self%up_scale**j+(1.0_dp-self%p)*(-self%down_scale)**j)
        end do
    end function kou_cumulants

    pure subroutine kou_moments(self,dt,mean,variance)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: c(4)
        c = self%cumulants(dt)
        mean = c(1)
        variance = c(2)
    end subroutine kou_moments

    pure subroutine kou_price_moments(self,x0,dt,mean,variance)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: l1,dif,up,down,l,s,inf
        mean = quiet_nan(0.0_dp)
        variance = mean
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp) return
        if (.not. ieee_is_finite(x0) .or. x0 <= 0.0_dp) return
        if (dt == 0.0_dp) then
            mean = x0
            variance = 0.0_dp
            return
        end if
        inf = ieee_value(0.0_dp,ieee_positive_inf)
        up = self%up_scale
        down = self%down_scale
        l = self%rate*dt
        s = self%sigma**2*dt
        l1 = log(x0)+self%drift*dt+0.5_dp*s
        dif = s
        if (l > 0.0_dp) then
            if (self%p > 0.0_dp) then
                if (up >= 1.0_dp) then
                    mean = inf
                    variance = inf
                    return
                end if
                l1 = l1+l*self%p*up/(1.0_dp-up)
                if (up < 0.5_dp) dif = dif+l*self%p*2.0_dp*up**2/((1.0_dp-up)*(1.0_dp-2.0_dp*up))
            end if
            l1 = l1-l*(1.0_dp-self%p)*down/(1.0_dp+down)
            dif = dif+l*(1.0_dp-self%p)*2.0_dp*down**2/((1.0_dp+down)*(1.0_dp+2.0_dp*down))
        end if
        mean = exp(l1)
        if (l > 0.0_dp .and. self%p > 0.0_dp .and. up >= 0.5_dp) then
            variance = inf
        else if (dif > 50.0_dp) then
            variance = exp(2.0_dp*l1+dif+log1p_safe(-exp(-dif)))
        else if (dif > 0.0_dp) then
            variance = exp(2.0_dp*l1+log(expm1_safe(dif)))
        else
            variance = 0.0_dp
        end if
    end subroutine kou_price_moments

    real(dp) function standard_normal() result(z)
        real(dp) :: u,v
        call random_number(u)
        call random_number(v)
        z = sqrt(-2.0_dp*log(max(u,tiny(1.0_dp))))*cos(2.0_dp*pi*v)
    end function standard_normal

    function kou_simulate(self,x0,t,npaths,positive_counts,negative_counts) result(paths)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        integer, allocatable, intent(out), optional :: positive_counts(:,:)
        integer, allocatable, intent(out), optional :: negative_counts(:,:)
        real(dp), allocatable :: paths(:,:)
        real(dp) :: d,a,b,u,inc
        integer :: i,j,k,np,nm
        logical :: ok
        ok = self%valid() .and. size(t) >= 1 .and. npaths > 0 .and. ieee_is_finite(x0) .and. all(ieee_is_finite(t))
        if (ok .and. size(t) > 1) then
            ok = all(t(2:)>t(:size(t)-1)) .and. all(ieee_is_finite(t(2:)-t(:size(t)-1)))
            if (ok) ok = self%rate*maxval(t(2:)-t(:size(t)-1)) <= max_rate_dt
        end if
        if (.not. ok) then
            allocate(paths(0,0))
            if (present(positive_counts)) allocate(positive_counts(0,0))
            if (present(negative_counts)) allocate(negative_counts(0,0))
            return
        end if
        allocate(paths(size(t),npaths))
        if (present(positive_counts)) allocate(positive_counts(size(t)-1,npaths))
        if (present(negative_counts)) allocate(negative_counts(size(t)-1,npaths))
        paths(1,:) = x0
        do i=2,size(t)
            d = t(i)-t(i-1)
            a = self%rate*d*self%p
            b = self%rate*d*(1.0_dp-self%p)
            do j=1,npaths
                np = poisson_random(a)
                nm = poisson_random(b)
                inc = self%drift*d+self%sigma*sqrt(d)*standard_normal()
                do k=1,np
                    call random_number(u)
                    inc = inc-self%up_scale*log(max(u,tiny(1.0_dp)))
                end do
                do k=1,nm
                    call random_number(u)
                    inc = inc+self%down_scale*log(max(u,tiny(1.0_dp)))
                end do
                paths(i,j) = paths(i-1,j)+inc
                if (present(positive_counts)) positive_counts(i-1,j) = np
                if (present(negative_counts)) negative_counts(i-1,j) = nm
            end do
        end do
    end function kou_simulate

    pure real(dp) function kou_loglike(self,x,t) result(v)
        class(kou_jump_model), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        real(dp) :: l,d
        integer :: i
        v = quiet_nan(0.0_dp)
        if (size(x) /= size(t) .or. size(x) < 2 .or. .not. self%valid()) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(t))) return
        v = 0.0_dp
        do i=2,size(x)
            d = t(i)-t(i-1)
            l = self%logpdf(x(i)-x(i-1),d)
            if (.not. ieee_is_finite(l)) then
                v = l
                return
            end if
            v = v+l
        end do
    end function kou_loglike
    ! Local bounded transformed-parameter Nelder-Mead. Positive parameters
    ! are optimized on a log scale; bounds are in physical units.
    function kou_jump_fit(x,t,start,free,lower,upper,max_iter,tol) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        type(kou_jump_model), intent(in) :: start
        logical, intent(in), optional :: free(6)
        real(dp), intent(in), optional :: lower(6)
        real(dp), intent(in), optional :: upper(6)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(kou_jump_results) :: fit
        real(dp) :: p(6),lo(6),hi(6),sc(6),zlo(6),zhi(6),eps,dtavg,s0,v0,bestval
        real(dp), allocatable :: simplex(:,:),f(:),center(:),r(:),e(:),c(:),tmp(:),dx(:),dt(:)
        real(dp) :: fr,fe,fc,diam,step
        logical :: active(6)
        integer :: idx(6),m,i,j,k,n,limit,iter,worst,best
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
        p = [start%drift,start%sigma,start%rate,start%p,start%up_scale,start%down_scale]
        m = 0
        do i=1,6
            if (.not. active(i)) cycle
            if ((i == 2 .or. i == 3 .or. i >= 5) .and. p(i) <= 0.0_dp) return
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
        s0 = max(start%sigma*sqrt(dtavg),start%up_scale,start%down_scale,sqrt(sum(dx**2)/real(n,dp)))
        v0 = max(abs(start%drift),s0/dtavg)
        sc = [v0,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp]
        if (any(sc <= 0.0_dp) .or. .not. all(ieee_is_finite(sc))) return
        lo = [p(1)-100.0_dp*v0,p(2)*exp(-8.0_dp),p(3)*exp(-8.0_dp),0.0_dp,p(5)*exp(-8.0_dp),p(6)*exp(-8.0_dp)]
        hi = [p(1)+100.0_dp*v0,p(2)*exp(8.0_dp),min(p(3)*exp(8.0_dp),real(max_count,dp)/maxval(dt)), &
            1.0_dp,p(5)*exp(8.0_dp),p(6)*exp(8.0_dp)]
        if (present(lower)) lo = lower
        if (present(upper)) hi = upper
        hi(3) = min(hi(3),real(max_count,dp)/maxval(dt))
        lo(4) = max(0.0_dp,lo(4))
        hi(4) = min(1.0_dp,hi(4))
        zlo = 0.0_dp
        zhi = 0.0_dp
        do j=1,m
            i = idx(j)
            if (.not. ieee_is_finite(lo(i)) .or. .not. ieee_is_finite(hi(i))) return
            if (lo(i) >= hi(i) .or. p(i) < lo(i) .or. p(i) > hi(i)) return
            if (i == 2 .or. i == 3 .or. i >= 5) then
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
            type(kou_jump_model) :: model
            real(dp) :: pp(6)
            integer :: jj,ii
            pp = p
            do jj=1,m
                ii = idx(jj)
                if (ii == 2 .or. ii == 3 .or. ii >= 5) then
                    pp(ii) = max(lo(ii),min(hi(ii),exp(log(p(ii))+z(jj))))
                else
                    pp(ii) = p(ii)+sc(ii)*z(jj)
                end if
            end do
            model = kou_jump_model(pp(1),pp(2),pp(3),pp(4),pp(5),pp(6))
        end function decode
        real(dp) function objective(z) result(v)
            real(dp), intent(in) :: z(:)
            type(kou_jump_model) :: model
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
    end function kou_jump_fit
end module statsmodels_kou_jump_diffusion
