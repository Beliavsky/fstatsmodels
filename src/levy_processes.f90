! SPDX-License-Identifier: MIT
! Independent implementation of stochastic-clock Levy processes, motivated by
! statsmodels.sandbox.tsa.diffusion2 (VG, IG, NIG, schout2contank).
module statsmodels_levy_processes
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_math, only : quiet_nan, positive_infinity, negative_infinity, expm1_safe
    use scifort_normal, only : normal_logcdf
    use scifort_incomplete_gamma, only : log_gamma_kernel
    use scifort_log_gamma, only : stirling_remainder
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp), log2pi = log(2.0_dp*pi)
    integer, parameter, public :: levy_vg=1, levy_ig=2, levy_nig=3
    public :: levy_model, levy_fit, levy_fit_results, inverse_gaussian_random, inverse_gaussian_logpdf, &
        inverse_gaussian_cdf, schout2contank

    ! X(dt) = drift*dt + theta*T + sigma*W(T), with E[T]=dt.
    ! IG family is the clock itself, independent of theta, sigma and drift.
    type :: levy_model
        integer :: family = levy_vg
        real(dp) :: theta = 0.0_dp, sigma = 1.0_dp, kappa = 1.0_dp, drift = 0.0_dp
    contains
        procedure :: valid => levy_valid
        procedure :: logpdf => levy_logpdf
        procedure :: pdf => levy_pdf
        procedure :: cf => levy_cf
        procedure :: cumulants => levy_cumulants
        procedure :: simulate => levy_simulate
        procedure :: loglike => levy_loglike
    end type

    type :: levy_fit_results
        type(levy_model) :: model
        real(dp) :: loglike = 0.0_dp
        integer :: status=1, iterations=0, evaluations=0, ntrans=0
        logical :: converged=.false., at_boundary=.false.
        character(:), allocatable :: message
    end type
contains
    pure logical function levy_valid(self) result(ok)
        class(levy_model), intent(in) :: self
        ok = self%family >= levy_vg .and. self%family <= levy_nig .and. &
            ieee_is_finite(self%kappa) .and. self%kappa > 0.0_dp
        if (self%family /= levy_ig) ok = ok .and. &
            all(ieee_is_finite([self%theta,self%sigma,self%drift])) .and. self%sigma > 0.0_dp
    end function

    ! IG(mean, shape) in the conventional mean/shape parameterization.
    pure elemental real(dp) function inverse_gaussian_logpdf(x,mean,shape) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: mean
        real(dp), intent(in) :: shape
        v = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([mean,shape])) .or. mean <= 0.0_dp .or. shape <= 0.0_dp) return
        if (.not. ieee_is_finite(x)) then
            if (abs(x) > huge(x)) v = negative_infinity(0.0_dp)
            return
        end if
        if (x <= 0.0_dp) then
            v = negative_infinity(0.0_dp)
            return
        end if
        v = 0.5_dp*(log(shape)-log2pi-3.0_dp*log(x)) - &
            0.5_dp*(sqrt(shape/x)*((x-mean)/mean))**2
    end function

    pure elemental real(dp) function inverse_gaussian_cdf(x,mean,shape) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: mean
        real(dp), intent(in) :: shape
        real(dp) :: a,b,w,l1,l2
        v = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([mean,shape])) .or. mean <= 0.0_dp .or. shape <= 0.0_dp) return
        if (x <= 0.0_dp) then
            v = 0.0_dp
        else if (.not. ieee_is_finite(x)) then
            if (x > huge(x)) v = 1.0_dp
        else
            w = sqrt(shape/x)
            a = w*((x-mean)/mean)
            b = w*(x/mean+1.0_dp)
            l1 = normal_logcdf(a)
            ! exp(2*shape/mean)*Phi(-b); avoid cancellation in its exponent.
            if (b > 16.0_dp) then
                w = 1.0_dp/b**2
                l2 = -0.5_dp*a*a-0.5_dp*log2pi-log(b) + &
                    log(1.0_dp-w*(1.0_dp-w*(3.0_dp-w*(15.0_dp-w*(105.0_dp-w*(945.0_dp-w*10395.0_dp))))))
            else
                l2 = 2.0_dp*shape/mean+normal_logcdf(-b)
            end if
            v = min(1.0_dp,exp(l1)+exp(l2))
        end if
    end function

    ! Integral of exp(p*log(t)-A*t-B/t) with respect to log(t),
    ! divided by its value at the mode. Return the mode and log integral.
    pure subroutine log_clock_integral(p,a,b,mode,v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(out) :: mode
        real(dp), intent(out) :: v
        real(dp) :: at,bt,d,s,lo,hi,mid,h,u,tot
        integer :: i,j,n
        real(dp), parameter :: nodes(8)=[0.09501250983763744_dp,0.28160355077925891_dp, &
            0.45801677765722739_dp,0.61787624440264375_dp,0.75540440835500303_dp, &
            0.86563120238783174_dp,0.94457502307323258_dp,0.98940093499164993_dp]
        real(dp), parameter :: weights(8)=[0.18945061045506850_dp,0.18260341504492359_dp, &
            0.16915651939500254_dp,0.14959598881657673_dp,0.12462897125553387_dp, &
            0.09515851168249278_dp,0.06225352393864789_dp,0.02715245941175409_dp]
        mode = quiet_nan(0.0_dp)
        v = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([p,a,b])) .or. a <= 0.0_dp .or. b < 0.0_dp) return
        if (b == 0.0_dp) then
            if (p > 0.0_dp) then
                mode = p/a
                if (p >= 10.0_dp) then
                    v = 0.5_dp*(log2pi-log(p))+stirling_remainder(p)
                else
                    v = log_gamma(p)-p*log(p)+p
                end if
            else
                v = positive_infinity(0.0_dp)
            end if
            return
        end if
        d = hypot(p,2.0_dp*sqrt(a)*sqrt(b))
        if (p >= 0.0_dp) then
            at = 0.5_dp*(d+p)
            bt = (a/at)*b
        else
            bt = 0.5_dp*(d-p)
            at = (b/bt)*a
        end if
        if (at <= 0.0_dp .or. bt <= 0.0_dp .or. .not. ieee_is_finite(d)) then
            v = quiet_nan(0.0_dp)
            return
        end if
        mode = at/a
        if (mode <= 0.0_dp .or. .not. ieee_is_finite(mode)) return
        s = min(1.0_dp,1.0_dp/sqrt(d))
        lo = -s
        hi = s
        do i=1,60
            if (exponent(lo) < -42.0_dp) exit
            lo = 2.0_dp*lo
        end do
        do i=1,60
            if (exponent(hi) < -42.0_dp) exit
            hi = 2.0_dp*hi
        end do
        ! Integrate in segments of width <= s. Cap allocation-free work.
        if ((hi-lo)/s > 100000.0_dp) then
            v = quiet_nan(0.0_dp)
            return
        end if
        n = max(1,ceiling((hi-lo)/s))
        h = (hi-lo)/real(n,dp)/2.0_dp
        tot = 0.0_dp
        do i=1,n
            mid = lo+(2.0_dp*real(i,dp)-1.0_dp)*h
            do j=1,8
                u = h*nodes(j)
                tot = tot+weights(j)*(exp(exponent(mid-u))+exp(exponent(mid+u)))
            end do
        end do
        v = log(h)+log(tot)
    contains
        pure real(dp) function remainder(x) result(y)
            real(dp), intent(in) :: x
            if (abs(x) < 0.01_dp) then
                y = x*x*(0.5_dp+x*(1.0_dp/6.0_dp+x*(1.0_dp/24.0_dp+x*(1.0_dp/120.0_dp+ &
                    x*(1.0_dp/720.0_dp+x/5040.0_dp)))))
            else
                y = expm1_safe(x)-x
            end if
        end function
        pure real(dp) function exponent(x) result(y)
            real(dp), intent(in) :: x
            ! Use log products for huge log-clock excursions.
            if (abs(x) > 700.0_dp) then
                if (x > 0.0_dp) then
                    y = -exp(min(700.0_dp,log(at)+x))+at*(1.0_dp+x)+bt*(1.0_dp-x)
                else
                    y = -exp(min(700.0_dp,log(bt)-x))+at*(1.0_dp+x)+bt*(1.0_dp-x)
                end if
            else
                y = -at*remainder(x)-bt*remainder(-x)
            end if
        end function
    end subroutine log_clock_integral

    pure elemental real(dp) function levy_logpdf(self,x,dt) result(v)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: y,r,th,a,b,k,g,mode,base
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt <= 0.0_dp) return
        if (.not. ieee_is_finite(x)) then
            if (abs(x) > huge(x)) v = negative_infinity(0.0_dp)
            return
        end if
        k = self%kappa
        if (self%family == levy_ig) then
            v = inverse_gaussian_logpdf(x,dt,dt*dt/k)
            return
        end if
        y = (x-self%drift*dt)/self%sigma
        th = self%theta/self%sigma
        if (self%family == levy_vg) then
            r = dt/k
            a = 1.0_dp/k+0.5_dp*th**2
            b = 0.5_dp*y**2
            call log_clock_integral(r-0.5_dp,a,b,mode,g)
            if (b == 0.0_dp .and. r <= 0.5_dp) then
                v = positive_infinity(0.0_dp)
                return
            end if
            if (.not. ieee_is_finite(g) .or. .not. ieee_is_finite(mode) .or. mode <= 0.0_dp) return
            ! Log density of gamma clock with respect to log(clock).
            base = log_gamma_kernel(r,mode/k)+log(r)
        else
            a = 0.5_dp/k+0.5_dp*th**2
            b = 0.5_dp*(dt**2/k+y**2)
            call log_clock_integral(-1.0_dp,a,b,mode,g)
            if (.not. ieee_is_finite(g) .or. .not. ieee_is_finite(mode) .or. mode <= 0.0_dp) return
            base = log(dt)-0.5_dp*(log(k)+log2pi+log(mode)) - 0.5_dp*((mode-dt)/sqrt(k)/sqrt(mode))**2
        end if
        ! Evaluate the joint density at the mode in its original form,
        ! avoiding cancellation of large terms in the nearly Gaussian limit.
        v = base+g-log(self%sigma)-0.5_dp*(log2pi+log(mode)+(y/sqrt(mode)-th*sqrt(mode))**2)
    end function

    pure elemental real(dp) function levy_pdf(self,x,dt) result(v)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        v = exp(self%logpdf(x,dt))
    end function

    pure elemental complex(dp) function levy_cf(self,u,dt) result(v)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: u
        real(dp), intent(in) :: dt
        complex(dp) :: z,w,l,term
        integer :: j
        v = cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),dp)
        if (.not. self%valid() .or. .not. all(ieee_is_finite([u,dt])) .or. dt < 0.0_dp) return
        if (u == 0.0_dp .or. dt == 0.0_dp) then
            v = cmplx(1.0_dp,0.0_dp,dp)
            return
        end if
        if (self%family == levy_ig) then
            z = cmplx(0.0_dp,u,dp)
        else
            z = cmplx(-0.5_dp*(self%sigma*u)**2,self%theta*u,dp)
        end if
        if (self%family == levy_vg) then
            w = -self%kappa*z
            if (abs(w) < 0.01_dp) then
                term = w
                l = term
                do j=2,10
                    term = -term*w
                    l = l+term/real(j,dp)
                end do
            else
                l = log(1.0_dp+w)
            end if
            v = exp(-dt/self%kappa*l+cmplx(0.0_dp,u*self%drift*dt,dp))
        else
            l = 2.0_dp*z/(1.0_dp+sqrt(1.0_dp-2.0_dp*self%kappa*z))
            if (self%family == levy_nig) l = l+cmplx(0.0_dp,u*self%drift,dp)
            v = exp(dt*l)
        end if
    end function

    pure function levy_cumulants(self,dt) result(c)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: dt
        real(dp) :: c(4),k,a,b,m3,m4
        c = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp) return
        k = self%kappa
        if (self%family == levy_ig) then
            c = dt*[1.0_dp,k,3.0_dp*k**2,15.0_dp*k**3]
            return
        end if
        a = self%theta
        b = self%sigma**2
        m3 = 3.0_dp
        m4 = 15.0_dp
        if (self%family == levy_vg) then
            m3 = 2.0_dp
            m4 = 6.0_dp
        end if
        c = dt*[self%drift+a,b+k*a*a,3.0_dp*k*a*b+m3*k**2*a**3, &
            3.0_dp*k*b*b+6.0_dp*m3*k*k*a*a*b+m4*k**3*a**4]
    end function

    real(dp) function standard_normal() result(z)
        real(dp) :: u(2)
        call random_number(u)
        z = sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))*cos(2.0_dp*pi*u(2))
    end function

    recursive real(dp) function gamma_draw(shape) result(g)
        real(dp), intent(in) :: shape
        real(dp) :: u,z,d,c,v
        if (shape < 1.0_dp) then
            call random_number(u)
            g = gamma_draw(shape+1.0_dp)*exp(log(max(u,tiny(1.0_dp)))/shape)
            return
        end if
        d = shape-1.0_dp/3.0_dp
        c = 1.0_dp/sqrt(9.0_dp*d)
        do
            z = standard_normal()
            v = 1.0_dp+c*z
            if (v <= 0.0_dp) cycle
            v = v**3
            call random_number(u)
            if (u < 1.0_dp-0.0331_dp*z**4) exit
            if (log(max(u,tiny(1.0_dp))) < 0.5_dp*z*z+d*(1.0_dp-v+log(v))) exit
        end do
        g = d*v
    end function

    real(dp) function inverse_gaussian_random(mean,shape) result(x)
        real(dp), intent(in) :: mean
        real(dp), intent(in) :: shape
        real(dp) :: a,z,u,r
        x = quiet_nan(0.0_dp)
        if (.not. all(ieee_is_finite([mean,shape])) .or. mean <= 0.0_dp .or. shape <= 0.0_dp) return
        z = standard_normal()
        a = 0.5_dp*(mean/shape)*z*z
        ! Rationalized smaller root: avoids catastrophic subtraction.
        r = 1.0_dp/(1.0_dp+a+sqrt(a)*sqrt(a+2.0_dp))
        call random_number(u)
        if (u <= 1.0_dp/(1.0_dp+r)) then
            x = mean*r
        else
            x = mean/r
        end if
    end function

    function levy_simulate(self,x0,t,npaths) result(paths)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), allocatable :: paths(:,:)
        real(dp) :: dt,clock,inc
        integer :: i,j
        if (.not. self%valid() .or. .not. ieee_is_finite(x0) .or. size(t)<1 .or. npaths<1) then
            allocate(paths(0,0)); return
        end if
        if (.not. all(ieee_is_finite(t)) .or. any(t(2:)<=t(:size(t)-1)) .or. &
            .not. all(ieee_is_finite(t(2:)-t(:size(t)-1)))) then
            allocate(paths(0,0)); return
        end if
        allocate(paths(size(t),npaths))
        paths(1,:) = x0
        do j=1,npaths
            do i=2,size(t)
                dt = t(i)-t(i-1)
                if (self%family == levy_vg) then
                    clock = self%kappa*gamma_draw(dt/self%kappa)
                else
                    clock = inverse_gaussian_random(dt,dt*dt/self%kappa)
                end if
                if (self%family == levy_ig) then
                    inc = clock
                else
                    inc = self%drift*dt+self%theta*clock+self%sigma*sqrt(clock)*standard_normal()
                end if
                paths(i,j) = paths(i-1,j)+inc
            end do
        end do
    end function

    pure real(dp) function levy_loglike(self,x,t) result(v)
        class(levy_model), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        integer :: i
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)<2 .or. size(x)/=size(t)) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(t))) return
        if (any(t(2:)<=t(:size(t)-1))) return
        v = 0.0_dp
        do i=2,size(x)
            v = v+self%logpdf(x(i)-x(i-1),t(i)-t(i-1))
        end do
    end function

    pure subroutine schout2contank(alpha,beta,delta,theta,kappa,sigma)
        real(dp), intent(in) :: alpha
        real(dp), intent(in) :: beta
        real(dp), intent(in) :: delta
        real(dp), intent(out) :: theta
        real(dp), intent(out) :: kappa
        real(dp), intent(out) :: sigma
        real(dp) :: g
        theta = quiet_nan(0.0_dp); kappa = theta; sigma = theta
        if (.not. all(ieee_is_finite([alpha,beta,delta])) .or. alpha <= abs(beta) .or. delta <= 0.0_dp) return
        g = sqrt(alpha-abs(beta))*sqrt(alpha+abs(beta))
        theta = delta*beta/g
        kappa = 1.0_dp/(delta*g)
        sigma = sqrt(delta/g)
    end subroutine

    function levy_fit(x,t,start,free,lower,upper,max_iter,tol) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        type(levy_model), intent(in) :: start
        logical, intent(in), optional :: free(3)
        real(dp), intent(in), optional :: lower(3)
        real(dp), intent(in), optional :: upper(3)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(levy_fit_results) :: fit
        real(dp) :: p(3),lo(3),hi(3),sc(3),zlo(3),zhi(3),eps,dtavg,s0,v0,bestval
        real(dp), allocatable :: simplex(:,:),f(:),center(:),r(:),e(:),c(:),tmp(:),dx(:),dt(:)
        real(dp) :: fr,fe,fc,diam,step
        logical :: active(3)
        integer :: idx(3),m,i,j,k,n,limit,iter,worst,best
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
        if (start%family == levy_ig) then
            if (any(dx <= 0.0_dp)) return
            if (active(3)) then
                lo(3) = 0.0_dp
                hi(3) = huge(1.0_dp)
                if (present(lower)) lo(3) = lower(3)
                if (present(upper)) hi(3) = upper(3)
                if (.not. all(ieee_is_finite([lo(3),hi(3)]))) return
                if (lo(3) < 0.0_dp .or. hi(3) <= lo(3)) return
                if (start%kappa < lo(3) .or. start%kappa > hi(3)) return
                fit%model%kappa = max(lo(3),min(hi(3),sum((dx-dt)**2/dx)/real(n,dp)))
                if (fit%model%kappa <= 0.0_dp) then
                    fit%message = 'No finite positive inverse Gaussian dispersion estimate'
                    return
                end if
                fit%at_boundary = fit%model%kappa == lo(3) .or. fit%model%kappa == hi(3)
            end if
            fit%loglike = fit%model%loglike(x,t)
            if (.not. ieee_is_finite(fit%loglike)) return
            fit%ntrans = n
            fit%status = 0
            fit%converged = .true.
            fit%evaluations = 1
            fit%message = 'Analytic inverse Gaussian estimate'
            return
        end if
        if (start%family == levy_vg .and. any(dx == start%drift*dt)) then
            fit%message = 'VG fitting requires nonzero centered increments (singular likelihood)'
            return
        end if
        p = [start%theta,start%sigma,start%kappa]
        m = 0
        do i=1,3
            if (.not. active(i)) cycle
            if ((i == 2 .or. i == 3) .and. p(i) <= 0.0_dp) return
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
        s0 = max(start%sigma*sqrt(dtavg),sqrt(sum(dx**2)/real(n,dp)))
        v0 = max(abs(start%theta),s0/dtavg)
        sc = [v0,1.0_dp,1.0_dp]
        if (any(sc <= 0.0_dp) .or. .not. all(ieee_is_finite(sc))) return
        lo = [p(1)-100.0_dp*v0,p(2)*exp(-6.0_dp),p(3)*exp(-6.0_dp)]
        hi = [p(1)+100.0_dp*v0,p(2)*exp(6.0_dp),p(3)*exp(6.0_dp)]
        if (present(lower)) lo = lower
        if (present(upper)) hi = upper
        zlo = 0.0_dp
        zhi = 0.0_dp
        do j=1,m
            i = idx(j)
            if (.not. ieee_is_finite(lo(i)) .or. .not. ieee_is_finite(hi(i))) return
            if (lo(i) >= hi(i) .or. p(i) < lo(i) .or. p(i) > hi(i)) return
            if (i == 2 .or. i == 3) then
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
            type(levy_model) :: model
            real(dp) :: pp(3)
            integer :: jj,ii
            pp = p
            do jj=1,m
                ii = idx(jj)
                if (ii == 2 .or. ii == 3) then
                    pp(ii) = max(lo(ii),min(hi(ii),exp(log(p(ii))+z(jj))))
                else
                    pp(ii) = p(ii)+sc(ii)*z(jj)
                end if
            end do
            model = levy_model(start%family,pp(1),pp(2),pp(3),start%drift)
        end function decode
        real(dp) function objective(z) result(v)
            real(dp), intent(in) :: z(:)
            type(levy_model) :: model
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
    end function levy_fit
end module statsmodels_levy_processes
