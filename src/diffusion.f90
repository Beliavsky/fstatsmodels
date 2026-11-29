! SPDX-License-Identifier: MIT
! Continuous-time scalar diffusions, motivated by statsmodels.sandbox.tsa.diffusion.
module statsmodels_diffusion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : expm1_safe, quiet_nan, negative_infinity
    use scifort_normal, only : normal_ppf, normal_logcdf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: log2pi = log(2.0_dp*acos(-1.0_dp))
    integer, parameter, public :: diffusion_arithmetic = 1, diffusion_geometric = 2
    integer, parameter, public :: diffusion_ou = 3, diffusion_schwartz = 4
    public :: diffusion_model, diffusion_fit_results, diffusion_fit, brownian_bridge_simulate
    public :: brownian_bridge_moments, euler_maruyama, diffusion_coefficient

    type :: diffusion_model
        integer :: family = diffusion_arithmetic
        real(dp) :: mu = 0.0_dp, sigma = 1.0_dp, kappa = 0.0_dp
    contains
        procedure :: valid => model_valid
        procedure :: transition => model_transition
        procedure :: moments => model_moments
        procedure :: logpdf => model_logpdf
        procedure :: pdf => model_pdf
        procedure :: cdf => model_cdf
        procedure :: ppf => model_ppf
        procedure :: simulate => model_simulate
    end type diffusion_model

    type :: diffusion_fit_results
        type(diffusion_model) :: model
        integer :: status = 1, ntrans = 0, evaluations = 0
        logical :: at_boundary = .false.
        real(dp) :: loglike = 0.0_dp, drift_intercept = 0.0_dp
        character(:), allocatable :: message
    end type diffusion_fit_results

    abstract interface
        function diffusion_coefficient(t, x) result(v)
            import dp
            real(dp), intent(in) :: t
            real(dp), intent(in) :: x
            real(dp) :: v
        end function diffusion_coefficient
    end interface
contains
    pure logical function model_valid(self) result(ok)
        class(diffusion_model), intent(in) :: self
        ok = self%family >= diffusion_arithmetic .and. self%family <= diffusion_schwartz &
            .and. ieee_is_finite(self%mu) .and. ieee_is_finite(self%sigma) .and. self%sigma >= 0.0_dp &
            .and. ieee_is_finite(self%kappa) .and. self%kappa >= 0.0_dp
    end function model_valid

    pure logical function log_family(family) result(ok)
        integer, intent(in) :: family
        ok = family == diffusion_geometric .or. family == diffusion_schwartz
    end function log_family

    ! Integral of exp(-k*t) over an interval of length dt.
    pure elemental real(dp) function decay_integral(k, dt) result(g)
        real(dp), intent(in) :: k
        real(dp), intent(in) :: dt
        real(dp) :: z
        z = k*dt
        if (z == 0.0_dp) then
            g = dt
        else if (z > 700.0_dp) then
            g = 1.0_dp/k
        else
            g = dt*(-expm1_safe(-z)/z)
        end if
    end function decay_integral

    ! Conditional Gaussian parameters on the level or log scale.
    pure subroutine model_transition(self, x, dt, mean, sd)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: sd
        real(dp) :: y, k, g, h, v
        mean = quiet_nan(0.0_dp)
        sd = mean
        if (.not. self%valid() .or. .not. ieee_is_finite(x) .or. .not. ieee_is_finite(dt) .or. dt < 0.0_dp) return
        y = x
        if (log_family(self%family)) then
            if (x <= 0.0_dp) return
            y = log(x)
        end if
        k = self%kappa
        select case (self%family)
        case (diffusion_arithmetic)
            mean = y + self%mu*dt
            v = dt
        case (diffusion_geometric)
            mean = y + (self%mu-0.5_dp*self%sigma**2)*dt
            v = dt
        case (diffusion_ou, diffusion_schwartz)
            g = decay_integral(k,dt)
            h = -expm1_safe(-k*dt)
            if (h < 0.5_dp) then
                mean = y+h*(self%mu-y)
            else
                mean = exp(-k*dt)*y+h*self%mu
            end if
            if (self%family == diffusion_schwartz) mean = mean-0.5_dp*self%sigma**2*g
            v = decay_integral(2.0_dp*k,dt)
        end select
        sd = self%sigma*sqrt(v)
    end subroutine model_transition

    pure subroutine model_moments(self, x, dt, mean, variance)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: m, s, v
        call self%transition(x,dt,m,s)
        v = s*s
        if (log_family(self%family)) then
            mean = exp(m+0.5_dp*v)
            variance = exp(2.0_dp*m+v)*expm1_safe(v)
            if (v == 0.0_dp) variance = 0.0_dp
            if (dt == 0.0_dp .and. ieee_is_finite(m)) mean = x
        else
            mean = m
            variance = v
        end if
    end subroutine model_moments

    pure real(dp) function model_logpdf(self, y, x, dt) result(v)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: m,s,z,jac
        v = quiet_nan(0.0_dp)
        call self%transition(x,dt,m,s)
        if (.not. ieee_is_finite(m) .or. .not. ieee_is_finite(s) .or. s <= 0.0_dp .or. ieee_is_nan(y)) return
        z = y
        jac = 0.0_dp
        if (log_family(self%family)) then
            if (y <= 0.0_dp) then
                v = negative_infinity(0.0_dp)
                return
            end if
            z = log(y)
            jac = z
        end if
        v = -0.5_dp*(log2pi+((z-m)/s)**2)-log(s)-jac
    end function model_logpdf

    pure real(dp) function model_pdf(self, y, x, dt) result(v)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        v = exp(self%logpdf(y,x,dt))
    end function model_pdf

    pure real(dp) function model_cdf(self, y, x, dt) result(v)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: m,s,z
        v = quiet_nan(0.0_dp)
        call self%transition(x,dt,m,s)
        if (.not. ieee_is_finite(m) .or. .not. ieee_is_finite(s) .or. ieee_is_nan(y)) return
        z = y
        if (log_family(self%family)) then
            if (y <= 0.0_dp) then
                v = 0.0_dp
                return
            end if
            z = log(y)
        end if
        if (dt == 0.0_dp) then
            v = merge(1.0_dp,0.0_dp,y >= x)
        else if (s == 0.0_dp) then
            if (log_family(self%family)) then
                v = merge(1.0_dp,0.0_dp,y >= exp(m))
            else
                v = merge(1.0_dp,0.0_dp,z >= m)
            end if
        else
            v = exp(normal_logcdf((z-m)/s))
        end if
    end function model_cdf

    pure real(dp) function model_ppf(self, p, x, dt) result(v)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: m,s
        v = quiet_nan(0.0_dp)
        if (.not. ieee_is_finite(p) .or. p < 0.0_dp .or. p > 1.0_dp) return
        call self%transition(x,dt,m,s)
        if (.not. ieee_is_finite(m) .or. .not. ieee_is_finite(s)) return
        v = m
        if (s > 0.0_dp) v = m+s*normal_ppf(p)
        if (log_family(self%family)) v = exp(v)
        if (dt == 0.0_dp) v = x
    end function model_ppf

    pure logical function valid_times(t) result(ok)
        real(dp), intent(in) :: t(:)
        ok = .false.
        if (size(t) < 2) return
        if (.not. all(ieee_is_finite(t))) return
        ok = all(t(2:) > t(:size(t)-1)) .and. all(ieee_is_finite(t(2:)-t(:size(t)-1)))
    end function valid_times

    subroutine innovations(z, n, m, normals)
        real(dp), allocatable, intent(out) :: z(:,:)
        integer, intent(in) :: n
        integer, intent(in) :: m
        real(dp), optional, intent(in) :: normals(:,:)
        real(dp) :: u(2)
        integer :: i,j
        allocate(z(0,0))
        if (n < 1 .or. m < 1) return
        if (present(normals)) then
            if (any(shape(normals) /= [n,m])) return
            if (.not. all(ieee_is_finite(normals))) return
        end if
        deallocate(z)
        allocate(z(n,m))
        if (present(normals)) then
            z = normals
        else
            do j=1,m
                do i=1,n,2
                    call random_number(u)
                    u(1) = sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))
                    u(2) = 2.0_dp*acos(-1.0_dp)*u(2)
                    z(i,j) = u(1)*cos(u(2))
                    if (i < n) z(i+1,j) = u(1)*sin(u(2))
                end do
            end do
        end if
    end subroutine innovations

    function model_simulate(self, x0, t, npaths, normals) result(paths)
        class(diffusion_model), intent(in) :: self
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), optional, intent(in) :: normals(:,:)
        real(dp), allocatable :: paths(:,:), z(:,:)
        real(dp) :: m,s,dt,y
        integer :: i,j,n
        allocate(paths(0,0))
        if (.not. self%valid() .or. .not. valid_times(t) .or. .not. ieee_is_finite(x0)) return
        if (log_family(self%family) .and. x0 <= 0.0_dp) return
        n = size(t)
        call innovations(z,n-1,npaths,normals)
        if (size(z) == 0) return
        deallocate(paths)
        allocate(paths(n,npaths))
        paths(1,:) = x0
        do j=1,npaths
            do i=2,n
                dt = t(i)-t(i-1)
                call self%transition(paths(i-1,j),dt,m,s)
                y = m+s*z(i-1,j)
                if (log_family(self%family)) y = exp(y)
                paths(i,j) = y
            end do
        end do
    end function model_simulate

    pure subroutine brownian_bridge_moments(x0,x1,t0,t1,t,sigma,mean,variance)
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: x1
        real(dp), intent(in) :: t0
        real(dp), intent(in) :: t1
        real(dp), intent(in) :: t
        real(dp), intent(in) :: sigma
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: variance
        real(dp) :: a,b
        mean = quiet_nan(0.0_dp)
        variance = mean
        if (.not. all(ieee_is_finite([x0,x1,t0,t1,t,sigma]))) return
        if (t1 <= t0 .or. t < t0 .or. t > t1 .or. sigma < 0.0_dp) return
        a = (t-t0)/(t1-t0)
        b = (t1-t)/(t1-t0)
        mean = b*x0+a*x1
        variance = sigma**2*(t-t0)*b
    end subroutine brownian_bridge_moments

    function brownian_bridge_simulate(x0,x1,t,sigma,npaths,normals) result(paths)
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: x1
        real(dp), intent(in) :: t(:)
        real(dp), intent(in) :: sigma
        integer, intent(in) :: npaths
        real(dp), intent(in), optional :: normals(:,:)
        real(dp), allocatable :: paths(:,:), z(:,:)
        real(dp) :: m,s,v
        integer :: i,j,n
        allocate(paths(0,0))
        if (.not. valid_times(t) .or. .not. all(ieee_is_finite([x0,x1,sigma])) .or. sigma < 0.0_dp) return
        n = size(t)
        call innovations(z,n-1,npaths,normals)
        if (size(z) == 0) return
        deallocate(paths)
        allocate(paths(n,npaths))
        paths(1,:) = x0
        do i=2,n-1
            do j=1,npaths
                call brownian_bridge_moments(paths(i-1,j),x1,t(i-1),t(n),t(i),sigma,m,v)
                s = sqrt(v)
                paths(i,j) = m+s*z(i-1,j)
            end do
        end do
        paths(n,:) = x1
    end function brownian_bridge_simulate

    function euler_maruyama(x0,t,npaths,drift,volatility,normals) result(paths)
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        procedure(diffusion_coefficient) :: drift,volatility
        real(dp), intent(in), optional :: normals(:,:)
        real(dp), allocatable :: paths(:,:),z(:,:)
        real(dp) :: dt,x
        integer :: i,j,n
        allocate(paths(0,0))
        if (.not. valid_times(t) .or. .not. ieee_is_finite(x0)) return
        n = size(t)
        call innovations(z,n-1,npaths,normals)
        if (size(z) == 0) return
        deallocate(paths)
        allocate(paths(n,npaths))
        paths(1,:) = x0
        do j=1,npaths
            do i=2,n
                dt = t(i)-t(i-1)
                x = paths(i-1,j)
                paths(i,j) = x+drift(t(i-1),x)*dt+volatility(t(i-1),x)*sqrt(dt)*z(i-1,j)
            end do
        end do
    end function euler_maruyama

    ! Conditional Gaussian MLE on the level/log scale, profiling a and sigma
    ! in dY = (a-k*Y)dt + sigma*dW. The log-price Jacobian is included.
    function diffusion_fit(x,t,family,kappa_min,kappa_max) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: family
        real(dp), intent(in), optional :: kappa_min
        real(dp), intent(in), optional :: kappa_max
        type(diffusion_fit_results) :: fit
        integer, parameter :: ng = 128
        real(dp), parameter :: golden = (sqrt(5.0_dp)-1.0_dp)/2.0_dp
        real(dp), allocatable :: y(:),dt(:),g(:),v(:),d(:),r(:),w(:)
        real(dp) :: lo,hi,grid(0:ng),scores(0:ng),best,k,a,sig,aa,bb,c,e,fc,fe,f,ad,sd,jac
        integer :: i,j,n
        fit%message = 'invalid input'
        fit%loglike = quiet_nan(0.0_dp)
        fit%drift_intercept = fit%loglike
        if (family < diffusion_arithmetic .or. family > diffusion_schwartz) return
        if (size(x) /= size(t) .or. size(x) < 4 .or. .not. valid_times(t)) return
        if (.not. all(ieee_is_finite(x))) return
        y = x
        jac = 0.0_dp
        if (log_family(family)) then
            if (any(x <= 0.0_dp)) return
            y = log(x)
            jac = sum(y(2:))
        end if
        if (all(y == y(1))) then
            fit%message = 'constant observations; degenerate likelihood'
            return
        end if
        n = size(y)-1
        fit%ntrans = n
        dt = t(2:)-t(:n)
        allocate(g(n),v(n),d(n),r(n),w(n))
        k = 0.0_dp
        if (family == diffusion_ou .or. family == diffusion_schwartz) then
            lo = 1.0e-8_dp/maxval(dt)
            hi = 20.0_dp/minval(dt)
            if (present(kappa_min)) lo = kappa_min
            if (present(kappa_max)) hi = kappa_max
            if (.not. all(ieee_is_finite([lo,hi])) .or. lo <= 0.0_dp .or. hi <= lo) return
            do i=0,ng
                grid(i) = log(lo)+(log(hi)-log(lo))*real(i,dp)/ng
                scores(i) = profile(exp(grid(i)),ad,sd)
            end do
            j = minloc(scores,dim=1)-1
            best = scores(j)
            k = exp(grid(j))
            ! Refine each grid-local minimum, including an endpoint bracket.
            do i=0,ng
                if (i > 0) then
                    if (scores(i) > scores(i-1)) cycle
                end if
                if (i < ng) then
                    if (scores(i) > scores(i+1)) cycle
                end if
                aa = grid(max(0,i-1)); bb = grid(min(ng,i+1))
                c = bb-golden*(bb-aa); e = aa+golden*(bb-aa)
                fc = profile(exp(c),ad,sd); fe = profile(exp(e),ad,sd)
                do j=1,100
                    if (bb-aa < 1.0e-10_dp) exit
                    if (fc <= fe) then
                        bb = e; e = c; fe = fc; c = bb-golden*(bb-aa); fc = profile(exp(c),ad,sd)
                    else
                        aa = c; c = e; fc = fe; e = aa+golden*(bb-aa); fe = profile(exp(e),ad,sd)
                    end if
                end do
                f = profile(exp((aa+bb)/2.0_dp),ad,sd)
                if (f < best) then
                    k = exp((aa+bb)/2.0_dp)
                    best = f
                end if
            end do
            fit%at_boundary = abs(log(k)-log(lo)) < 1.0e-6_dp .or. abs(log(k)-log(hi)) < 1.0e-6_dp
        end if
        f = profile(k,a,sig)
        if (.not. ieee_is_finite(f) .or. f >= huge(1.0_dp) .or. sig <= 0.0_dp) then
            fit%message = 'degenerate or nonfinite likelihood'
            return
        end if
        fit%model = diffusion_model(family,a,sig,k)
        select case (family)
        case (diffusion_geometric)
            fit%model%mu = a+0.5_dp*sig**2
        case (diffusion_ou)
            fit%model%mu = a/k
        case (diffusion_schwartz)
            fit%model%mu = (a+0.5_dp*sig**2)/k
        end select
        if (.not. fit%model%valid()) return
        fit%drift_intercept = a
        fit%loglike = -f-jac
        fit%status = 0
        fit%message = 'ok'
        if (fit%at_boundary) fit%message = 'optimum at kappa search boundary'
    contains
        real(dp) function profile(k0,a0,s0) result(loss)
            real(dp), intent(in) :: k0
            real(dp), intent(out) :: a0
            real(dp), intent(out) :: s0
            real(dp) :: ss,ww
            fit%evaluations = fit%evaluations+1
            loss = huge(1.0_dp)
            a0 = 0.0_dp; s0 = 0.0_dp
            g = decay_integral(k0,dt)
            v = decay_integral(2.0_dp*k0,dt)
            if (any(v <= 0.0_dp) .or. .not. all(ieee_is_finite(v))) return
            where (k0*dt < 0.5_dp)
                d = y(2:)-y(:n)-expm1_safe(-k0*dt)*y(:n)
            elsewhere
                d = y(2:)-exp(-k0*dt)*y(:n)
            end where
            w = g/sqrt(v)
            r = d/sqrt(v)
            ww = dot_product(w,w)
            if (ww <= 0.0_dp .or. .not. ieee_is_finite(ww)) return
            a0 = dot_product(w,r)/ww
            r = r-a0*w
            ss = dot_product(r,r)/n
            if (ss <= 0.0_dp .or. .not. ieee_is_finite(ss)) return
            s0 = sqrt(ss)
            loss = 0.5_dp*(n*(log2pi+1.0_dp+log(ss))+sum(log(v)))
        end function profile
    end function diffusion_fit
end module statsmodels_diffusion
