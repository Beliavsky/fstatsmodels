! SPDX-License-Identifier: MIT
! Independent implementation of CIR and Heston models, motivated by
! statsmodels.sandbox.tsa.diffusion2 (Heston, CIRSubordinatedBrownian).
module statsmodels_stochastic_volatility
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, negative_infinity, positive_infinity, expm1_safe
    use scifort_incomplete_gamma, only : log_gamma_kernel, log_gammainc, log_gammaincc
    use statsmodels_jump_diffusion, only : poisson_random
    implicit none
    private
    integer, parameter :: dp=real64, max_index=5000000, max_terms=100000
    real(dp), parameter :: pi=acos(-1.0_dp), max_half_nc=1.0e6_dp
    public :: cir_model, cir_fit, cir_fit_results, heston_model, cir_subordinated_brownian
    public :: nc_chisquare_pdf, nc_chisquare_logpdf, nc_chisquare_cdf, nc_chisquare_sf
    public :: nc_chisquare_logcdf, nc_chisquare_logsf, nc_chisquare_random
    type :: cir_model
        real(dp) :: kappa=1.0_dp, theta=1.0_dp, sigma=0.5_dp
    contains
        procedure :: valid => cir_valid
        procedure :: moments => cir_moments
        procedure :: logpdf => cir_logpdf
        procedure :: pdf => cir_pdf
        procedure :: cdf => cir_cdf
        procedure :: sf => cir_sf
        procedure :: logcdf => cir_logcdf
        procedure :: logsf => cir_logsf
        procedure :: draw => cir_draw
        procedure :: simulate => cir_simulate
        procedure :: loglike => cir_loglike
    end type
    type :: cir_fit_results
        type(cir_model) :: model
        real(dp) :: loglike=0.0_dp
        integer :: status=1, iterations=0, evaluations=0, ntrans=0
        logical :: converged=.false., at_boundary=.false.
        character(:), allocatable :: message
    end type
    type :: heston_model
        type(cir_model) :: variance
        real(dp) :: mu=0.0_dp, rho=0.0_dp
    contains
        procedure :: valid => heston_valid
        procedure :: cf => heston_cf
        procedure :: simulate => heston_simulate
    end type
contains
    pure logical function nc_valid(df,nc) result(ok)
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        ok = all(ieee_is_finite([df,nc])) .and. df/2.0_dp>0.0_dp .and. nc>=0.0_dp .and. nc/2.0_dp<=max_half_nc
    end function

    ! Log of a Poisson-weighted central chi-square density or tail.
    pure real(dp) function log_term(j,a,y,lam,mode) result(v)
        integer, intent(in) :: j
        real(dp), intent(in) :: a
        real(dp), intent(in) :: y
        real(dp), intent(in) :: lam
        integer, intent(in) :: mode ! 0 density, 1 lower, 2 upper
        real(dp) :: shape,w
        shape = a+real(j,dp)
        w = 0.0_dp
        if (lam>0.0_dp) then
            w = -lam
            if (j>0) w=log_gamma_kernel(real(j,dp),lam)
        end if
        select case(mode)
        case(0)
            v = w+log_gamma_kernel(shape,y)+log(shape)-log(y)-log(2.0_dp)
        case(1)
            v = w+log_gammainc(shape,y)
        case default
            v = w+log_gammaincc(shape,y)
        end select
    end function

    ! Locate the peak of the positive Poisson mixture, then sum outward.
    ! For the density the consecutive term ratio is analytic. The tail
    ! terms use gamma log probabilities to avoid cancellation in either tail.
    pure real(dp) function nc_logsum(x,df,nc,mode) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        integer, intent(in) :: mode
        real(dp) :: a,y,lam,lmax,l,s,root,rat,term
        integer :: j,j0,lo,hi,mid,k,sgn
        v = quiet_nan(0.0_dp)
        if (.not. nc_valid(df,nc) .or. ieee_is_nan(x)) return
        if (x<=0.0_dp) then
            v = negative_infinity(0.0_dp)
            if (mode==2) v=0.0_dp
            if (mode==0 .and. x==0.0_dp) then
                if (df<2.0_dp) v=positive_infinity(0.0_dp)
                if (df==2.0_dp) v=-nc/2.0_dp-log(2.0_dp)
            end if
            return
        end if
        if (.not. ieee_is_finite(x)) then
            v = negative_infinity(0.0_dp)
            if (mode==1) v=0.0_dp
            return
        end if
        a=df/2.0_dp; y=x/2.0_dp; lam=nc/2.0_dp
        if (a<=0.0_dp .or. y<=0.0_dp) return
        if (lam==0.0_dp) then
            v=log_term(0,a,y,lam,mode)
            return
        end if
        if (mode==0) then
            ! Solve j*(a+j-1)<=lambda*y for the modal index.
            root=sqrt(lam)*sqrt(y)
            if (root>real(max_index,dp)+a) return
            if (a==1.0_dp) then
                ! root already equals sqrt(lambda*y).
            else if (a>1.0_dp) then
                root=2.0_dp*root*(root/(sqrt((a-1.0_dp)**2+4.0_dp*root**2)+a-1.0_dp))
                ! The root above is stable for large a (unless root underflows).
                if (lam*y==0.0_dp) root=0.0_dp
            else
                root=(1.0_dp-a+sqrt((a-1.0_dp)**2+4.0_dp*root**2))/2.0_dp
            end if
            if (.not. ieee_is_finite(root) .or. root>real(max_index,dp)) return
            j0=max(0,floor(root))
        else
            lo=0; hi=max(1,int(lam)+1)
            do
                if (log_term(hi,a,y,lam,mode)<=log_term(hi-1,a,y,lam,mode)) exit
                if (hi>=max_index) return
                hi=min(max_index,2*hi)
            end do
            do while (hi-lo>0)
                mid=lo+(hi-lo)/2
                if (log_term(mid+1,a,y,lam,mode)>log_term(mid,a,y,lam,mode)) then
                    lo=mid+1
                else
                    hi=mid
                end if
            end do
            j0=lo
        end if
        lmax=log_term(j0,a,y,lam,mode)
        if (.not. ieee_is_finite(lmax)) then
            v=lmax
            return
        end if
        s=1.0_dp
        do sgn=-1,1,2
            term=1.0_dp
            do k=1,max_terms
                j=j0+sgn*k
                if (j<0) exit
                if (j>max_index) return
                if (mode==0) then
                    if (sgn==1) then
                        rat=(lam/real(j,dp))*(y/(a+real(j-1,dp)))
                    else
                        rat=(real(j+1,dp)/lam)*((a+real(j,dp))/y)
                    end if
                    if (.not. ieee_is_finite(rat) .or. rat==0.0_dp) then
                        ! Avoid overflow/underflow of intermediate factors.
                        if (sgn==1) then
                            rat=exp(log(lam)+log(y)-log(real(j,dp))-log(a+real(j-1,dp)))
                        else
                            rat=exp(log(real(j+1,dp))+log(a+real(j,dp))-log(lam)-log(y))
                        end if
                    end if
                    term=term*rat
                else
                    l=log_term(j,a,y,lam,mode)-lmax
                    term=exp(l)
                end if
                if (.not. ieee_is_finite(term)) return
                s=s+term
                if (term<=1.0e-19_dp*s) exit
            end do
            if (k>max_terms) return
        end do
        v=lmax+log(s)
        if (mode/=0) v=min(0.0_dp,v)
    end function

    pure elemental real(dp) function nc_chisquare_logpdf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=nc_logsum(x,df,nc,0)
    end function
    pure elemental real(dp) function nc_chisquare_pdf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=exp(nc_logsum(x,df,nc,0))
    end function
    pure elemental real(dp) function nc_chisquare_logcdf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=nc_logsum(x,df,nc,1)
    end function
    pure elemental real(dp) function nc_chisquare_logsf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=nc_logsum(x,df,nc,2)
    end function
    pure elemental real(dp) function nc_chisquare_cdf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=exp(nc_logsum(x,df,nc,1))
    end function
    pure elemental real(dp) function nc_chisquare_sf(x,df,nc) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        v=exp(nc_logsum(x,df,nc,2))
    end function

    real(dp) function normal_draw() result(z)
        real(dp) :: u(2)
        call random_number(u)
        z=sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))*cos(2.0_dp*pi*u(2))
    end function
    recursive real(dp) function gamma_draw(shape) result(g)
        real(dp), intent(in) :: shape
        real(dp) :: u,z,d,c,v
        if (shape<1.0_dp) then
            call random_number(u)
            g=gamma_draw(shape+1.0_dp)*exp(log(max(u,tiny(1.0_dp)))/shape)
            return
        end if
        d=shape-1.0_dp/3.0_dp; c=1.0_dp/sqrt(9.0_dp*d)
        do
            z=normal_draw(); v=1.0_dp+c*z
            if (v<=0.0_dp) cycle
            v=v**3
            call random_number(u)
            if (u<1.0_dp-0.0331_dp*z**4) exit
            if (log(max(u,tiny(1.0_dp)))<0.5_dp*z*z+d*(1.0_dp-v+log(v))) exit
        end do
        g=d*v
    end function
    real(dp) function nc_chisquare_random(df,nc) result(v)
        real(dp), intent(in) :: df
        real(dp), intent(in) :: nc
        real(dp) :: lam
        integer :: n,j,i,k
        v=quiet_nan(0.0_dp)
        if (.not. nc_valid(df,nc)) return
        ! Split a large Poisson mean to respect the existing sampler's range.
        lam=nc/2.0_dp; n=max(1,ceiling(lam/10000.0_dp)); j=0
        do i=1,n
            k=poisson_random(lam/real(n,dp))
            if (k<0) return
            j=j+k
        end do
        v=2.0_dp*gamma_draw(df/2.0_dp+real(j,dp))
    end function

    pure logical function cir_valid(self) result(ok)
        class(cir_model), intent(in) :: self
        ok=all(ieee_is_finite([self%kappa,self%theta,self%sigma])) .and. &
            min(self%kappa,self%theta,self%sigma)>0.0_dp
    end function
    pure subroutine cir_parameters(self,x,dt,c,df,nc,ok)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: c
        real(dp), intent(out) :: df
        real(dp), intent(out) :: nc
        logical, intent(out) :: ok
        real(dp) :: e,q
        ok=.false.
        c=0.0_dp; df=0.0_dp; nc=0.0_dp
        if (.not. self%valid() .or. .not. all(ieee_is_finite([x,dt]))) return
        if (x<0.0_dp .or. dt<=0.0_dp) return
        q=-expm1_safe(-self%kappa*dt); e=exp(-self%kappa*dt)
        c=self%sigma**2*q/(4.0_dp*self%kappa)
        df=4.0_dp*self%kappa*self%theta/self%sigma**2
        if (c<=0.0_dp .or. .not. ieee_is_finite(c)) return
        nc=x*e/c
        ok=nc_valid(df,nc)
    end subroutine
    pure function cir_moments(self,x,dt) result(m)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: m(2),q,e
        m=quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. all(ieee_is_finite([x,dt]))) return
        if (x<0.0_dp .or. dt<0.0_dp) return
        q=-expm1_safe(-self%kappa*dt); e=exp(-self%kappa*dt)
        m=[x*e+self%theta*q,self%sigma**2*q/self%kappa*(x*e+0.5_dp*self%theta*q)]
    end function
    pure elemental real(dp) function cir_logpdf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: c,df,nc
        logical :: ok
        call cir_parameters(self,x,dt,c,df,nc,ok)
        v=quiet_nan(0.0_dp)
        if (ok) v=nc_chisquare_logpdf(y/c,df,nc)-log(c)
    end function
    pure elemental real(dp) function cir_pdf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        v=exp(self%logpdf(y,x,dt))
    end function
    pure elemental real(dp) function cir_logcdf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: c,df,nc
        logical :: ok
        call cir_parameters(self,x,dt,c,df,nc,ok)
        v=quiet_nan(0.0_dp)
        if (ok) v=nc_chisquare_logcdf(y/c,df,nc)
    end function
    pure elemental real(dp) function cir_logsf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: c,df,nc
        logical :: ok
        call cir_parameters(self,x,dt,c,df,nc,ok)
        v=quiet_nan(0.0_dp)
        if (ok) v=nc_chisquare_logsf(y/c,df,nc)
    end function
    pure elemental real(dp) function cir_cdf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        v=exp(self%logcdf(y,x,dt))
    end function
    pure elemental real(dp) function cir_sf(self,y,x,dt) result(v)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: y
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        v=exp(self%logsf(y,x,dt))
    end function
    real(dp) function cir_draw(self,x,dt) result(y)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: dt
        real(dp) :: c,df,nc
        logical :: ok
        y=quiet_nan(0.0_dp)
        if (dt==0.0_dp .and. self%valid() .and. ieee_is_finite(x) .and. x>=0.0_dp) then
            y=x
            return
        end if
        call cir_parameters(self,x,dt,c,df,nc,ok)
        if (ok) y=c*nc_chisquare_random(df,nc)
    end function
    pure logical function valid_grid(t) result(ok)
        real(dp), intent(in) :: t(:)
        integer :: n
        n=size(t)
        ok=n>=1 .and. all(ieee_is_finite(t))
        if (ok .and. n>1) ok=all(t(2:)>t(:n-1)) .and. all(ieee_is_finite(t(2:)-t(:n-1)))
    end function
    function cir_simulate(self,x0,t,npaths) result(x)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), allocatable :: x(:,:)
        integer :: i,j
        allocate(x(size(t),max(0,npaths)))
        x=quiet_nan(0.0_dp)
        if (.not. self%valid() .or. .not. valid_grid(t) .or. .not. ieee_is_finite(x0) .or. x0<0.0_dp) return
        x(1,:)=x0
        do j=1,npaths
            do i=2,size(t)
                x(i,j)=self%draw(x(i-1,j),t(i)-t(i-1))
            end do
        end do
    end function
    pure real(dp) function cir_loglike(self,x,t) result(l)
        class(cir_model), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        integer :: i
        l=quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=size(t) .or. size(x)<2 .or. .not. valid_grid(t)) return
        if (.not. all(ieee_is_finite(x)) .or. any(x<0.0_dp)) return
        l=0.0_dp
        do i=2,size(t)
            l=l+self%logpdf(x(i),x(i-1),t(i)-t(i-1))
        end do
    end function

    pure logical function heston_valid(self) result(ok)
        class(heston_model), intent(in) :: self
        ok=self%variance%valid() .and. all(ieee_is_finite([self%mu,self%rho])) .and. abs(self%rho)<=1.0_dp
    end function
    ! Characteristic function of log-price INCREMENT under dS/S=mu*dt+sqrt(V)*dW.
    ! Stable little-trap representation (positive-real-part discriminant).
    pure elemental complex(dp) function heston_cf(self,u,v0,dt) result(v)
        class(heston_model), intent(in) :: self
        real(dp), intent(in) :: u
        real(dp), intent(in) :: v0
        real(dp), intent(in) :: dt
        complex(dp), parameter :: ii=(0.0_dp,1.0_dp)
        complex(dp) :: b,d,g,e,c,h,delta,one_minus_e,denom
        real(dp) :: k,th,s,r
        v=cmplx(quiet_nan(0.0_dp),quiet_nan(0.0_dp),dp)
        if (.not. self%valid() .or. .not. all(ieee_is_finite([u,v0,dt]))) return
        if (v0<0.0_dp .or. dt<0.0_dp) return
        if (dt==0.0_dp .or. u==0.0_dp) then
            v=1.0_dp
            return
        end if
        k=self%variance%kappa; th=self%variance%theta; s=self%variance%sigma; r=self%rho
        b=k-ii*r*s*u
        d=sqrt(b*b+s*s*(u*u+ii*u))
        ! b-d evaluated without cancellation in the small-vol-of-vol limit.
        delta=-s*s*(u*u+ii*u)/(b+d)
        g=delta/(b+d); e=exp(-d*dt)
        ! Complex expm1 series in the small argument regime.
        h=d*dt
        one_minus_e=1.0_dp-e
        if (abs(h)<1.0e-4_dp) one_minus_e=h*(1.0_dp-h*(0.5_dp-h*(1.0_dp/6.0_dp-h/24.0_dp)))
        denom=1.0_dp-g*e
        h=g*one_minus_e/(1.0_dp-g)
        c=log(1.0_dp+h)
        if (abs(h)<1.0e-4_dp) c=h*(1.0_dp-h*(0.5_dp-h*(1.0_dp/3.0_dp-h/4.0_dp)))
        c=ii*u*self%mu*dt+k*th/s**2*(delta*dt-2.0_dp*c)
        h=delta/s**2*one_minus_e/denom
        v=exp(c+h*v0)
    end function

    ! Exact variance marginal plus trapezoidal integrated variance. The
    ! correlated integral is obtained from the CIR SDE identity, not an
    ! independent Brownian draw. Price paths are approximate, not exact.
    subroutine heston_simulate(self,x0,v0,t,npaths,x,v,substeps)
        class(heston_model), intent(in) :: self
        real(dp), intent(in) :: x0 ! initial log price
        real(dp), intent(in) :: v0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), allocatable, intent(out) :: x(:,:)
        real(dp), allocatable, intent(out) :: v(:,:)
        integer, intent(in), optional :: substeps
        real(dp) :: dt,a,b,iv,ret,k,th,s,r
        integer :: i,j,l,m
        allocate(x(size(t),max(0,npaths)),v(size(t),max(0,npaths)))
        x=quiet_nan(0.0_dp); v=x
        m=1
        if (present(substeps)) m=substeps
        if (m<1 .or. .not. self%valid() .or. .not. valid_grid(t)) return
        if (.not. all(ieee_is_finite([x0,v0])) .or. v0<0.0_dp) return
        k=self%variance%kappa; th=self%variance%theta; s=self%variance%sigma; r=self%rho
        x(1,:)=x0; v(1,:)=v0
        do j=1,npaths
            do i=2,size(t)
                dt=(t(i)-t(i-1))/real(m,dp)
                a=v(i-1,j); ret=x(i-1,j)
                do l=1,m
                    b=self%variance%draw(a,dt)
                    iv=0.5_dp*(a+b)*dt
                    ret=ret+self%mu*dt-0.5_dp*iv+r/s*(b-a-k*(th*dt-iv)) &
                        +sqrt(max(0.0_dp,1.0_dp-r*r)*iv)*normal_draw()
                    a=b
                end do
                x(i,j)=ret; v(i,j)=a
            end do
        end do
    end subroutine

    ! Time change by the approximate integrated CIR process. Independent
    ! Brownian clock innovations; exact CIR endpoints, trapezoidal clock.
    subroutine cir_subordinated_brownian(model,mu,sigma,x0,v0,t,npaths,x,tau,v,substeps)
        type(cir_model), intent(in) :: model
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: sigma
        real(dp), intent(in) :: x0
        real(dp), intent(in) :: v0
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: npaths
        real(dp), allocatable, intent(out) :: x(:,:)
        real(dp), allocatable, intent(out) :: tau(:,:)
        real(dp), allocatable, intent(out) :: v(:,:)
        integer, intent(in), optional :: substeps
        real(dp) :: a,b,iv,dt,total
        integer :: i,j,l,m
        allocate(x(size(t),max(0,npaths)),tau(size(t),max(0,npaths)),v(size(t),max(0,npaths)))
        x=quiet_nan(0.0_dp); tau=x; v=x
        m=1
        if (present(substeps)) m=substeps
        if (m<1 .or. .not. model%valid() .or. .not. valid_grid(t)) return
        if (.not. all(ieee_is_finite([mu,sigma,x0,v0])) .or. sigma<0.0_dp .or. v0<0.0_dp) return
        x(1,:)=x0; tau(1,:)=0.0_dp; v(1,:)=v0
        do j=1,npaths
            do i=2,size(t)
                dt=(t(i)-t(i-1))/real(m,dp)
                a=v(i-1,j); total=0.0_dp
                do l=1,m
                    b=model%draw(a,dt); iv=0.5_dp*(a+b)*dt
                    total=total+iv; a=b
                end do
                v(i,j)=a; tau(i,j)=tau(i-1,j)+total
                x(i,j)=x(i-1,j)+mu*total+sigma*sqrt(total)*normal_draw()
            end do
        end do
    end subroutine

    function cir_fit(x,t,start,free,lower,upper,max_iter,tol) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: t(:)
        type(cir_model), intent(in) :: start
        logical, intent(in), optional :: free(3)
        real(dp), intent(in), optional :: lower(3)
        real(dp), intent(in), optional :: upper(3)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(cir_fit_results) :: fit
        real(dp) :: p(3),lo(3),hi(3),zlo(3),zhi(3),eps,bestval
        real(dp), allocatable :: simplex(:,:),f(:),center(:),r(:),e(:),c(:),tmp(:),dt(:)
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
        if (any(dt <= 0.0_dp) .or. .not. all(ieee_is_finite(dt))) return
        active = .true.
        if (present(free)) active = free
        if (x(1)<0.0_dp .or. any(x(2:)<=0.0_dp)) return
        p = [start%kappa,start%theta,start%sigma]
        m = 0
        do i=1,3
            if (.not. active(i)) cycle
            if (p(i) <= 0.0_dp) return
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
        lo = p*exp(-5.0_dp)
        hi = p*exp(5.0_dp)
        if (present(lower)) lo = lower
        if (present(upper)) hi = upper
        zlo = 0.0_dp
        zhi = 0.0_dp
        do j=1,m
            i = idx(j)
            if (.not. ieee_is_finite(lo(i)) .or. .not. ieee_is_finite(hi(i))) return
            if (lo(i) >= hi(i) .or. p(i) < lo(i) .or. p(i) > hi(i)) return
            if (lo(i) <= 0.0_dp) return
            zlo(j) = log(lo(i))-log(p(i))
            zhi(j) = log(hi(i))-log(p(i))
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
            type(cir_model) :: model
            real(dp) :: pp(3)
            integer :: jj,ii
            pp = p
            do jj=1,m
                ii = idx(jj)
                pp(ii) = max(lo(ii),min(hi(ii),exp(log(p(ii))+z(jj))))
            end do
            model = cir_model(pp(1),pp(2),pp(3))
        end function decode
        real(dp) function objective(z) result(v)
            real(dp), intent(in) :: z(:)
            type(cir_model) :: model
            real(dp) :: l
            integer :: jj
            fit%evaluations = fit%evaluations+1
            model = decode(z)
            v = 0.0_dp
            do jj=1,n
                l = model%logpdf(x(jj+1),x(jj),dt(jj))
                if (.not. ieee_is_finite(l)) then
                    v = huge(0.0_dp)
                    return
                end if
                v = v-l/real(n,dp)
            end do
            if (.not. ieee_is_finite(v)) v = huge(0.0_dp)
        end function objective
    end function cir_fit
end module statsmodels_stochastic_volatility
