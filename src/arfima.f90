! SPDX-License-Identifier: MIT
! Fractional integration and ARFIMA algorithms. Extends the existing
! statsmodels fractional lag-polynomial translation; independent estimators.
module statsmodels_arfima
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_negative_inf, ieee_positive_inf
    use statsmodels_lag_polynomials, only : lpol_fima, lpol_fiar
    use statsmodels_fft_filtertools, only : fft1d, nextpow2
    implicit none
    private
    integer, parameter :: dp=real64, max_n=1000000
    real(dp), parameter :: pi=acos(-1.0_dp), unit_poly(1)=[1.0_dp]
    integer, parameter, public :: arfima_success=0, arfima_invalid=1, arfima_numerical=3, arfima_budget=4
    type, public :: arfima_filter_results
        real(dp), allocatable :: values(:)
        integer :: status=arfima_invalid, nfft=0
    end type arfima_filter_results
    type, public :: arfima_forecast_results
        real(dp), allocatable :: forecast(:), innovations(:), impulse(:), variance(:), covariance(:,:)
        integer :: status=arfima_invalid
    end type arfima_forecast_results
    type, public :: fractional_periodogram_results
        real(dp), allocatable :: frequencies(:), log_power(:)
        integer :: status=arfima_invalid, nobs=0, nfft=0
    end type fractional_periodogram_results
    type, public :: long_memory_results
        real(dp) :: d=0.0_dp, stderr=-1.0_dp, asymptotic_stderr=-1.0_dp
        real(dp) :: intercept=0.0_dp, objective=0.0_dp, sigma2=0.0_dp, log_sigma2=0.0_dp
        real(dp) :: score=0.0_dp, curvature=0.0_dp
        integer :: nobs=0, m=0, status=arfima_invalid, iterations=0
        logical :: converged=.false., at_boundary=.false.
    end type long_memory_results
    public :: fractional_filter, fractional_difference, fractional_integrate, arfima_filter, arfima_simulate
    public :: arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, arfima_spectrum
    public :: fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit
contains
    ! Causal, zero-prehistory linear convolution; no circular aliasing.
    function convolve_prefix(x,w,method) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: w(:)
        character(len=*), intent(in) :: method
        type(arfima_filter_results) :: res
        complex(dp), allocatable :: a(:),b(:)
        real(dp) :: sx,sw,c,t,term,comp,scale_product
        integer :: n,k,j,nw,nf
        logical :: direct
        n=size(x); nw=size(w)
        if (n<1.or.n>max_n.or.nw<1.or.nw>n) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(w))) return
        select case(method)
        case('auto'); direct=int(n,int64)*int(nw,int64)<=262144_int64
        case('direct'); direct=.true.
        case('fft'); direct=.false.
        case default; return
        end select
        if (direct.and.int(n,int64)*int(nw,int64)>100000000_int64) then
            res%status=arfima_budget
            return
        end if
        allocate(res%values(n))
        sx=maxval(abs(x)); sw=maxval(abs(w))
        res%values=0.0_dp
        res%status=arfima_success
        if (sx==0.0_dp.or.sw==0.0_dp) return
        if (nw==1.and.w(1)==1.0_dp) then
            res%values=x
            return
        end if
        ! Scale the operands before summation/FFT. Restore the scales in an
        ! order that avoids unnecessary intermediate overflow for small output.
        if (direct) then
            do k=1,n
                c=0.0_dp; comp=0.0_dp
                do j=1,min(k,nw)
                    term=(w(j)/sw)*(x(k-j+1)/sx)-comp
                    t=c+term; comp=(t-c)-term; c=t
                end do
                res%values(k)=c
            end do
        else
            nf=nextpow2(n+nw-1)
            res%nfft=nf
            allocate(a(nf),b(nf))
            a=0.0_dp; b=0.0_dp
            a(:n)=cmplx(x/sx,0.0_dp,dp); b(:nw)=cmplx(w/sw,0.0_dp,dp)
            call fft1d(a,.false.); call fft1d(b,.false.)
            a=a*b
            call fft1d(a,.true.)
            res%values=real(a(:n),dp)
        end if
        scale_product=sx*sw
        if (ieee_is_finite(scale_product).and.scale_product>=tiny(1.0_dp)) then
            res%values=res%values*scale_product
        else if (sx>=sw) then
            res%values=(res%values*sw)*sx
        else
            res%values=(res%values*sx)*sw
        end if
        if (.not.all(ieee_is_finite(res%values))) then
            deallocate(res%values)
            res%status=arfima_numerical
        end if
    end function convolve_prefix

    function fractional_filter(x,d,method,max_lag) result(res)
        ! Apply (1-L)^d, with optional truncation at max_lag.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: max_lag
        type(arfima_filter_results) :: res
        real(dp), allocatable :: w(:)
        character(len=16) :: how
        integer :: nw,s,j
        nw=size(x)
        if (nw<1.or.nw>max_n.or..not.ieee_is_finite(d)) return
        if (present(max_lag)) then
            if (max_lag<0) return
            nw=min(nw-1,max_lag)+1
        end if
        how='auto'
        if (present(method)) how=method
        w=lpol_fiar(d,nw,s)
        if (s/=0) then
            res%status=s
            return
        end if
        ! Integer differences terminate; avoid unnecessary FFT roundoff.
        j=nw
        do while(j>1)
            if (w(j)/=0.0_dp) exit
            j=j-1
        end do
        res=convolve_prefix(x,w(:j),trim(how))
    end function fractional_filter

    function fractional_difference(x,d,method,max_lag) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: max_lag
        type(arfima_filter_results) :: res
        res=fractional_filter(x,d,method,max_lag)
    end function fractional_difference

    function fractional_integrate(x,d,method,max_lag) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: max_lag
        type(arfima_filter_results) :: res
        res=fractional_filter(x,-d,method,max_lag)
    end function fractional_integrate

    pure logical function valid_poly(a) result(ok)
        real(dp), intent(in) :: a(:)
        ok=.false.
        if (size(a)<1) return
        if (.not.all(ieee_is_finite(a))) return
        ok=abs(a(1))>=tiny(1.0_dp)
    end function valid_poly

    pure logical function stable_poly(a) result(ok)
        ! Schur reflection-coefficient step-down (polynomial lag zero first).
        real(dp), intent(in) :: a(:)
        real(dp) :: v(size(a)-1),b(size(a)-1),r,den
        integer :: k
        ok=.false.
        if (.not.valid_poly(a)) return
        v=-a(2:)/a(1)
        do k=size(v),1,-1
            r=v(k)
            if (.not.ieee_is_finite(r)) return
            if (abs(r)>=1.0_dp) return
            den=(1.0_dp-r)*(1.0_dp+r)
            b(:k)=v(:k)
            v(:k-1)=(b(:k-1)+r*b(k-1:1:-1))/den
        end do
        ok=.true.
    end function stable_poly

    function rational_filter(x,ar,ma) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: ar(:)
        real(dp), intent(in) :: ma(:)
        type(arfima_filter_results) :: res
        real(dp) :: v
        integer :: n,k,j
        n=size(x)
        if (n<1.or.n>max_n) return
        if (.not.valid_poly(ar).or..not.valid_poly(ma)) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(res%values(n))
        do k=1,n
            v=0.0_dp
            do j=1,min(k,size(ma))
                v=v+(ma(j)/ar(1))*x(k-j+1)
            end do
            do j=2,min(k,size(ar))
                v=v-(ar(j)/ar(1))*res%values(k-j+1)
            end do
            if (.not.ieee_is_finite(v)) then
                deallocate(res%values); res%status=arfima_numerical
                return
            end if
            res%values(k)=v
        end do
        res%status=arfima_success
    end function rational_filter

    function arfima_simulate(innovations,d,ar,ma,method) result(res)
        ! Caller supplies shocks, including any desired burn-in.
        real(dp), intent(in) :: innovations(:)
        real(dp), intent(in) :: d
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        character(len=*), intent(in), optional :: method
        type(arfima_filter_results) :: res, fr
        real(dp), allocatable :: a(:),b(:)
        a=unit_poly; b=unit_poly
        if (present(ar)) a=ar
        if (present(ma)) b=ma
        fr=rational_filter(innovations,a,b)
        if (fr%status/=arfima_success) then
            res%status=fr%status
            return
        end if
        res=fractional_integrate(fr%values,d,method)
    end function arfima_simulate

    function arfima_filter(x,d,ar,ma,method) result(res)
        ! Invert the model: e = AR(L)/MA(L) * (1-L)^d x.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        character(len=*), intent(in), optional :: method
        type(arfima_filter_results) :: res,fr
        real(dp), allocatable :: a(:),b(:)
        a=unit_poly; b=unit_poly
        if (present(ar)) a=ar
        if (present(ma)) b=ma
        fr=fractional_filter(x,d,method)
        if (fr%status/=arfima_success) then
            res%status=fr%status
            return
        end if
        res=rational_filter(fr%values,b,a)
        res%nfft=fr%nfft
    end function arfima_filter

    function arfima_impulse_response(d,n,ar,ma,method) result(res)
        real(dp), intent(in) :: d
        integer, intent(in) :: n
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        character(len=*), intent(in), optional :: method
        type(arfima_filter_results) :: res
        real(dp), allocatable :: e(:)
        if (n<1.or.n>max_n) return
        allocate(e(n)); e=0.0_dp; e(1)=1.0_dp
        res=arfima_simulate(e,d,ar,ma,method)
    end function arfima_impulse_response

    function arfima_forecast(x,d,steps,ar,ma,sigma2,method) result(res)
        ! Conditional forecasts assuming zero presample values and innovations.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d
        integer, intent(in) :: steps
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        real(dp), intent(in), optional :: sigma2
        character(len=*), intent(in), optional :: method
        type(arfima_forecast_results) :: res
        type(arfima_filter_results) :: e,y,h
        real(dp), allocatable :: shocks(:)
        real(dp) :: v
        integer :: n,i,j
        n=size(x); v=1.0_dp
        if (present(sigma2)) v=sigma2
        if (steps<1.or.steps>512.or.n<1.or.n>max_n-steps) return
        if (.not.ieee_is_finite(v).or.v<0.0_dp) return
        e=arfima_filter(x,d,ar,ma,method)
        if (e%status/=0) then
            res%status=e%status; return
        end if
        allocate(shocks(n+steps)); shocks(:n)=e%values; shocks(n+1:)=0.0_dp
        y=arfima_simulate(shocks,d,ar,ma,method)
        h=arfima_impulse_response(d,steps,ar,ma,method)
        if (y%status/=0.or.h%status/=0) then
            res%status=arfima_numerical; return
        end if
        res%forecast=y%values(n+1:); res%innovations=e%values; res%impulse=h%values
        allocate(res%variance(steps),res%covariance(steps,steps))
        ! Cov(i,j)=sum_{k=1}^{min(i,j)} psi(i-k) psi(j-k) sigma^2.
        ! Reuse diagonals of the covariance matrix, O(steps^2).
        do j=1,steps
            do i=1,j
                res%covariance(i,j)=v*h%values(i)*h%values(j)
                if (i>1) res%covariance(i,j)=res%covariance(i,j)+res%covariance(i-1,j-1)
                res%covariance(j,i)=res%covariance(i,j)
            end do
            res%variance(j)=res%covariance(j,j)
        end do
        res%status=arfima_success
        if (.not.all(ieee_is_finite(res%covariance))) res%status=arfima_numerical
    end function arfima_forecast

    function arfima_acovf(d,nlags,sigma2,status) result(values)
        ! Exact stationary ARFIMA(0,d,0) covariances at lags 0:nlags.
        real(dp), intent(in) :: d
        integer, intent(in) :: nlags
        real(dp), intent(in), optional :: sigma2
        integer, intent(out), optional :: status
        real(dp), allocatable :: values(:)
        real(dp) :: v
        integer :: k
        if (present(status)) status=arfima_invalid
        allocate(values(0))
        v=1.0_dp
        if (present(sigma2)) v=sigma2
        if (.not.ieee_is_finite(d).or..not.ieee_is_finite(v)) return
        if (abs(d)>=0.5_dp.or.v<0.0_dp.or.nlags<0.or.nlags>=max_n) return
        deallocate(values); allocate(values(nlags+1))
        values(1)=v*exp(log_gamma(1.0_dp-2.0_dp*d)-2.0_dp*log_gamma(1.0_dp-d))
        do k=1,nlags
            values(k+1)=values(k)*((real(k-1,dp)+d)/(real(k,dp)-d))
        end do
        if (present(status)) status=arfima_success
        if (.not.all(ieee_is_finite(values))) then
            deallocate(values); allocate(values(0))
            if (present(status)) status=arfima_numerical
        end if
    end function arfima_acovf

    function arfima_acf(d,nlags,status) result(values)
        real(dp), intent(in) :: d
        integer, intent(in) :: nlags
        integer, intent(out), optional :: status
        real(dp), allocatable :: values(:)
        integer :: s
        values=arfima_acovf(d,nlags,status=s)
        if (s==0) values=values/values(1)
        if (present(status)) status=s
    end function arfima_acf

    pure real(dp) function log_abs_poly(a,w) result(v)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: w
        complex(dp) :: z,s
        real(dp) :: scale_a
        integer :: j
        scale_a=maxval(abs(a)); z=cmplx(cos(w),-sin(w),dp)
        s=cmplx(a(size(a))/scale_a,0.0_dp,dp)
        do j=size(a)-1,1,-1
            s=s*z+a(j)/scale_a
        end do
        if (abs(s)==0.0_dp) then
            v=ieee_value(0.0_dp,ieee_negative_inf)
        else
            v=log(abs(s))+log(scale_a)
        end if
    end function log_abs_poly

    function arfima_spectrum(d,frequencies,ar,ma,sigma2,status) result(values)
        ! Spectral density per radian, integrating to the process variance.
        real(dp), intent(in) :: d
        real(dp), intent(in) :: frequencies(:)
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        real(dp), intent(in), optional :: sigma2
        integer, intent(out), optional :: status
        real(dp), allocatable :: values(:),a(:),b(:)
        real(dp) :: v,w,ls
        integer :: j
        allocate(values(0)); if (present(status)) status=arfima_invalid
        a=unit_poly; b=unit_poly; v=1.0_dp
        if (present(ar)) a=ar
        if (present(ma)) b=ma
        if (present(sigma2)) v=sigma2
        if (.not.ieee_is_finite(d).or..not.ieee_is_finite(v)) return
        if (abs(d)>=0.5_dp.or.v<0.0_dp) return
        if (.not.stable_poly(a).or..not.stable_poly(b)) return
        if (.not.all(ieee_is_finite(frequencies))) return
        if (any(abs(frequencies)>pi)) return
        deallocate(values); allocate(values(size(frequencies))); values=0.0_dp
        if (present(status)) status=arfima_success
        if (v==0.0_dp) return
        do j=1,size(frequencies)
            w=abs(frequencies(j))
            if (w==0.0_dp.and.d/=0.0_dp) then
                if (d>0.0_dp) values(j)=ieee_value(0.0_dp,ieee_positive_inf)
                cycle
            end if
            ls=log(v)-log(2.0_dp*pi)+2.0_dp*(log_abs_poly(b,w)-log_abs_poly(a,w))
            if (d/=0.0_dp) then
                if (w<1.0e-8_dp) then
                    ls=ls-2.0_dp*d*log(w)
                else
                    ls=ls-2.0_dp*d*log(2.0_dp*sin(w/2.0_dp))
                end if
            end if
            values(j)=exp(ls)
            if (.not.ieee_is_finite(values(j))) then
                if (present(status)) status=arfima_numerical
            end if
        end do
    end function arfima_spectrum

    function fractional_periodogram(x) result(res)
        ! Exact Fourier frequencies 2*pi*j/n, 1<=j< n/2 (exclude Nyquist).
        ! Bluestein chirp convolution for arbitrary n, radix-2 otherwise.
        real(dp), intent(in) :: x(:)
        type(fractional_periodogram_results) :: res
        complex(dp), allocatable :: a(:),b(:)
        real(dp), allocatable :: y(:)
        real(dp) :: scale_x,angle,mag
        integer :: n,m,j,k,nf
        integer(int64) :: jj,period
        n=size(x); res%nobs=n
        if (n<3.or.n>max_n.or..not.all(ieee_is_finite(x))) return
        scale_x=maxval(abs(x))
        if (scale_x==0.0_dp) return
        y=x/scale_x; y=y-sum(y)/real(n,dp)
        if (maxval(abs(y))==0.0_dp) return
        m=(n-1)/2
        if (iand(n,n-1)==0) then
            nf=n; allocate(a(n)); a=cmplx(y,0.0_dp,dp)
            call fft1d(a,.false.)
        else
            nf=nextpow2(2*n-1); allocate(a(nf),b(nf)); a=0.0_dp; b=0.0_dp
            period=2_int64*n
            do k=0,n-1
                jj=int(k,int64)*int(k,int64)
                angle=pi*real(modulo(jj,period),dp)/real(n,dp)
                b(k+1)=cmplx(cos(angle),sin(angle),dp)
                a(k+1)=y(k+1)*conjg(b(k+1))
                if (k>0) b(nf-k+1)=b(k+1)
            end do
            call fft1d(a,.false.); call fft1d(b,.false.)
            a=a*b; call fft1d(a,.true.)
            ! Final chirp is unit-modulus: unnecessary for powers.
        end if
        allocate(res%frequencies(m),res%log_power(m)); res%nfft=nf
        do j=1,m
            res%frequencies(j)=2.0_dp*pi*real(j,dp)/real(n,dp)
            mag=abs(a(j+1))
            if (mag==0.0_dp) then
                res%log_power(j)=ieee_value(0.0_dp,ieee_negative_inf)
            else
                res%log_power(j)=2.0_dp*log(mag)-log(real(n,dp))+2.0_dp*log(scale_x)
            end if
        end do
        res%status=arfima_success
    end function fractional_periodogram

    function gph_fit(x,m) result(res)
        ! Geweke-Porter-Hudak log-periodogram OLS; d is unconstrained.
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: m
        type(long_memory_results) :: res
        type(fractional_periodogram_results) :: p
        real(dp), allocatable :: z(:),y(:)
        real(dp) :: zb,yb,ss
        integer :: k
        res%nobs=size(x); p=fractional_periodogram(x)
        if (p%status/=0) return
        k=min(size(p%frequencies),int(sqrt(real(size(x),dp))))
        if (present(m)) k=m
        if (k<3.or.k>size(p%frequencies)) return
        if (.not.all(ieee_is_finite(p%log_power(:k)))) return
        res%m=k
        z=-2.0_dp*log(2.0_dp*sin(p%frequencies(:k)/2.0_dp)); y=p%log_power(:k)
        zb=sum(z)/k; yb=sum(y)/k
        z=z-zb; y=y-yb; ss=sum(z*z)
        res%d=sum(z*y)/ss; res%intercept=yb-res%d*zb
        res%objective=sum((y-res%d*z)**2)
        res%stderr=sqrt(res%objective/real(k-2,dp)/ss)
        res%asymptotic_stderr=pi/sqrt(6.0_dp*ss)
        res%status=arfima_success; res%converged=.true.
    end function gph_fit

    subroutine profile_value(logp,z,offset,d,value,score,curvature,logvar)
        ! Profile scale out of average exponential Whittle likelihood.
        real(dp), intent(in) :: logp(:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: offset(:)
        real(dp), intent(in) :: d
        real(dp), intent(out) :: value
        real(dp), intent(out) :: score
        real(dp), intent(out) :: curvature
        real(dp), intent(out) :: logvar
        real(dp) :: w(size(z)),a,s,mu,zb
        integer :: m
        m=size(z); zb=sum(z)/m
        w=logp-offset-d*z; a=maxval(w)
        w=exp(w-a); s=sum(w); w=w/s
        logvar=a+log(s/real(m,dp))
        mu=sum(w*z)
        value=logvar+sum(offset)/m+d*zb
        score=zb-mu; curvature=sum(w*(z-mu)**2)
    end subroutine profile_value

    function profile_fit(p,k,z,offset,bounds) result(res)
        type(fractional_periodogram_results), intent(in) :: p
        integer, intent(in) :: k
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: offset(:)
        real(dp), intent(in) :: bounds(2)
        type(long_memory_results) :: res
        real(dp) :: lo,hi,d,obj,score,curv,lv
        integer :: i
        res%nobs=p%nobs; res%m=k
        if (.not.all(ieee_is_finite(bounds))) return
        if (bounds(1)>=bounds(2).or.bounds(1)<=-0.5_dp.or.bounds(2)>=0.5_dp) return
        if (.not.any(ieee_is_finite(p%log_power(:k)))) return
        if (.not.all(ieee_is_finite(offset))) return
        lo=bounds(1); hi=bounds(2)
        call profile_value(p%log_power(:k),z,offset,lo,obj,score,curv,lv)
        d=lo
        if (score>=0.0_dp) then
            res%at_boundary=.true.
        else
            call profile_value(p%log_power(:k),z,offset,hi,obj,score,curv,lv)
            d=hi
            if (score<=0.0_dp) then
                res%at_boundary=.true.
            else
                do i=1,64
                    d=lo+(hi-lo)/2.0_dp
                    call profile_value(p%log_power(:k),z,offset,d,obj,score,curv,lv)
                    res%iterations=i
                    if (score>0.0_dp) then
                        hi=d
                    else
                        lo=d
                    end if
                    if (hi-lo<=2.0e-13_dp) exit
                end do
                d=lo+(hi-lo)/2.0_dp
            end if
        end if
        call profile_value(p%log_power(:k),z,offset,d,obj,score,curv,lv)
        if (.not.ieee_is_finite(obj).or..not.ieee_is_finite(score).or..not.ieee_is_finite(lv)) then
            res%status=arfima_numerical; return
        end if
        res%d=d; res%objective=obj; res%score=score; res%curvature=curv
        res%log_sigma2=lv; res%sigma2=exp(lv)
        if (.not.res%at_boundary.and.curv>0.0_dp) res%stderr=1.0_dp/sqrt(real(k,dp)*curv)
        res%status=arfima_success; res%converged=.true.
    end function profile_fit

    function local_whittle_fit(x,m,bounds) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: m
        real(dp), intent(in), optional :: bounds(2)
        type(long_memory_results) :: res
        type(fractional_periodogram_results) :: p
        real(dp), allocatable :: z(:),off(:)
        real(dp) :: lim(2)
        integer :: k
        res%nobs=size(x); p=fractional_periodogram(x)
        if (p%status/=0) return
        k=min(size(p%frequencies),int(sqrt(real(size(x),dp))))
        if (present(m)) k=m
        if (k<3.or.k>size(p%frequencies)) return
        lim=[-0.49_dp,0.49_dp]; if (present(bounds)) lim=bounds
        z=-2.0_dp*log(p%frequencies(:k)); allocate(off(k)); off=0.0_dp
        res=profile_fit(p,k,z,off,lim)
        if (res%status==0.and..not.res%at_boundary) res%asymptotic_stderr=0.5_dp/sqrt(real(k,dp))
    end function local_whittle_fit

    function arfima_whittle_fit(x,ar,ma,m,bounds) result(res)
        ! Parametric Whittle conditional on known, stationary/invertible ARMA.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: ar(:)
        real(dp), intent(in), optional :: ma(:)
        integer, intent(in), optional :: m
        real(dp), intent(in), optional :: bounds(2)
        type(long_memory_results) :: res
        type(fractional_periodogram_results) :: p
        real(dp), allocatable :: a(:),b(:),z(:),off(:)
        real(dp) :: lim(2)
        integer :: k,j
        res%nobs=size(x); a=unit_poly; b=unit_poly
        if (present(ar)) a=ar
        if (present(ma)) b=ma
        if (.not.stable_poly(a).or..not.stable_poly(b)) return
        p=fractional_periodogram(x)
        if (p%status/=0) return
        k=size(p%frequencies); if (present(m)) k=m
        if (k<3.or.k>size(p%frequencies)) return
        lim=[-0.49_dp,0.49_dp]; if (present(bounds)) lim=bounds
        z=-2.0_dp*log(2.0_dp*sin(p%frequencies(:k)/2.0_dp)); allocate(off(k))
        do j=1,k
            off(j)=2.0_dp*(log_abs_poly(b,p%frequencies(j))-log_abs_poly(a,p%frequencies(j)))
        end do
        res=profile_fit(p,k,z,off,lim)
    end function arfima_whittle_fit
end module statsmodels_arfima
