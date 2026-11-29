! SPDX-License-Identifier: MIT
program test_arfima
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : fractional_filter, fractional_difference, fractional_integrate, &
        arfima_filter, arfima_simulate, arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, &
        arfima_spectrum, fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, fractional_periodogram_results, long_memory_results, &
        arfima_success, arfima_invalid, arfima_budget
    implicit none
    integer, parameter :: dp=real64
    integer :: nf,nm,ne,i,u,checks,boundary_count
    real(dp) :: filter_error,moment_error,fit_error
    character(len=512) :: path
    path='test/fixtures/arfima_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nf,nm,ne
    checks=0; boundary_count=0; filter_error=0.0_dp; moment_error=0.0_dp; fit_error=0.0_dp
    do i=1,nf
        call filter_case(u)
    end do
    do i=1,nm
        call moment_case(u)
    end do
    do i=1,ne
        call fit_case(u)
    end do
    close(u)
    call edges()
    print *, 'PASS: filter cases=',nf,', moments/spectrum=',nm,', estimation=',ne,', checks=',checks
    print *, 'Boundary constrained Whittle fits=',boundary_count
    print *, 'Maximum vector-scaled filter discrepancy=',filter_error
    print *, 'Maximum element-scaled covariance and spectral discrepancy=',moment_error
    print *, 'Maximum scaled estimation discrepancy=',fit_error
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'Failed case ',i,': ',label
            error stop 'ARFIMA test failed'
        end if
        checks=checks+1
    end subroutine check
    subroutine compare(x,y,label,tol,maxerr,relative)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: maxerr
        logical, intent(in), optional :: relative
        real(dp) :: err
        call check(size(x)==size(y),'array shape')
        call check(all(ieee_is_finite(x)),'finite result')
        err=maxval(abs(x-y))/max(tiny(1.0_dp),maxval(abs(y)))
        if (present(relative)) then
            if (relative) err=maxval(abs(x-y)/max(tiny(1.0_dp),abs(y)))
        end if
        maxerr=max(maxerr,err)
        if (.not.(err<=tol)) then
            print *, 'Case=',i,' label=',label,' error=',err,' tolerance=',tol
            print *, 'Actual first=',x(:min(5,size(x)))
            print *, 'Expected first=',y(:min(5,size(y)))
            error stop 'Reference discrepancy'
        end if
        checks=checks+size(y)
    end subroutine compare
    subroutine filter_case(unit)
        integer, intent(in) :: unit
        integer :: n,p,q,h
        real(dp) :: d,v
        real(dp), allocatable :: ar(:),ma(:),x(:),y(:),trunc(:),sim(:),imp(:),future(:),cov(:,:)
        type(arfima_filter_results) :: r
        type(arfima_forecast_results) :: f
        read(unit,*) n,d,p,q,h,v
        allocate(ar(p),ma(q),x(n),y(n),trunc(n),sim(n),imp(h),future(h),cov(h,h))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) x
        read(unit,*) y
        read(unit,*) trunc
        read(unit,*) sim
        read(unit,*) imp
        read(unit,*) future
        read(unit,*) cov
        r=fractional_filter(x,d,'direct')
        call check(r%status==0,'direct filter status')
        call compare(r%values,y,'direct filter',1.0e-12_dp,filter_error)
        r=fractional_difference(x,d,'fft')
        call check(r%status==0,'FFT filter status')
        call compare(r%values,y,'FFT filter',1.0e-12_dp,filter_error)
        r=fractional_filter(x,d,max_lag=5)
        call check(r%status==0,'truncated filter status')
        call compare(r%values,trunc,'truncated filter',1.0e-12_dp,filter_error)
        r=arfima_simulate(x,d,ar,ma)
        call check(r%status==0,'simulate status')
        call compare(r%values,sim,'simulate',1.0e-12_dp,filter_error)
        r=arfima_filter(sim,d,ar,ma,'fft')
        call check(r%status==0,'inverse filter status')
        call compare(r%values,x,'inverse filter',2.0e-8_dp,filter_error)
        r=arfima_impulse_response(d,h,ar,ma)
        call check(r%status==0,'impulse status')
        call compare(r%values,imp,'impulse',1.0e-12_dp,filter_error)
        f=arfima_forecast(sim,d,h,ar,ma,v)
        call check(f%status==0,'forecast status')
        call compare(f%forecast,future,'forecast',1.0e-9_dp,filter_error)
        call compare(reshape(f%covariance,[h*h]),reshape(cov,[h*h]),'forecast covariance',1.0e-12_dp,filter_error)
    end subroutine filter_case
    subroutine moment_case(unit)
        integer, intent(in) :: unit
        integer :: n,p,q,k,s
        real(dp) :: d,v
        real(dp), allocatable :: ar(:),ma(:),w(:),ac(:),spec(:),r(:)
        read(unit,*) d,n,p,q,k,v
        allocate(ar(p),ma(q),w(k),ac(n+1),spec(k))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) w
        read(unit,*) ac
        read(unit,*) spec
        r=arfima_acovf(d,n,v,s)
        call check(s==0,'acovf status')
        call compare(r,ac,'acovf',2.0e-12_dp,moment_error,.true.)
        r=arfima_acf(d,n,s)
        call check(s==0,'acf status')
        call compare(r,ac/ac(1),'acf',2.0e-12_dp,moment_error,.true.)
        r=arfima_spectrum(d,w,ar,ma,v,s)
        call check(s==0,'spectrum status')
        call compare(r,spec,'spectrum',2.0e-12_dp,moment_error,.true.)
    end subroutine moment_case
    subroutine fit_case(unit)
        integer, intent(in) :: unit
        integer :: n,m,p,q,k
        real(dp), allocatable :: ar(:),ma(:),x(:),w(:),lp(:)
        real(dp) :: bounds(2),g(5),l(7),a(7)
        type(fractional_periodogram_results) :: per
        type(long_memory_results) :: fit
        read(unit,*) n,m,p,q,k
        allocate(ar(p),ma(q),x(n),w(k),lp(k))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) bounds
        read(unit,*) x
        read(unit,*) w
        read(unit,*) lp
        read(unit,*) g
        read(unit,*) l
        read(unit,*) a
        per=fractional_periodogram(x)
        call check(per%status==0,'periodogram status')
        call compare(per%frequencies,w,'frequencies',1.0e-14_dp,fit_error)
        call compare(per%log_power,lp,'log periodogram',1.0e-10_dp,fit_error)
        fit=gph_fit(x,m)
        call check(fit%status==0.and.fit%converged,'GPH status')
        call compare([fit%d,fit%intercept,fit%objective,fit%stderr,fit%asymptotic_stderr],g, &
            'GPH fit',1.0e-10_dp,fit_error)
        ! Compare scalar parameters separately so large log scale does not mask discrepancies.
        call scalar_fit(fit%d,g(1),'GPH d')
        call scalar_fit(fit%stderr,g(4),'GPH SE')
        fit=local_whittle_fit(x,m,bounds)
        call profile_check(fit,l,'local Whittle')
        fit=arfima_whittle_fit(x,ar,ma,bounds=bounds)
        call profile_check(fit,a,'parametric Whittle')
    end subroutine fit_case
    subroutine scalar_fit(v,ref,label)
        real(dp), intent(in) :: v
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=abs(v-ref)/max(1.0_dp,abs(ref))
        fit_error=max(fit_error,err)
        if (.not.(err<1.0e-10_dp)) then
            print *, label,v,ref,err
            error stop 'Fit scalar discrepancy'
        end if
        checks=checks+1
    end subroutine scalar_fit
    subroutine profile_check(fit,ref,label)
        type(long_memory_results), intent(in) :: fit
        real(dp), intent(in) :: ref(7)
        character(len=*), intent(in) :: label
        real(dp) :: v(6)
        integer :: j
        call check(fit%status==0.and.fit%converged,label//' convergence')
        call check(fit%at_boundary.eqv.(ref(7)>0.5_dp),label//' boundary')
        if (fit%at_boundary) boundary_count=boundary_count+1
        v=[fit%d,fit%objective,fit%score,fit%curvature,fit%log_sigma2,fit%stderr]
        do j=1,6
            call scalar_fit(v(j),ref(j),label)
        end do
    end subroutine profile_check
    subroutine edges()
        type(arfima_filter_results) :: r,f
        type(arfima_forecast_results) :: forecast
        type(long_memory_results) :: g
        type(fractional_periodogram_results) :: p
        real(dp), allocatable :: a(:),w(:),x(:)
        real(dp) :: nan
        integer :: s,j,n
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        a=[1.0_dp,2.0_dp,3.0_dp]
        r=fractional_difference(a,1.0_dp)
        call check(r%status==0.and.all(r%values==1.0_dp),'integer differencing')
        r=fractional_integrate(a,1.0_dp)
        call check(r%status==0.and.maxval(abs(r%values-[1.0_dp,3.0_dp,6.0_dp]))<1.0e-14_dp,'cumulative sum')
        r=fractional_filter(a,0.0_dp,'fft')
        call check(r%status==0.and.all(r%values==a),'zero exponent')
        r=fractional_filter(a,nan)
        call check(r%status==arfima_invalid,'NaN exponent')
        r=fractional_filter(a,0.4_dp,method='bad')
        call check(r%status==arfima_invalid,'invalid method')
        r=fractional_filter(a,0.4_dp,max_lag=-1)
        call check(r%status==arfima_invalid,'invalid lag')
        r=fractional_filter(a,0.4_dp,max_lag=0)
        call check(r%status==0.and.all(r%values==a),'lag zero only')
        w=arfima_acovf(0.5_dp,4,status=s)
        call check(s==arfima_invalid,'nonstationary covariance')
        w=arfima_spectrum(0.4_dp,[0.0_dp,0.1_dp],status=s)
        call check(s==0.and..not.ieee_is_finite(w(1)).and.w(1)>0,'positive d zero-frequency pole')
        w=arfima_spectrum(-0.4_dp,[0.0_dp,0.1_dp],status=s)
        call check(s==0.and.w(1)==0.0_dp,'negative d zero-frequency zero')
        w=arfima_spectrum(0.0_dp,[0.0_dp],ar=[1.0_dp,-1.0_dp],status=s)
        call check(s==arfima_invalid,'unstable spectrum')
        g=local_whittle_fit([1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp])
        call check(g%status==arfima_invalid,'constant series')
        g=arfima_whittle_fit([(sin(real(j,dp)),j=1,20)],ar=[1.0_dp,1.2_dp])
        call check(g%status==arfima_invalid,'unstable AR polynomial')
        g=local_whittle_fit([(sin(real(j,dp)),j=1,20)],m=8,bounds=[-0.5_dp,0.5_dp])
        call check(g%status==arfima_invalid,'invalid bounds')
        forecast=arfima_forecast(a,0.0_dp,1,sigma2=0.0_dp)
        call check(forecast%status==0.and.all(forecast%forecast==0.0_dp).and. &
            all(forecast%variance==0.0_dp),'white noise forecast')
        n=100003
        allocate(x(n)); x=[(sin(0.17_dp*real(j,dp))+cos(0.07_dp*real(j,dp)),j=1,n)]
        r=fractional_integrate(x,0.35_dp)
        call check(r%status==0.and.r%nfft>=2*n-1,'large FFT integration')
        f=fractional_difference(r%values,0.35_dp)
        call check(f%status==0,'large FFT differencing')
        call check(maxval(abs(f%values-x))<5.0e-11_dp,'large reconstruction')
        r=fractional_filter(x,0.4_dp,'direct')
        call check(r%status==arfima_budget,'direct budget')
        p=fractional_periodogram(x)
        call check(p%status==0.and.size(p%frequencies)==(n-1)/2,'large prime-length FFT')
        g=local_whittle_fit(x,m=100)
        call check(g%status==0,'large local Whittle')
    end subroutine edges
end program test_arfima
