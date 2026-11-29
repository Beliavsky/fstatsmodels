program test_jump_diffusion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : merton_jump_model, merton_jump_fit, merton_jump_results, &
        compound_poisson_simulate, compound_poisson_cumulants, compound_poisson_cf, poisson_random
    implicit none
    integer, parameter :: dp=real64, nsim=80000
    type(merton_jump_model) :: model,start,invalid
    type(merton_jump_results) :: fit
    real(dp) :: p(5),d,r,u,expected(11),actual(11),maxerr,fiterr,m,v,lo(5),hi(5),bp(5),ll
    real(dp) :: c(4),rates(7),grid(3)
    real(dp), allocatable :: x(:),t(:),paths(:,:),inc(:),inc2(:)
    integer, allocatable :: counts(:,:),seed(:)
    integer :: unit,i,j,k,n,ne,nf,mask(5),sn,checks
    complex(dp) :: cf,refcf
    logical :: active(5)
    character(1024) :: filename
    filename='test/fixtures/jump_diffusion_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ne,nf
    maxerr=0.0_dp; fiterr=0.0_dp; checks=0
    do i=1,ne
        read(unit,*) p,d,r,u,expected
        model=merton_jump_model(p(1),p(2),p(3),p(4),p(5))
        actual(1:3)=[model%logpdf(r,d),model%logcdf(r,d),model%logsf(r,d)]
        actual(4:7)=model%cumulants(d)
        call model%price_moments(1.0_dp,d,actual(8),actual(9))
        cf=model%cf(u,d)
        actual(10:11)=[real(cf,dp),aimag(cf)]
        do j=1,size(actual)
            call compare(actual(j),expected(j),4.0e-9_dp,maxerr,'transition')
        end do
        call compare(model%cdf(r,d)+model%sf(r,d),1.0_dp,1.0e-13_dp,maxerr,'CDF complement')
        call compare(model%pdf(r,d),exp(expected(1)),4.0e-9_dp,maxerr,'PDF')
    end do
    do i=1,nf
        read(unit,*) n
        read(unit,*) p
        read(unit,*) mask
        read(unit,*) lo
        read(unit,*) hi
        read(unit,*) bp
        read(unit,*) ll
        allocate(t(n+1),x(n+1))
        read(unit,*) t
        read(unit,*) x
        start=merton_jump_model(p(1),p(2),p(3),p(4),p(5))
        active=mask/=0
        fit=merton_jump_fit(x,t,start,free=active,lower=lo,upper=hi,tol=1.0e-8_dp,max_iter=2500)
        if(fit%status /= 0 .or. .not.fit%converged) then
            print *, 'fit case/status',i,fit%status,fit%message,fit%iterations
            error stop 'fit not converged'
        end if
        model=fit%model
        p=[model%drift,model%sigma,model%rate,model%jump_mean,model%jump_sd]
        do j=1,5
            call compare(p(j),bp(j),2.0e-5_dp,fiterr,'MLE parameter')
        end do
        call compare(fit%loglike,ll,2.0e-9_dp,fiterr,'MLE likelihood')
        call compare(fit%loglike,model%loglike(x,t),2.0e-12_dp,fiterr,'model likelihood')
        print '(a,i0,a,i0,a,es12.4)', 'Fit ',i,', evals=',fit%evaluations,', loglike=',fit%loglike
        deallocate(t,x)
    end do
    close(unit)
    call random_seed(size=sn)
    allocate(seed(sn)); seed=57391; call random_seed(put=seed)
    ! Exact Poisson random variates across inversion and transformed rejection.
    rates=[0.0_dp,0.04_dp,4.0_dp,29.99_dp,30.0_dp,1000.0_dp,10000.0_dp]
    do i=1,size(rates)
        d=rates(i); m=0.0_dp; v=0.0_dp
        do j=1,nsim
            k=poisson_random(d)
            if(k<0) error stop 'negative count'
            m=m+real(k,dp); v=v+(real(k,dp)-d)**2
        end do
        m=m/nsim; v=v/nsim
        if(d==0.0_dp) then
            if(m/=0.0_dp.or.v/=0.0_dp) error stop 'zero rate'
        else
            if(abs(m-d)>6.0_dp*sqrt(d/nsim)) error stop 'Poisson mean'
            if(abs(v-d)>6.0_dp*sqrt((d+2*d*d)/nsim)) error stop 'Poisson variance'
        end if
    end do
    if(poisson_random(-1.0_dp)/=-1 .or. poisson_random(10001.0_dp)/=-1) error stop 'invalid Poisson'
    ! Independent increments and a custom uniform jump law with E[J]=1/2.
    grid=[1.0_dp,1.4_dp,2.3_dp]
    paths=compound_poisson_simulate(2.0_dp,grid,nsim,uniform_jump,x0=3.0_dp,counts=counts)
    if(any(paths(1,:)/=3.0_dp).or.any(counts<0)) error stop 'compound initial state/counts'
    if(any(paths(2:,:)-paths(:2,:)<0.0_dp)) error stop 'compound positive jumps'
    if(any(paths(2:,:)-paths(:2,:)>real(counts,dp)+1.0e-12_dp)) error stop 'jump bound'
    do i=1,2
        inc=paths(i+1,:)-paths(i,:); d=grid(i+1)-grid(i)
        c=compound_poisson_cumulants(2.0_dp,d,[0.5_dp,1.0_dp/3,0.25_dp,0.2_dp])
        call moments_check(inc,c(1),c(2),c(4),'compound Poisson')
    end do
    inc=paths(2,:)-paths(1,:); inc2=paths(3,:)-paths(2,:)
    if(abs(sum((inc-0.4_dp)*(inc2-0.9_dp))/nsim)>0.012_dp) error stop 'compound increment covariance'
    cf=compound_poisson_cf(0.6_dp,2.0_dp,0.9_dp,uniform_cf)
    refcf=exp(1.8_dp*(cmplx(sin(0.6_dp)/0.6_dp,(1.0_dp-cos(0.6_dp))/0.6_dp,dp)-1.0_dp))
    call compare(abs(cf-refcf),0.0_dp,1.0e-14_dp,maxerr,'compound CF')
    paths=compound_poisson_simulate(2.0_dp,grid,100,unit_jump,counts=counts)
    if(any(paths(2:,:)-paths(:2,:)/=real(counts,dp))) error stop 'deterministic unit jumps'
    paths=compound_poisson_simulate(0.0_dp,grid,100,unit_jump,counts=counts)
    if(any(paths/=0.0_dp).or.any(counts/=0)) error stop 'compound zero rate'
    ! Merton increments: exact simulation and analytic cumulants.
    model=merton_jump_model(0.15_dp,0.23_dp,2.4_dp,-0.5_dp,0.21_dp)
    paths=model%simulate(-2.0_dp,grid,nsim,counts=counts)
    if(any(paths(1,:)/=-2.0_dp).or.any(counts<0)) error stop 'Merton initial state/counts'
    do i=1,2
        d=grid(i+1)-grid(i); inc=paths(i+1,:)-paths(i,:); c=model%cumulants(d)
        call moments_check(inc,c(1),c(2),c(4),'Merton')
        cf=sum(exp(cmplx(0.0_dp,inc,dp)))/nsim
        if(abs(cf-model%cf(1.0_dp,d))>0.015_dp) error stop 'Merton simulated CF'
    end do
    ! At zero elapsed time: point mass, no ordinary density.
    if(.not.ieee_is_nan(model%pdf(0.0_dp,0.0_dp))) error stop 'zero elapsed density'
    if(model%cdf(0.0_dp,0.0_dp)/=1.0_dp.or.model%sf(0.0_dp,0.0_dp)/=0.0_dp) error stop 'zero elapsed CDF'
    if(model%cdf(-1.0_dp,0.0_dp)/=0.0_dp.or.model%sf(-1.0_dp,0.0_dp)/=1.0_dp) error stop 'zero elapsed SF'
    if(any(model%cumulants(0.0_dp)/=0.0_dp)) error stop 'zero elapsed cumulants'
    call model%price_moments(3.0_dp,0.0_dp,m,v)
    if(m/=3.0_dp.or.v/=0.0_dp) error stop 'zero elapsed price moments'
    invalid=merton_jump_model(0.0_dp,-1.0_dp,1.0_dp,0.0_dp,1.0_dp)
    if(.not.ieee_is_nan(invalid%pdf(0.0_dp,1.0_dp))) error stop 'invalid sigma'
    paths=model%simulate(0.0_dp,[1.0_dp,0.0_dp],1,counts=counts)
    if(size(paths)/=0.or.size(counts)/=0) error stop 'invalid grid'
    if(.not.ieee_is_nan(model%logpdf(0.0_dp,5000.0_dp))) error stop 'invalid expected jump count'
    ! Gaussian limiting model: closed-form irregular-grid MLE with fixed zero rate.
    t=[0.0_dp,0.1_dp,0.4_dp,0.9_dp,1.2_dp,1.7_dp,2.0_dp]
    x=[0.0_dp,0.1_dp,0.05_dp,0.35_dp,0.2_dp,0.4_dp,0.6_dp]
    start=merton_jump_model(0.1_dp,0.2_dp,0.0_dp,0.0_dp,0.0_dp)
    active=[.true.,.true.,.false.,.false.,.false.]
    fit=merton_jump_fit(x,t,start,free=active,tol=1.0e-8_dp)
    if(fit%status/=0) error stop 'Gaussian limit fit'
    m=(x(size(x))-x(1))/(t(size(t))-t(1))
    v=sum((x(2:)-x(:size(x)-1)-m*(t(2:)-t(:size(t)-1)))**2/(t(2:)-t(:size(t)-1)))/(size(x)-1)
    call compare(fit%model%drift,m,1.0e-7_dp,fiterr,'Gaussian drift')
    call compare(fit%model%sigma,sqrt(v),1.0e-7_dp,fiterr,'Gaussian sigma')
    fit=merton_jump_fit(x,t,start)
    if(fit%status/=1) error stop 'free zero intensity invalid'
    fit=merton_jump_fit(x,t,start,free=active,max_iter=1)
    if(fit%status/=2.or.fit%converged) error stop 'iteration budget'
    lo=[-1.0_dp,0.05_dp,0.0_dp,0.0_dp,0.0_dp]; hi=[0.15_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp]
    fit=merton_jump_fit(x,t,start,free=active,lower=lo,upper=hi,tol=1.0e-8_dp)
    if(fit%status/=0.or..not.fit%at_boundary) error stop 'boundary fit'
    call compare(fit%model%drift,0.15_dp,1.0e-8_dp,fiterr,'bounded drift')
    print '(a,i0,a,i0,a,i0,a,es12.4,a,es12.4)', 'PASS ',ne,' transitions, ',nf,' reference fits, ', &
        checks,' scalar checks; max transition discrepancy ',maxerr,', max fit discrepancy ',fiterr
    print '(a,i0,a)', 'PASS ',nsim*7,' Poisson random draws, custom compound and Merton paths'
contains
    subroutine compare(value,ref,tol,maxe,desc)
        real(dp),intent(in)::value
        real(dp),intent(in)::ref
        real(dp),intent(in)::tol
        real(dp),intent(inout)::maxe
        character(*),intent(in)::desc
        real(dp)::e
        e=abs(value-ref)/max(1.0_dp,abs(ref))
        if(.not.ieee_is_finite(value).or.e>tol) then
            print *, 'case, scalar, value, reference, error: ',i,j,value,ref,e,desc
            error stop 'reference comparison'
        end if
        maxe=max(maxe,e); checks=checks+1
    end subroutine compare
    function uniform_jump() result(z)
        real(dp)::z
        call random_number(z)
    end function uniform_jump
    function unit_jump() result(z)
        real(dp)::z
        z=1.0_dp
    end function unit_jump
    function uniform_cf(z) result(f)
        real(dp),intent(in)::z
        complex(dp)::f
        if(z==0.0_dp)then
            f=1.0_dp
        else
            f=cmplx(sin(z)/z,(1.0_dp-cos(z))/z,dp)
        end if
    end function uniform_cf
    subroutine moments_check(values,mean,var,k4,desc)
        real(dp),intent(in)::values(:)
        real(dp),intent(in)::mean
        real(dp),intent(in)::var
        real(dp),intent(in)::k4
        character(*),intent(in)::desc
        real(dp)::avg,variance
        avg=sum(values)/size(values)
        variance=sum((values-mean)**2)/size(values)
        if(abs(avg-mean)>6.0_dp*sqrt(var/size(values)).or. &
            abs(variance-var)>6.0_dp*sqrt((k4+2.0_dp*var**2)/size(values))) then
            print *,desc,avg,mean,variance,var
            error stop 'simulated moments'
        end if
    end subroutine moments_check
end program test_jump_diffusion
