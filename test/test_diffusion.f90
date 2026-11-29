program test_diffusion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels, only : diffusion_model, diffusion_fit, diffusion_fit_results, &
        diffusion_arithmetic, diffusion_geometric, diffusion_ou, diffusion_schwartz, &
        brownian_bridge_simulate, brownian_bridge_moments, euler_maruyama
    implicit none
    integer, parameter :: dp=real64, nsim=50000
    integer :: u,i,nt,nf,f,n,nseed,checks
    integer, allocatable :: seed(:)
    character(1024) :: filename
    type(diffusion_model) :: model
    type(diffusion_fit_results) :: fit
    real(dp) :: mu,sig,k,x,dt,p,y,m,s,em,ev,lp,cp,am,av,ma,sa,lo,hi,a,ll,err,fiterr
    real(dp), allocatable :: times(:),obs(:),paths(:,:),paths2(:,:)
    real(dp) :: t(4)=[0.0_dp,0.1_dp,0.6_dp,1.8_dp],z(3,1),mean,variance,cov
    checks=0; err=0; fiterr=0
    filename='test/fixtures/diffusion_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old')
    read(u,*) nt,nf
    do i=1,nt
        read(u,*) f,mu,sig,k,x,dt,p,y,m,s,em,ev,lp,cp
        model=diffusion_model(f,mu,sig,k)
        call model%transition(x,dt,ma,sa)
        call model%moments(x,dt,am,av)
        call check(ma,m,2e-12_dp); call check(sa,s,2e-12_dp)
        call check(am,em,2e-12_dp); call check(av,ev,2e-12_dp)
        call check(model%logpdf(y,x,dt),lp,2e-10_dp)
        call check(model%pdf(y,x,dt),exp(lp),2e-10_dp)
        call check(model%cdf(y,x,dt),cp,2e-10_dp)
        call check(model%ppf(p,x,dt),y,2e-10_dp)
    end do
    do i=1,nf
        read(u,*) f,n,lo,hi,mu,sig,k,a,ll
        allocate(times(n),obs(n)); read(u,*) times; read(u,*) obs
        fit=diffusion_fit(obs,times,f,lo,hi)
        if (fit%status/=0) then
            print *,i,fit%message
            error stop 'fit failed'
        end if
        call check(fit%model%mu,mu,2e-5_dp,.true.)
        call check(fit%model%sigma,sig,2e-6_dp,.true.)
        call check(fit%model%kappa,k,2e-6_dp,.true.)
        call check(fit%drift_intercept,a,2e-6_dp,.true.)
        call check(fit%loglike,ll,1e-11_dp,.true.)
        call check(sum([(fit%model%logpdf(obs(nseed+1),obs(nseed),times(nseed+1)-times(nseed)), &
            nseed=1,n-1)]),fit%loglike,1e-11_dp,.true.)
        deallocate(times,obs)
    end do
    close(u)
    ! Supplied innovations: arithmetic Brownian and EM must agree exactly
    ! up to floating point roundoff, including nonuniform time steps.
    z(:,1)=[-0.25_dp,0.7_dp,1.2_dp]
    model=diffusion_model(diffusion_arithmetic,0.4_dp,0.7_dp,0.0_dp)
    paths=model%simulate(1.2_dp,t,1,z)
    paths2=euler_maruyama(1.2_dp,t,1,drift,volatility,z)
    do i=1,size(t)
        call check(paths(i,1),paths2(i,1),1e-14_dp)
    end do
    call random_seed(size=nseed); allocate(seed(nseed)); seed=87625; call random_seed(put=seed)
    do f=1,4
        model=diffusion_model(f,0.5_dp,0.3_dp,0.7_dp)
        paths=model%simulate(1.2_dp,t,nsim)
        call model%moments(1.2_dp,t(4),mean,variance)
        am=sum(paths(4,:))/nsim
        av=sum((paths(4,:)-am)**2)/nsim
        if (abs(am-mean)>6*sqrt(variance/nsim)) error stop 'simulation mean'
        if (abs(av-variance)>0.06_dp*variance) error stop 'simulation variance'
    end do
    paths=brownian_bridge_simulate(-1.0_dp,2.0_dp,t,0.7_dp,nsim)
    if (any(paths(1,:)/=-1.0_dp).or.any(paths(4,:)/=2.0_dp)) error stop 'bridge endpoints'
    do i=2,3
        call brownian_bridge_moments(-1.0_dp,2.0_dp,t(1),t(4),t(i),0.7_dp,mean,variance)
        am=sum(paths(i,:))/nsim; av=sum((paths(i,:)-am)**2)/nsim
        if (abs(am-mean)>6*sqrt(variance/nsim)) error stop 'bridge mean'
        if (abs(av-variance)>0.04_dp*variance) error stop 'bridge variance'
    end do
    cov=sum((paths(2,:)-sum(paths(2,:))/nsim)*(paths(3,:)-sum(paths(3,:))/nsim))/nsim
    if (abs(cov-0.7_dp**2*t(2)*(1-t(3)/t(4)))>0.004_dp) error stop 'bridge covariance'
    model=diffusion_model(diffusion_geometric,0.2_dp,0.3_dp,0.0_dp)
    call check(model%cdf(1.2_dp,1.2_dp,0.0_dp),1.0_dp,0.0_dp)
    call check(model%ppf(0.8_dp,1.2_dp,0.0_dp),1.2_dp,0.0_dp)
    if (.not.ieee_is_nan(model%logpdf(1.0_dp,1.0_dp,0.0_dp))) error stop 'degenerate density'
    if (.not.ieee_is_nan(model%cdf(1.0_dp,-1.0_dp,1.0_dp))) error stop 'invalid initial state'
    paths=model%simulate(1.0_dp,[0.0_dp,0.0_dp],1)
    if (size(paths)/=0) error stop 'invalid grid'
    fit=diffusion_fit([1.0_dp,1.0_dp,1.0_dp,1.0_dp],t,diffusion_ou)
    if (fit%status==0) error stop 'constant fit'
    fit=diffusion_fit([1.0_dp,-1.0_dp,2.0_dp,3.0_dp],t,diffusion_geometric)
    if (fit%status==0) error stop 'invalid log fit'
    print '(a,i0,a,i0,a,i0,a,es12.5,a,es12.5)', 'PASS: ',nt,' transition cases, ',nf, &
        ' fits, ',checks,' scalar checks; transition max ',err,', fit max ',fiterr
    print *, 'PASS: 250000 simulated paths and deterministic EM, bridge and invalid-input tests'
contains
    subroutine check(actual,expected,tol,isfit)
        real(dp), intent(in) :: actual,expected,tol
        logical, intent(in), optional :: isfit
        real(dp) :: d
        d=abs(actual-expected)/max(1.0_dp,abs(expected))
        if (.not.(d<=tol)) then
            print *, 'case',i,'actual expected error tol',actual,expected,d,tol
            error stop 'comparison failed'
        end if
        checks=checks+1
        if (present(isfit)) then
            fiterr=max(fiterr,d)
        else
            err=max(err,d)
        end if
    end subroutine check
    function drift(t,x) result(v)
        real(dp), intent(in) :: t,x
        real(dp) :: v
        v=0.4_dp
    end function drift
    function volatility(t,x) result(v)
        real(dp), intent(in) :: t,x
        real(dp) :: v
        v=0.7_dp
    end function volatility
end program test_diffusion
