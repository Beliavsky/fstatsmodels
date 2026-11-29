program test_kou_jump_diffusion
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use statsmodels, only : kou_jump_model, kou_jump_fit, kou_jump_results
    implicit none
    type(kou_jump_model) :: model, reflected
    type(kou_jump_results) :: fit
    real(dp) :: par(6),r,d,ref(3),u,c(4),cref(4),cfref(2),maxerr,fiterr
    real(dp) :: start(6),lo(6),hi(6),target(6),actual(6),ll,err,mean,var,price_mean,price_var,inf
    real(dp), allocatable :: x(:),t(:),paths(:,:),dx(:)
    integer, allocatable :: pc(:,:),nc(:,:),seed(:)
    integer :: unit,n,i,j,nfit,nt,nseed,flags(6),ncheck
    integer, parameter :: nsim = 120000
    logical :: active(6)
    complex(dp) :: cf
    character(512) :: path
    path = 'test/fixtures/kou_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) n
    maxerr = 0.0_dp
    fiterr = 0.0_dp
    ncheck = 0
    do i=1,n
        read(unit,*) par,r,d,ref,u,cref,cfref
        model = kou_jump_model(par(1),par(2),par(3),par(4),par(5),par(6))
        call check([model%logpdf(r,d),model%logcdf(r,d),model%logsf(r,d)],ref,3.0e-9_dp,'transition logs')
        call check([model%pdf(r,d),model%cdf(r,d),model%sf(r,d)],exp(ref),3.0e-9_dp,'transition probabilities')
        call check([model%cdf(r,d)+model%sf(r,d)],[1.0_dp],5.0e-12_dp,'complement')
        c = model%cumulants(d)
        call check(c,cref,2.0e-13_dp,'cumulants')
        cf = model%cf(u,d)
        call check([real(cf,dp),aimag(cf)],cfref,2.0e-13_dp,'characteristic function')
        reflected = kou_jump_model(-par(1),par(2),par(3),1.0_dp-par(4),par(6),par(5))
        call check([reflected%logpdf(-r,d),reflected%logsf(-r,d),reflected%logcdf(-r,d)],ref,3.0e-9_dp,'reflection')
    end do
    print '(a,i0,a,i0,a,es12.4)', 'PASS ',n,' transition cases; ',ncheck,' scalar checks; maximum scaled error ',maxerr
    read(unit,*) nfit
    do i=1,nfit
        read(unit,*) nt
        allocate(x(nt),t(nt))
        read(unit,*) flags
        active = flags == 1
        read(unit,*) start
        read(unit,*) lo
        read(unit,*) hi
        read(unit,*) target
        read(unit,*) ll
        read(unit,*) x
        read(unit,*) t
        model = kou_jump_model(start(1),start(2),start(3),start(4),start(5),start(6))
        fit = kou_jump_fit(x,t,model,free=active,lower=lo,upper=hi,max_iter=3000,tol=1.0e-7_dp)
        actual = [fit%model%drift,fit%model%sigma,fit%model%rate,fit%model%p,fit%model%up_scale,fit%model%down_scale]
        err = max(maxval(abs(actual-target)/max(1.0_dp,abs(target))),abs(fit%loglike-ll)/max(1.0_dp,abs(ll)))
        print '(a,i0,a,l1,a,es12.4,a,es15.7)', 'Fit ',i,' converged=',fit%converged,' error=',err,' loglike=',fit%loglike
        if (.not. fit%converged .or. err > 3.0e-5_dp .or. .not. all(ieee_is_finite(actual))) then
            print *, 'Actual ',actual
            print *, 'Target ',target
            print *, 'Reference loglike ',ll,fit%message
            error stop 'MLE benchmark'
        end if
        fiterr = max(fiterr,err)
        if (any(pack(actual,.not. active) /= pack(start,.not. active))) error stop 'fixed parameters changed'
        if (abs(fit%model%loglike(x,t)-fit%loglike) > 1.0e-9_dp) error stop 'likelihood consistency'
        if (i == 1) then
            fit = kou_jump_fit(x,t,model,free=[.false.,.false.,.false.,.false.,.false.,.false.])
            if (.not. fit%converged .or. abs(fit%loglike-model%loglike(x,t)) > 1.0e-9_dp) error stop 'all fixed'
        end if
        deallocate(x,t)
    end do
    close(unit)
    print '(a,i0,a,es12.4)', 'PASS ',nfit,' MLE cases; maximum scaled error ',fiterr

    ! Exact transition simulation: irregular times, Poisson thinning, means,
    ! variances, independent increments and empirical characteristic function.
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = [(91871+31*j,j=1,nseed)]
    call random_seed(put=seed)
    model = kou_jump_model(0.08_dp,0.3_dp,2.5_dp,0.65_dp,0.42_dp,0.32_dp)
    t = [1.0_dp,1.23_dp,1.91_dp,3.1_dp]
    paths = model%simulate(0.7_dp,t,nsim,positive_counts=pc,negative_counts=nc)
    if (any(shape(paths) /= [size(t),nsim]) .or. any(paths(1,:) /= 0.7_dp)) error stop 'simulation shape'
    do i=2,size(t)
        d = t(i)-t(i-1)
        dx = paths(i,:)-paths(i-1,:)
        call model%moments(d,mean,var)
        if (abs(sum(dx)/nsim-mean) > 6.0_dp*sqrt(var/nsim)) error stop 'simulation mean'
        if (abs(sum((dx-mean)**2)/nsim-var) > 0.035_dp*var) error stop 'simulation variance'
        if (abs(real(sum(pc(i-1,:)),dp)/nsim-model%rate*model%p*d) > &
            6.0_dp*sqrt(model%rate*model%p*d/nsim)) error stop 'positive jump counts'
        if (abs(real(sum(nc(i-1,:)),dp)/nsim-model%rate*(1.0_dp-model%p)*d) > &
            6.0_dp*sqrt(model%rate*(1.0_dp-model%p)*d/nsim)) error stop 'negative jump counts'
        cf = sum(exp(cmplx(0.0_dp,1.2_dp*dx,dp)))/nsim
        if (abs(cf-model%cf(1.2_dp,d)) > 0.012_dp) error stop 'simulation CF'
    end do
    d = t(2)-t(1)
    call model%moments(d,mean,var)
    dx = paths(2,:)-paths(1,:)-mean
    call model%moments(t(3)-t(2),mean,err)
    if (abs(sum(dx*(paths(3,:)-paths(2,:)-mean))/nsim) > 6.0_dp*sqrt(var*err/nsim)) error stop 'independent increments'
    print '(a,i0,a)', 'PASS ',nsim,' simulated paths and independent Poisson jump counts'

    ! Price moment existence is determined by the upward exponential scale.
    call model%price_moments(2.0_dp,0.8_dp,price_mean,price_var)
    mean = 2.0_dp*exp(0.8_dp*(model%drift+model%sigma**2/2.0_dp+model%rate* &
        (model%p/(1.0_dp-model%up_scale)+(1.0_dp-model%p)/(1.0_dp+model%down_scale)-1.0_dp)))
    var = 4.0_dp*exp(0.8_dp*(2.0_dp*model%drift+2.0_dp*model%sigma**2+model%rate* &
        (model%p/(1.0_dp-2.0_dp*model%up_scale)+(1.0_dp-model%p)/(1.0_dp+2.0_dp*model%down_scale)-1.0_dp)))-mean**2
    call check([price_mean,price_var],[mean,var],5.0e-13_dp,'price moments')
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    model%up_scale = 0.7_dp
    call model%price_moments(1.0_dp,1.0_dp,mean,var)
    if (.not. ieee_is_finite(mean) .or. var /= inf) error stop 'infinite price variance'
    model%up_scale = 1.0_dp
    call model%price_moments(1.0_dp,1.0_dp,mean,var)
    if (mean /= inf .or. var /= inf) error stop 'infinite price mean'
    model%p = 0.0_dp
    call model%price_moments(1.0_dp,1.0_dp,mean,var)
    if (.not. all(ieee_is_finite([mean,var]))) error stop 'one-sided price moments'
    if (model%cdf(inf,1.0_dp) /= 1.0_dp .or. model%sf(-inf,1.0_dp) /= 1.0_dp) error stop 'infinite limits'
    if (model%pdf(inf,1.0_dp) /= 0.0_dp .or. model%cdf(-inf,1.0_dp) /= 0.0_dp) error stop 'infinite limits'
    if (.not. ieee_is_nan(model%logpdf(0.0_dp,0.0_dp))) error stop 'invalid interval'
    model%rate = 1000.0_dp
    model%p = 0.5_dp
    if (.not. ieee_is_nan(model%logpdf(0.0_dp,1.0_dp))) error stop 'count budget'
    model%sigma = -1.0_dp
    if (model%valid() .or. .not. ieee_is_nan(model%logpdf(0.0_dp,1.0_dp))) error stop 'invalid parameters'
    paths = model%simulate(0.0_dp,t,10)
    if (size(paths) /= 0) error stop 'invalid simulation'
    print *, 'PASS price moments, invalid inputs and computational limits'
contains
    subroutine check(a,b,tolerance,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tolerance
        character(*), intent(in) :: label
        real(dp) :: e
        e = maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (.not. all(ieee_is_finite(a)) .or. e > tolerance) then
            print *, label,' case ',i,' error ',e
            print *, 'Actual ',a
            print *, 'Reference ',b
            if (i <= n) print *, 'Parameters ',par,r,d
            error stop 'Numerical reference failure'
        end if
        maxerr = max(maxerr,e)
        ncheck = ncheck+size(a)
    end subroutine check
end program test_kou_jump_diffusion
