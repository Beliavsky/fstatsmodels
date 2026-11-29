program test_levy_processes
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : levy_model, levy_fit, levy_fit_results, levy_vg, levy_nig, levy_ig, &
        inverse_gaussian_logpdf, inverse_gaussian_cdf, inverse_gaussian_random, schout2contank
    implicit none
    integer, parameter :: dp=real64, nsim=60000
    type(levy_model) :: model,start
    type(levy_fit_results) :: fit
    real(dp) :: p(4),d,x,u,expected(8),actual(8),maxerr,fiterr,best(4),lo(3),hi(3),ll
    real(dp) :: c(4),m,v,theta,kappa,sigma,gaussian_logpdf
    real(dp), allocatable :: path(:,:),inc(:),inc2(:),t(:),data(:)
    integer :: unit,i,j,f,n,ne,nf,mask(3),sn,checks
    integer, allocatable :: seed(:)
    complex(dp) :: cf
    character(1024) :: filename
    filename='test/fixtures/levy_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ne,nf
    maxerr=0.0_dp; fiterr=0.0_dp; checks=0
    do i=1,ne
        read(unit,*) f,p,d,x,u,expected
        model=levy_model(f,p(1),p(2),p(3),p(4))
        actual(1)=model%logpdf(x,d)
        actual(2:5)=model%cumulants(d)
        cf=model%cf(u,d)
        actual(6:7)=[real(cf,dp),aimag(cf)]
        actual(8)=0.0_dp
        if(f==levy_ig) actual(8)=inverse_gaussian_cdf(x,d,d*d/p(3))
        do j=1,8
            call compare(actual(j),expected(j),2.0e-9_dp,maxerr,'transition')
        end do
        call compare(model%pdf(x,d),exp(expected(1)),2.0e-9_dp,maxerr,'pdf')
    end do
    do i=1,nf
        read(unit,*) f,n
        read(unit,*) p
        read(unit,*) mask
        read(unit,*) lo
        read(unit,*) hi
        read(unit,*) best
        read(unit,*) ll
        allocate(t(n+1),data(n+1))
        read(unit,*) t
        read(unit,*) data
        start=levy_model(f,p(1),p(2),p(3),p(4))
        fit=levy_fit(data,t,start,free=mask==1,lower=lo,upper=hi)
        if (.not. fit%converged) then
            print *,fit%message,i
            error stop 'fit convergence'
        end if
        actual(:4)=[fit%model%theta,fit%model%sigma,fit%model%kappa,fit%model%drift]
        do j=1,4
            call compare(actual(j),best(j),3.0e-6_dp,fiterr,'fit parameter')
        end do
        call compare(fit%loglike,ll,1.0e-8_dp,fiterr,'loglike')
        deallocate(t,data)
    end do
    close(unit)
    call random_seed(size=sn)
    allocate(seed(sn)); seed=54127; call random_seed(put=seed)
    do f=1,3
        model=levy_model(f,0.25_dp,0.7_dp,0.4_dp,0.05_dp)
        path=model%simulate(2.0_dp,[1.0_dp,1.3_dp,2.1_dp],nsim)
        if(any(path(1,:)/=2.0_dp)) error stop 'initial value'
        inc=path(2,:)-path(1,:); inc2=path(3,:)-path(2,:)
        c=model%cumulants(0.3_dp); m=sum(inc)/nsim; v=sum((inc-m)**2)/nsim
        if(abs(m-c(1))>6.0_dp*sqrt(c(2)/nsim)) error stop 'sim mean'
        if(abs(v-c(2))>7.0_dp*sqrt((c(4)+2*c(2)**2)/nsim)) error stop 'sim variance'
        c=model%cumulants(0.8_dp); m=sum(inc2)/nsim; v=sum((inc2-m)**2)/nsim
        if(abs(m-c(1))>6.0_dp*sqrt(c(2)/nsim)) error stop 'sim mean 2'
        if(abs(v-c(2))>7.0_dp*sqrt((c(4)+2*c(2)**2)/nsim)) error stop 'sim variance 2'
        cf=sum(exp(cmplx(0.0_dp,1.3_dp*inc2,dp)))/nsim
        if(abs(cf-model%cf(1.3_dp,0.8_dp))>0.025_dp) error stop 'sim cf'
        if(f==levy_ig .and. (any(inc<=0.0_dp).or.any(inc2<=0.0_dp))) error stop 'IG monotonicity'
        if(abs(sum((inc-sum(inc)/nsim)*(inc2-m))/nsim)>0.02_dp) error stop 'independence'
    end do
    model=levy_model(levy_vg,0.0_dp,1.0_dp,1.0_dp,0.0_dp)
    call compare(model%logpdf(0.0_dp,1.0_dp),-0.5_dp*log(2.0_dp),1.0e-13_dp,maxerr,'VG central density')
    if(ieee_is_finite(model%logpdf(0.0_dp,0.5_dp))) error stop 'VG singular density'
    fit=levy_fit([0.0_dp,0.0_dp],[0.0_dp,1.0_dp],model)
    if(fit%status==0) error stop 'singular likelihood accepted'
    model%kappa=-1.0_dp
    if(.not.ieee_is_nan(model%logpdf(1.0_dp,1.0_dp))) error stop 'invalid parameter'
    call schout2contank(2.0_dp,1.0_dp,3.0_dp,theta,kappa,sigma)
    call compare(theta,sqrt(3.0_dp),1.0e-14_dp,maxerr,'NIG conversion')
    call compare(kappa,1.0_dp/(3.0_dp*sqrt(3.0_dp)),1.0e-14_dp,maxerr,'NIG conversion')
    call compare(sigma,sqrt(sqrt(3.0_dp)),1.0e-14_dp,maxerr,'NIG conversion')
    ! Near-Gaussian limit: stable log normalization, including VG at its center.
    do f=levy_vg,levy_nig,2
        model=levy_model(f,0.2_dp,0.7_dp,1.0e-10_dp,0.05_dp)
        d=0.8_dp
        do j=-3,3
            x=0.05_dp*d+real(j,dp)*0.35_dp
            gaussian_logpdf=-0.5_dp*log(2.0_dp*acos(-1.0_dp)*0.7_dp**2*d) - &
                0.5_dp*(x-0.25_dp*d)**2/(0.7_dp**2*d)
            if(abs(model%logpdf(x,d)-gaussian_logpdf)>1.0e-7_dp) error stop 'Gaussian limit'
        end do
        if(abs(model%cf(1.1_dp,d)-model%cf(1.1_dp,d/2)**2)>1.0e-14_dp) error stop 'CF semigroup'
    end do
    model=levy_model(levy_ig,0.0_dp,1.0_dp,0.4_dp)
    fit=levy_fit([0.0_dp,0.1_dp,2.0_dp],[0.0_dp,1.0_dp,2.0_dp],model, &
        lower=[-1.0_dp,0.1_dp,0.2_dp],upper=[1.0_dp,2.0_dp,0.5_dp])
    if(.not.fit%converged.or..not.fit%at_boundary.or.fit%model%kappa/=0.5_dp) error stop 'IG boundary'
    fit=levy_fit([0.0_dp,0.1_dp,2.0_dp],[0.0_dp,1.0_dp,2.0_dp],model, &
        lower=[-1.0_dp,0.1_dp,0.6_dp],upper=[1.0_dp,2.0_dp,0.5_dp])
    if(fit%status==0) error stop 'invalid IG bounds'
    if(inverse_gaussian_cdf(0.0_dp,1.0_dp,2.0_dp)/=0.0_dp) error stop 'IG support'
    print *, 'PASS: ',ne,' transition cases, ',nf,' fits, ',checks,' numerical checks'
    print *, 'Maximum scaled errors: ',maxerr,fiterr
    print *, 'PASS: ',3*nsim,' simulated two-interval paths'
contains
    subroutine compare(a,b,tol,err,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: err
        character(*), intent(in) :: label
        real(dp) :: e
        e=abs(a-b)/max(1.0_dp,abs(b))
        if(.not.ieee_is_finite(a).or.e>tol) then
            print *,label,i,j,f,a,b,e
            error stop 'reference discrepancy'
        end if
        err=max(err,e); checks=checks+1
    end subroutine
end program
