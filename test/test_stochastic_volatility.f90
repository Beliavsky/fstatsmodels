program test_stochastic_volatility
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : cir_model, cir_fit, cir_fit_results, heston_model, cir_subordinated_brownian, &
        nc_chisquare_logpdf, nc_chisquare_logcdf, nc_chisquare_logsf, nc_chisquare_cdf, nc_chisquare_sf
    implicit none
    integer, parameter :: dp=real64, nsim=30000
    type(cir_model) :: cir
    type(heston_model) :: heston
    type(cir_fit_results) :: fit
    real(dp) :: p(3),x0,y,d,df,nc,mu,rho,u,ref(5),act(5),m(2),err(4),lo(3),hi(3),best(3),ll,avg,var
    real(dp), allocatable :: x(:,:),v(:,:),tau(:,:),t(:),data(:),inc(:)
    complex(dp) :: cf,emp
    integer :: unit,i,j,ncrows,cirrows,cfrows,nfits,n,mask(3),checks,sn
    integer, allocatable :: seed(:)
    character(1024) :: filename
    filename='test/fixtures/stochastic_volatility_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ncrows,cirrows,cfrows,nfits
    checks=0; err=0.0_dp
    do i=1,ncrows
        read(unit,*) y,df,nc,ref(:3)
        act(:3)=[nc_chisquare_logpdf(y,df,nc),nc_chisquare_logcdf(y,df,nc),nc_chisquare_logsf(y,df,nc)]
        do j=1,3
            call compare(act(j),ref(j),2.0e-8_dp,err(1),'noncentral chi-square')
        end do
        call compare(nc_chisquare_cdf(y,df,nc)+nc_chisquare_sf(y,df,nc),1.0_dp,1.0e-10_dp,err(1),'tails sum')
    end do
    do i=1,cirrows
        read(unit,*) p,x0,d,y,ref
        cir=cir_model(p(1),p(2),p(3))
        act(:2)=cir%moments(x0,d)
        act(3:5)=[cir%logpdf(y,x0,d),cir%logcdf(y,x0,d),cir%logsf(y,x0,d)]
        do j=1,5
            call compare(act(j),ref(j),2.0e-8_dp,err(2),'CIR transition')
        end do
    end do
    do i=1,cfrows
        read(unit,*) p,mu,rho,x0,d,u,ref(:2)
        heston=heston_model(cir_model(p(1),p(2),p(3)),mu,rho)
        cf=heston%cf(u,x0,d)
        call compare(real(cf,dp),ref(1),3.0e-10_dp,err(3),'Heston CF real')
        call compare(aimag(cf),ref(2),3.0e-10_dp,err(3),'Heston CF imaginary')
        if(abs(heston%cf(-u,x0,d)-conjg(cf))>1.0e-12_dp) error stop 'CF symmetry'
    end do
    do i=1,nfits
        read(unit,*) n
        read(unit,*) p
        read(unit,*) mask
        read(unit,*) lo
        read(unit,*) hi
        read(unit,*) best
        read(unit,*) ll
        allocate(t(n+1),data(n+1))
        read(unit,*) t
        read(unit,*) data
        cir=cir_model(p(1),p(2),p(3))
        fit=cir_fit(data,t,cir,free=mask==1,lower=lo,upper=hi)
        if (.not. fit%converged) then
            print *,fit%message,i
            error stop 'fit convergence'
        end if
        act(:3)=[fit%model%kappa,fit%model%theta,fit%model%sigma]
        do j=1,3
            call compare(act(j),best(j),5.0e-6_dp,err(4),'fit parameter')
        end do
        call compare(fit%loglike,ll,1.0e-8_dp,err(4),'log likelihood')
        deallocate(t,data)
    end do
    close(unit)
    call random_seed(size=sn); allocate(seed(sn)); seed=74125; call random_seed(put=seed)
    do i=1,3
        if(i==1) cir=cir_model(1.5_dp,0.1_dp,0.3_dp)
        if(i==2) cir=cir_model(0.7_dp,0.04_dp,0.8_dp)
        if(i==3) cir=cir_model(2.0_dp,0.08_dp,0.12_dp)
        v=cir%simulate(0.1_dp,[1.0_dp,1.15_dp,1.6_dp],nsim)
        if(any(v<0.0_dp).or..not.all(ieee_is_finite(v))) error stop 'CIR simulation positivity'
        do j=2,3
            d=merge(0.15_dp,0.6_dp,j==2)
            m=cir%moments(0.1_dp,d); avg=sum(v(j,:))/nsim; var=sum((v(j,:)-avg)**2)/nsim
            if(abs(avg-m(1))>6*sqrt(m(2)/nsim)) error stop 'CIR simulation mean'
            if(abs(var-m(2))>0.15_dp*m(2)) error stop 'CIR simulation variance'
        end do
    end do
    cir=cir_model(1.2_dp,0.08_dp,0.45_dp)
    do i=-1,1
        heston=heston_model(cir,0.03_dp,0.8_dp*i)
        call heston%simulate(2.0_dp,0.08_dp,[0.0_dp,0.2_dp,0.7_dp],nsim,x,v,substeps=16)
        if(any(v<0.0_dp).or..not.all(ieee_is_finite(x))) error stop 'Heston simulation positivity'
        inc=x(3,:)-x(1,:)
        cf=heston%cf(2.0_dp,0.08_dp,0.7_dp)
        emp=sum(exp(cmplx(0.0_dp,2.0_dp*inc,dp)))/nsim
        if(abs(emp-cf)>0.014_dp) error stop 'Heston empirical CF'
        if(abs(sum(inc)/nsim-(0.03_dp-0.04_dp)*0.7_dp)>0.012_dp) error stop 'Heston mean'
    end do
    call cir_subordinated_brownian(cir,0.2_dp,0.5_dp,2.0_dp,0.08_dp,[0.0_dp,0.2_dp,0.7_dp], &
        nsim,x,tau,v,substeps=16)
    if(any(tau(2:,:)<tau(:2,:)).or.any(v<0.0_dp).or..not.all(ieee_is_finite(x))) error stop 'clock paths'
    if(abs(sum(tau(3,:))/nsim-0.08_dp*0.7_dp)>0.003_dp) error stop 'clock mean'
    if(abs(sum(x(3,:)-2.0_dp-0.2_dp*tau(3,:))/nsim)>0.005_dp) error stop 'clock Brownian mean'
    if(.not.ieee_is_nan(cir%logpdf(1.0_dp,-1.0_dp,1.0_dp))) error stop 'invalid initial state'
    if(cir%cdf(0.0_dp,0.1_dp,1.0_dp)/=0.0_dp) error stop 'CIR support'
    if(cir%draw(0.1_dp,0.0_dp)/=0.1_dp) error stop 'zero time simulation'
    fit=cir_fit([0.1_dp,0.0_dp],[0.0_dp,1.0_dp],cir)
    if(fit%status==0) error stop 'zero observed endpoint fit'
    fit=cir_fit([0.1_dp,0.2_dp],[0.0_dp,1.0_dp],cir,free=[.false.,.false.,.false.])
    if(.not.fit%converged.or.fit%evaluations/=1) error stop 'fixed parameter fit'
    print *, 'PASS: ',ncrows,' noncentral chi-square, ',cirrows,' CIR, ',cfrows,' Heston CF, ',nfits,' fits'
    print *, 'Numerical checks: ',checks,' maximum scaled errors: ',err
    print *, 'PASS: ',7*nsim,' simulated paths'
contains
    subroutine compare(a,b,tol,e,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: e
        character(*), intent(in) :: label
        real(dp) :: q
        q=abs(a-b)/max(1.0_dp,abs(b))
        if(.not.ieee_is_finite(a).or.q>tol) then
            print *,label,i,j,a,b,q
            error stop 'reference discrepancy'
        end if
        e=max(e,q); checks=checks+1
    end subroutine
end program
