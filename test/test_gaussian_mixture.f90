program test_gaussian_mixture
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : gaussian_mixture_fit, gaussian_mixture_select, gaussian_mixture_results, &
        gaussian_mixture_selection, gmmix_success, gmmix_budget, gmmix_invalid, gmmix_singular, mvnormal_fit, &
        mv_elliptical_fit_results
    implicit none
    integer, parameter :: dp=real64
    character(9), parameter :: modes(4)=[character(9)::'full','diag','tied','spherical']
    character(512) :: path
    integer :: unit,ncase,ic,n,p,k,mode,limit,npar,nh,nq,i,j,l,c,checks,info,ns
    integer, allocatable :: before(:),after(:),labels(:)
    real(dp) :: reg,tol,aic,bic,worst,mu0,variance,u
    real(dp), allocatable :: x(:,:),w0(:),m0(:,:),c0(:,:,:),q(:,:),w(:),mu(:,:),cov(:,:,:),r(:,:),lp(:),qr(:,:),ql(:),h(:)
    real(dp), allocatable :: draws(:,:),z(:,:)
    type(gaussian_mixture_results) :: fit,one,two,invalid
    type(gaussian_mixture_selection) :: selection
    type(mv_elliptical_fit_results) :: normal
    checks=0
    worst=0.0_dp
    path='test/fixtures/gaussian_mixture_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    do ic=1,ncase
        read(unit,*) n,p,k,mode,reg,tol,limit,npar,nh,nq
        allocate(x(n,p),w0(k),m0(k,p),c0(p,p,k),q(nq,p),w(k),mu(k,p),cov(p,p,k),r(n,k),lp(n),qr(nq,k),ql(nq),h(nh))
        read(unit,*) ((x(i,j),j=1,p),i=1,n)
        read(unit,*) w0
        read(unit,*) ((m0(i,j),j=1,p),i=1,k)
        read(unit,*) (((c0(i,j,l),j=1,p),i=1,p),l=1,k)
        read(unit,*) ((q(i,j),j=1,p),i=1,nq)
        read(unit,*) w
        read(unit,*) ((mu(i,j),j=1,p),i=1,k)
        read(unit,*) (((cov(i,j,l),j=1,p),i=1,p),l=1,k)
        read(unit,*) ((r(i,j),j=1,k),i=1,n)
        read(unit,*) lp
        read(unit,*) ((qr(i,j),j=1,k),i=1,nq)
        read(unit,*) ql
        read(unit,*) h
        read(unit,*) aic,bic
        fit=gaussian_mixture_fit(x,k,modes(mode),reg,maxiter=limit,tol=tol, &
            means_init=m0,covariances_init=c0,weights_init=w0)
        if (.not. fit%converged .or. fit%status/=gmmix_success) then
            print *, 'Case',ic,'status',fit%status,fit%iterations,nh
            error stop 'fit failed'
        end if
        if (fit%nparams/=npar .or. fit%iterations/=nh-1) then
            print *, 'Case',ic,'parameters/iterations',fit%nparams,npar,fit%iterations,nh-1
            error stop 'wrong parameter count or number of iterations'
        end if
        call compare(fit%weights,w,'weights')
        call compare(reshape(fit%means,[k*p]),reshape(mu,[k*p]),'means')
        call compare(reshape(fit%covariances,[p*p*k]),reshape(cov,[p*p*k]),'covariances')
        call compare(reshape(fit%responsibilities,[n*k]),reshape(r,[n*k]),'responsibilities')
        call compare(fit%score_samples(x),lp,'training score')
        call compare(reshape(fit%predict_proba(q),[nq*k]),reshape(qr,[nq*k]),'query probabilities')
        call compare(fit%score_samples(q),ql,'query score')
        call compare(fit%loglike_history,h,'history')
        call compare([fit%loglike,fit%aic,fit%bic],[sum(lp),aic,bic],'criteria')
        call compare(sum(fit%responsibilities,dim=2),spread(1.0_dp,1,n),'row sums')
        if (any(fit%predict(q)/=maxloc(qr,dim=2)) .or. any(fit%labels/=maxloc(r,dim=2))) error stop 'labels'
        if (reg==0.0_dp .and. any(fit%loglike_history(2:)<fit%loglike_history(:nh-1)-1.0e-8_dp)) &
            error stop 'unregularized EM monotonicity'
        ! Zero iterations must return the actual supplied initialization, not an M-step.
        one=gaussian_mixture_fit(x,k,modes(mode),reg,maxiter=0,means_init=m0,covariances_init=c0,weights_init=w0)
        if (.not. one%valid() .or. one%status/=gmmix_budget .or. one%iterations/=0) error stop 'zero iterations'
        call compare([one%loglike],[h(1)],'initial likelihood')
        deallocate(x,w0,m0,c0,q,w,mu,cov,r,lp,qr,ql,h)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es13.5)', 'PASS ',ncase,' independent EM cases; ',checks,' scalar checks; maximum scaled error ',worst

    ! Deterministic separated clusters; also check RNG isolation and seed repeatability.
    n=180
    p=2
    allocate(x(n,p),z(n,p))
    do i=1,n
        j=mod(i-1,3)
        u=real((i-1)/3,dp)
        x(i,1)=7.0_dp*real(j,dp)+0.6_dp*sin(0.7_dp*u)
        x(i,2)=2.0_dp*real(j,dp)+0.7_dp*cos(1.3_dp*u)
    end do
    call random_seed(size=ns)
    allocate(before(ns),after(ns))
    before=82731
    call random_seed(put=before)
    fit=gaussian_mixture_fit(x,3,'full',n_init=5,seed=42,tol=1.0e-10_dp)
    call random_seed(get=after)
    if (any(before/=after)) error stop 'fitting changed intrinsic RNG'
    two=gaussian_mixture_fit(x,3,'full',n_init=5,seed=42,tol=1.0e-10_dp)
    if (.not. fit%converged .or. fit%successful_starts/=5 .or. .not. two%converged) error stop 'multistart fit'
    if (fit%best_start/=two%best_start .or. fit%loglike/=two%loglike) error stop 'seed reproducibility'
    if (fit%loglike<maxval(fit%start_loglike)-1.0e-9_dp) error stop 'wrong best start'
    do j=1,4
        one=gaussian_mixture_fit(x,1,modes(j),reg_covar=0.0_dp)
        if (.not. one%converged) error stop 'single component failed'
        call compare(one%means(1,:),sum(x,dim=1)/n,'single component mean')
        if (j==1 .or. j==3) then
            normal=mvnormal_fit(x)
            call compare(reshape(one%covariances,[p*p]),reshape(normal%shape,[p*p]),'Gaussian MLE covariance')
            call compare([one%loglike],[normal%loglike],'Gaussian MLE likelihood')
        end if
    end do
    selection=gaussian_mixture_select(x,[1,2,3,4],'diag','bic',n_init=5,seed=42,tol=1.0e-8_dp)
    if (selection%status/=gmmix_success .or. selection%selected/=3) then
        print *,selection%selected,selection%bic,selection%fit_status
        error stop 'BIC selection'
    end if
    selection=gaussian_mixture_select(x,[1,2,3],'diag','aic',n_init=5,seed=42)
    if (selection%selected/=3) error stop 'AIC selection'
    selection=gaussian_mixture_select(x,[1,2],'invalid')
    if (selection%status/=gmmix_invalid) error stop 'invalid selection'
    selection=gaussian_mixture_select(x,[1,2],'diag',maxiter=0)
    if (selection%status/=gmmix_budget .or. selection%selected/=0) error stop 'unconverged selection'
    ! Unit rescaling, including regularization in the original covariance units.
    do j=1,4
        one=gaussian_mixture_fit(x,3,modes(j),reg_covar=1.0e-5_dp,seed=42,tol=1.0e-9_dp)
        z=x*1.0e100_dp
        two=gaussian_mixture_fit(z,3,modes(j),reg_covar=1.0e195_dp,seed=42,tol=1.0e-9_dp)
        if (.not. one%converged .or. .not. two%converged) error stop 'rescaled fit failed'
        call compare([two%loglike+real(n*p,dp)*log(1.0e100_dp)],[one%loglike],'scale likelihood')
        call compare(reshape(two%means/1.0e100_dp,[3*p]),reshape(one%means,[3*p]),'scale means')
    end do
    ! Check simulation component frequencies, means and variances.
    allocate(draws(80000,p),labels(80000))
    call fit%rvs(draws,info,labels)
    if (info/=gmmix_success .or. .not. all(ieee_is_finite(draws))) error stop 'simulation'
    do j=1,3
        c=count(labels==j)
        if (abs(real(c,dp)/size(labels)-fit%weights(j))>0.012_dp) error stop 'simulation weights'
        do l=1,p
            mu0=sum(draws(:,l),mask=labels==j)/real(c,dp)
            variance=sum((draws(:,l)-mu0)**2,mask=labels==j)/real(c,dp)
            if (abs(mu0-fit%means(j,l))>0.04_dp*sqrt(fit%covariances(l,l,j))) error stop 'simulation mean'
            if (abs(variance/fit%covariances(l,l,j)-1.0_dp)>0.05_dp) error stop 'simulation variance'
        end do
    end do
    ! Singular and repeated observations, invalid input and explicit covariance checks.
    z=4.0_dp
    invalid=gaussian_mixture_fit(z,2,reg_covar=0.0_dp)
    if (invalid%status/=gmmix_singular .or. invalid%valid()) error stop 'singular data'
    one=gaussian_mixture_fit(z,2,reg_covar=1.0e-4_dp)
    if (.not. one%converged) error stop 'regularized constant data'
    invalid=gaussian_mixture_fit(x,0)
    if (invalid%status/=gmmix_invalid .or. invalid%valid()) error stop 'invalid count'
    invalid=gaussian_mixture_fit(x,2,'unknown')
    if (invalid%status/=gmmix_invalid) error stop 'invalid covariance type'
    invalid=gaussian_mixture_fit(x,3,'diag',means_init=fit%means,covariances_init=fit%covariances,weights_init=fit%weights)
    if (invalid%status/=gmmix_invalid) error stop 'invalid structured initialization'
    if (.not. all(ieee_is_nan(fit%score_samples(x(:,:1))))) error stop 'invalid query'
    if (any(fit%predict(x(:,:1))/=0)) error stop 'invalid prediction labels'
    print '(a,i0,a,es13.5)', 'PASS multi-start, selection, scaling, singular inputs and 80000 draws; total checks ', &
        checks,'; maximum scaled error ',worst
contains
    subroutine compare(a,b,where)
        real(dp), intent(in) :: a(:),b(:)
        character(*), intent(in) :: where
        real(dp) :: e
        if(size(a)/=size(b) .or. .not. all(ieee_is_finite(a))) error stop 'invalid comparison'
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        worst=max(worst,e)
        checks=checks+size(a)
        if(e>3.0e-8_dp) then
            print *, 'Case',ic,trim(where),'error',e
            error stop 'reference discrepancy'
        end if
    end subroutine compare
end program test_gaussian_mixture
