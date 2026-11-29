! SPDX-License-Identifier: MIT
program test_gee_qic
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : gee_fit, gee_ar1_fit, gee_nested_fit, gee_unstructured_fit, &
        gee_stationary_fit, gee_results, gee_nested_results, gee_unstructured_results, gee_stationary_results, &
        gee_qic, gee_qic_results, gee_regularized_results
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=16), parameter :: structures(0:1)=[character(len=16)::'independence','exchangeable']
    character(len=16), parameter :: cov_types(3)=[character(len=16)::'robust','naive','bias_reduced']
    type(gee_results) :: fit
    type(gee_nested_results) :: nested
    type(gee_unstructured_results) :: unstructured
    type(gee_stationary_results) :: stationary
    type(gee_regularized_results) :: reg
    type(gee_qic_results) :: a, bq
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),covs(:,:,:),mu(:),xs(:,:),cs(:,:)
    integer, allocatable :: labels(:,:)
    real(dp) :: floor,relax,maxerr,phi,want(4),skip(1),tmp,eta,rs
    integer :: u,v,ncase,nref,c,n,p,k,q,flag,f,i,j,l,kind,checks,ios,nstep,counts(0:5)
    character(len=512) :: path,refpath
    path='test/fixtures/gee_bias_reduced_reference.dat'
    refpath='test/fixtures/gee_qic_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    if (command_argument_count()>1) call get_command_argument(2,refpath)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open GEE fit fixtures'
    open(newunit=v,file=trim(refpath),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open GEE QIC fixtures'
    read(u,*) ncase
    read(v,*) nref
    if (nref/=ncase) error stop 'Fixture count mismatch'
    maxerr=0.0_dp
    checks=0
    counts=0
    do c=1,ncase
        read(u,*) kind,f,n,p,k,q,floor,flag,relax
        counts(kind)=counts(kind)+1
        allocate(x(n,p),y(n),off(n),labels(n,k),b(p),covs(p,p,3),mu(n))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),x(i,:)
        end do
        read(u,*) b
        do j=1,3
            read(u,*) covs(:,:,j)
        end do
        do i=1,3
            read(u,*) skip
        end do
        select case (f)
        case (0)
            mu=matmul(x,b)+off
        case (1)
            mu=1.0_dp/(1.0_dp+exp(-matmul(x,b)-off))
        case (2)
            mu=exp(matmul(x,b)+off)
        end select
        call run_fit('bias_reduced',fit)
        if (fit%status/=0 .or. .not. fit%bias_reduced_available) error stop 'Reference GEE fit failed'
        read(v,*) phi,nstep
        do j=1,3
            do l=1,3
                read(v,*) want
                select case (l)
                case (1)
                    a=gee_qic(y,x,mu,covs(:,:,j),trim(families(f)),phi)
                    bq=fit%qic(y,x,scale=phi,cov_type=trim(cov_types(j)))
                case (2)
                    a=gee_qic(y,x,mu,covs(:,:,j),trim(families(f)),phi,trace_method='independence')
                    bq=fit%qic(y,x,scale=phi,cov_type=trim(cov_types(j)),trace_method='independence')
                case (3)
                    a=gee_qic(y,x,mu,covs(:,:,j),trim(families(f)),phi,n_step=nstep)
                    bq=fit%qic(y,x,scale=phi,cov_type=trim(cov_types(j)),n_step=nstep)
                end select
                if (a%status/=0 .or. bq%status/=0) then
                    print *, c,j,l,trim(a%message),trim(bq%message)
                    error stop 'QIC status'
                end if
                call compare(values(a),want,'external parameters and covariance')
                call compare(values(bq),want,'fitted model and covariance')
                if (bq%cov_type/=cov_types(j) .or. .not. bq%scale_supplied) error stop 'QIC metadata'
                if (bq%df/=p .or. bq%nobs/=n) error stop 'QIC dimensions'
                checks=checks+4
            end do
        end do
        a=fit%qic(y,x,scale=phi)
        bq=fit%qic(y,x,scale=phi,cov_type='bias_reduced')
        call compare(values(a),values(bq),'selected covariance default')
        a=fit%qic(y,x)
        if (a%scale_supplied .or. a%status/=0) error stop 'Default estimated scale'
        bq=fit%qic(y,x,scale=fit%scale)
        call compare(values(a),values(bq),'estimated scale')
        if (mod(c,10)==1) then
            a=gee_qic(y,x,mu,covs(:,:,1),trim(families(f)),phi)
            allocate(xs(n,p),cs(p,p))
            xs=x
            cs=covs(:,:,1)
            do i=1,p
                rs=10.0_dp**(60*(-1)**i)
                xs(:,i)=xs(:,i)*rs
                cs(:,i)=cs(:,i)/rs
                cs(i,:)=cs(i,:)/rs
            end do
            bq=gee_qic(y,xs,mu,cs,trim(families(f)),phi)
            call compare(values(bq),values(a),'coefficient units')
            bq=gee_qic(y(n:1:-1),x(n:1:-1,:),mu(n:1:-1),covs(:,:,1),trim(families(f)),phi)
            call compare(values(bq),values(a),'reordered observations')
            bq=gee_qic(y,x,mu,covs(:,:,1),trim(families(f)),2.0_dp*phi)
            call compare([bq%ql,bq%trace_penalty],[a%ql,a%trace_penalty]/2.0_dp,'common scale')
            deallocate(xs,cs)
        end if
        deallocate(x,y,off,labels,b,covs,mu)
    end do
    close(u)
    close(v)
    ! Exact saturated-normalized QL, and edge cases close to saturation.
    a=gee_qic([0.0_dp,1.0_dp],reshape([1.0_dp,1.0_dp],[2,1]), &
        [0.2_dp,0.7_dp],reshape([0.5_dp],[1,1]),'binomial',1.0_dp)
    call compare([a%ql],[log(0.8_dp)+log(0.7_dp)],'Bernoulli exact QL')
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0e-18_dp],reshape([1.0_dp],[1,1]),'binomial',1.0_dp)
    if (a%status/=0 .or. abs(a%ql/(-1.0e-18_dp)-1.0_dp)>1.0e-14_dp) error stop 'Tiny Bernoulli loss'
    checks=checks+1
    eta=1.0e8_dp+1.0e-6_dp
    tmp=eta-1.0e8_dp
    a=gee_qic([1.0e8_dp],reshape([1.0_dp],[1,1]),[eta],reshape([1.0_dp],[1,1]),'poisson',1.0_dp)
    if (a%status/=0 .or. abs(a%ql/(-0.5_dp*tmp**2/1.0e8_dp)-1.0_dp)>1.0e-13_dp) error stop 'Tiny Poisson loss'
    checks=checks+1
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[0.25_dp],reshape([1.0_dp],[1,1]),'poisson',2.0_dp)
    call compare(values(a),[-0.125_dp,0.3125_dp,2.25_dp,0.03125_dp],'Poisson zero response')
    a=gee_qic([1.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp],reshape([1.0_dp],[1,1]),'poisson',1.0_dp)
    call compare(values(a),[0.0_dp,2.0_dp,2.0_dp,1.0_dp],'Saturated Poisson')
    ! Invalid domains, numerical settings, covariance, and fit status.
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[0.0_dp],reshape([1.0_dp],[1,1]),'poisson',1.0_dp)
    call invalid(a)
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp],reshape([1.0_dp],[1,1]),'binomial',1.0_dp)
    call invalid(a)
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp],reshape([1.0_dp],[1,1]),'gaussian',0.0_dp)
    call invalid(a)
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp],reshape([1.0_dp],[1,1]),'gaussian',1.0_dp,n_step=1)
    call invalid(a)
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp],reshape([1.0_dp],[1,1]),'gaussian',1.0_dp,trace_method='bad')
    call invalid(a)
    a=gee_qic([0.0_dp],reshape([1.0_dp],[1,1]),[1.0_dp], &
        reshape([ieee_value(0.0_dp,ieee_quiet_nan)],[1,1]),'gaussian',1.0_dp)
    call invalid(a)
    a=reg%qic([0.0_dp],reshape([1.0_dp],[1,1]))
    call invalid(a)
    allocate(x(6,1),y(6))
    x=1.0_dp
    y=[1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp]
    fit=gee_fit(y,x,[1,1,2,2,3,3])
    a=fit%qic(y,x,cov_type='bias_reduced')
    call invalid(a)
    a=fit%qic(y(:5),x(:5,:))
    call invalid(a)
    fit=gee_fit(y,x,[1,1,1,1,1,1])
    a=fit%qic(y,x)
    call invalid(a)
    a=fit%qic(y,x,cov_type='naive')
    if (a%status/=0) error stop 'One cluster naive covariance'
    checks=checks+1
    deallocate(x,y)
    ! Linear observation memory: 60000 rows, two predictors.
    n=60000
    allocate(x(n,2),y(n),mu(n))
    x(:,1)=1.0_dp
    x(:,2)=0.0_dp
    x(1:n:2,2)=1.0_dp
    y=1.0_dp
    mu=2.0_dp
    a=gee_qic(y,x,mu,reshape([2.0_dp,0.0_dp,0.0_dp,3.0_dp],[2,2]),'gaussian',2.0_dp)
    call compare(values(a),[-15000.0_dp,240000.0_dp,30004.0_dp,105000.0_dp],'large Gaussian')
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' GEE QIC datasets, checks=',checks,', max scaled error=',maxerr
    print *, 'Working-structure case counts:',counts
contains
    function values(res) result(out)
        type(gee_qic_results), intent(in) :: res
        real(dp) :: out(4)
        if (res%status/=0) error stop res%message
        out=[res%ql,res%qic,res%qicu,res%trace_penalty]
    end function values
    subroutine invalid(res)
        type(gee_qic_results), intent(in) :: res
        if (res%status==0 .or. .not. ieee_is_nan(res%qic)) error stop 'Invalid QIC input accepted'
        checks=checks+1
    end subroutine invalid
    subroutine run_fit(cov_type,res)
        character(len=*), intent(in) :: cov_type
        type(gee_results), intent(out) :: res
        select case(kind)
        case(0,1)
            res=gee_fit(y,x,labels(:,1),family=trim(families(f)),cov_struct=trim(structures(kind)), &
                offset=off,tol=1.0e-11_dp,max_iter=1000,cov_type=cov_type)
        case(2)
            res=gee_ar1_fit(y,x,labels(:,1),family=trim(families(f)),offset=off, &
                tol=1.0e-11_dp,max_iter=250,cov_type=cov_type)
        case(3)
            nested=gee_nested_fit(y,x,labels(:,1),labels(:,2:k),family=trim(families(f)),offset=off, &
                min_residual=floor,tol=1.0e-11_dp,max_iter=500,cov_type=cov_type)
            res=nested%gee_results
        case(4)
            unstructured=gee_unstructured_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,min_eigen=floor,ddof=flag,relaxation=relax,tol=1.0e-11_dp,max_iter=1000,cov_type=cov_type)
            res=unstructured%gee_results
        case(5)
            stationary=gee_stationary_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,max_lag=q,grid=flag==1,min_eigen=floor,relaxation=relax,tol=1.0e-11_dp, &
                max_iter=1000,cov_type=cov_type)
            res=stationary%gee_results
        end select
    end subroutine run_fit
    subroutine compare(actual,want,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: want(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(want)) error stop 'Reference dimension mismatch'
        if (.not. all(ieee_is_finite(actual))) then
            print *, 'Case',c,trim(label),'nonfinite'
            error stop 'Nonfinite GEE QIC result'
        end if
        err=maxval(abs(actual-want)/max(1.0_dp,abs(actual),abs(want)))
        maxerr=max(maxerr,err)
        checks=checks+size(want)
        if (err>2.0e-7_dp) then
            print *, 'Case',c,'structure',kind,trim(label),err
            print *, 'Actual',actual
            print *, 'Expected',want
            error stop 'GEE QIC mismatch'
        end if
    end subroutine compare
end program test_gee_qic
