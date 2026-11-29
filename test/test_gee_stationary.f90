! SPDX-License-Identifier: MIT
program test_gee_stationary
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels, only : gee_stationary_fit, gee_stationary_results
    implicit none
    integer, parameter :: dp=real64
    type(gee_stationary_results) :: fit,rev
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),mu(:),raw(:),r(:),naive(:,:),robust(:,:)
    integer, allocatable :: groups(:),time(:),gc(:),order(:)
    integer(int64), allocatable :: counts(:)
    real(dp) :: floor,scale,maxerr,shrink,relax,expected
    integer :: u,ncase,c,n,p,q,i,f,grid,checks,ios,projected
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=512) :: path
    path='test/fixtures/gee_stationary_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open stationary GEE fixtures'
    read(u,*) ncase
    checks=0
    maxerr=0.0_dp
    projected=0
    do c=1,ncase
        read(u,*) f,n,p,q,grid,floor,relax
        allocate(x(n,p),y(n),off(n),groups(n),time(n),b(p),mu(n),raw(0:q),r(0:q),counts(0:q),gc(0:q), &
            naive(p,p),robust(p,p),order(n))
        do i=1,n
            read(u,*) groups(i),time(i),y(i),off(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) mu
        read(u,*) raw
        read(u,*) r
        read(u,*) counts
        read(u,*) gc
        read(u,*) shrink
        read(u,*) scale
        read(u,*) naive
        read(u,*) robust
        fit=gee_stationary_fit(y,x,groups,time,family=trim(families(f)),offset=off, &
            max_lag=q,grid=grid==1,min_eigen=floor,relaxation=relax,tol=1.0e-11_dp,max_iter=1000)
        if (fit%status/=0) then
            print *, 'Case',c,fit%status,trim(fit%message),fit%score_inf_norm
            error stop 'Stationary GEE failed'
        end if
        call compare(fit%params,b,'coefficients')
        call compare(fit%fittedvalues,mu,'means')
        call compare(fit%predict(x,off),mu,'predict')
        call compare(fit%raw_correlation,raw,'raw correlation')
        call compare(fit%correlation,r,'working correlation')
        call compare([fit%pearson_scale,fit%shrinkage],[scale,shrink],'scale and shrinkage')
        call compare(reshape(fit%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
        call compare(reshape(fit%cov_robust,[p*p]),reshape(robust,[p*p]),'robust covariance')
        call compare(fit%bse,sqrt([(robust(i,i),i=1,p)]),'SE')
        if (any(fit%pair_counts/=counts)) error stop 'Pair counts'
        if (any(fit%lag_group_counts/=gc)) error stop 'Lag cluster counts'
        if (fit%unsupported_lags/=count(gc(1:)==0)) error stop 'Unsupported lags'
        if (lbound(fit%correlation,1)/=0 .or. lbound(fit%pair_counts,1)/=0) error stop 'Lag indexing'
        if (fit%projected .neqv. (shrink>1.0e-12_dp)) error stop 'Projection flag'
        if (fit%projected) projected=projected+1
        if (.not. ieee_is_nan(fit%dep_params)) error stop 'Scalar dep_params should be undefined'
        checks=checks+2*(q+1)+4
        if (mod(c,3)==1) then
            order=[(n+1-i,i=1,n)]
            rev=gee_stationary_fit(y(order),x(order,:),-13-3*groups(order), &
                11+time(order),family=trim(families(f)),offset=off(order), &
                max_lag=q,grid=grid==1,min_eigen=floor,relaxation=relax,tol=1.0e-11_dp,max_iter=1000)
            if (rev%status/=0) error stop 'Reversed fit failed'
            call compare(rev%params,fit%params,'reordered parameters')
            call compare(rev%correlation,fit%correlation,'reordered correlation')
            call compare(reshape(rev%cov_robust,[p*p]),reshape(fit%cov_robust,[p*p]),'reordered covariance')
        end if
        deallocate(x,y,off,groups,time,b,mu,raw,r,counts,gc,naive,robust,order)
    end do
    close(u)
    ! Two very long clusters. Dense storage would require >7GB per 30,000-row matrix.
    n=60000
    allocate(x(n,1),y(n),groups(n),time(n))
    x=1.0_dp
    do i=1,n
        groups(i)=(i-1)/30000
        time(i)=mod(i-1,30000)
        y(i)=2.0_dp+0.3_dp*real(2*groups(i)-1,dp)
    end do
    fit=gee_stationary_fit(y,x,groups,time,max_lag=1,min_eigen=0.1_dp)
    if (fit%status/=0) error stop 'Long-cluster fit'
    call compare(fit%params,[2.0_dp],'long-cluster mean')
    expected=0.9_dp/(2.0_dp*cos(acos(-1.0_dp)/30001.0_dp))
    call compare(fit%raw_correlation,[1.0_dp,1.0_dp],'long-cluster raw')
    call compare(fit%correlation,[1.0_dp,expected],'long-cluster working')
    if (any(fit%pair_counts/=[60000_int64,59998_int64])) error stop 'Long-cluster pair count'
    checks=checks+2
    ! Widely separated signed integer times must not overflow the distance computation.
    groups(:4)=[1,1,2,2]
    time(:4)=[-huge(1),huge(1),-huge(1),huge(1)]
    y(:4)=[0.0_dp,1.0_dp,2.0_dp,3.0_dp]
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),time(:4),max_lag=3)
    if (fit%status/=0 .or. fit%unsupported_lags/=3) error stop 'Extreme times'
    call compare(fit%correlation,[1.0_dp,0.0_dp,0.0_dp,0.0_dp],'absent lags')
    call compare(fit%params,[1.5_dp],'independence mean')
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),grid=.true.,max_lag=3,min_eigen=1.0_dp)
    if (fit%status/=0 .or. fit%unsupported_lags/=2) error stop 'Short grid'
    call compare(fit%correlation,[1.0_dp,0.0_dp,0.0_dp,0.0_dp],'forced independence')
    call compare([fit%shrinkage],[1.0_dp],'forced shrinkage')
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),grid=.true.,max_lag=0)
    if (fit%status/=0 .or. size(fit%correlation)/=1) error stop 'Zero lags'
    call compare(fit%params,[1.5_dp],'zero lag independence')
    y(:4)=2.0_dp
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),grid=.true.)
    if (fit%status/=0 .or. .not. fit%zero_variance) error stop 'Exact fit'
    call compare(fit%correlation,[1.0_dp,0.0_dp],'exact fit correlation')
    groups(:4)=1
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),grid=.true.)
    if (fit%status/=0 .or. fit%robust_inference_available) error stop 'Single cluster'
    if (.not. all(ieee_is_nan(fit%bse))) error stop 'Single cluster SE'
    time(:4)=[0,0,1,2]
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),time(:4))
    if (fit%status/=1) error stop 'Duplicate time'
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4))
    if (fit%status/=1) error stop 'Missing time'
    fit=gee_stationary_fit(y(:4),x(:4,:),groups(:4),grid=.true.,max_lag=-1)
    if (fit%status/=1) error stop 'Negative lag'
    checks=checks+10
    print *, 'PASS stationary GEE:',ncase,' datasets,',projected,' projected,',checks,' checks; max scaled error',maxerr
contains
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'Reference length mismatch'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (.not. (err<=1.0e-7_dp)) then
            print *, 'Case',c,trim(label),err,a,b
            error stop 'Reference mismatch'
        end if
        checks=checks+size(a)
        maxerr=max(maxerr,err)
    end subroutine compare
end program test_gee_stationary
