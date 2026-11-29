! SPDX-License-Identifier: MIT
program test_gee_unstructured
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : gee_unstructured_fit, gee_unstructured_results
    implicit none
    integer, parameter :: dp=real64
    type(gee_unstructured_results) :: fit,rev
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),mu(:),raw(:,:),r(:,:),naive(:,:),robust(:,:)
    integer, allocatable :: groups(:),time(:),counts(:,:),order(:)
    real(dp) :: floor,scale,maxerr,shrink,relax
    integer :: u,ncase,c,n,p,q,i,j,f,ddof,checks,ios,sparse,projected
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=512) :: path
    path='test/fixtures/gee_unstructured_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open unstructured GEE fixtures'
    read(u,*) ncase
    checks=0
    maxerr=0.0_dp
    sparse=0
    projected=0
    do c=1,ncase
        read(u,*) f,n,p,q,floor,ddof,relax
        allocate(x(n,p),y(n),off(n),groups(n),time(n),b(p),mu(n),raw(q,q),r(q,q),counts(q,q), &
            naive(p,p),robust(p,p),order(n))
        do i=1,n
            read(u,*) groups(i),time(i),y(i),off(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) mu
        read(u,*) raw
        read(u,*) r
        read(u,*) counts
        read(u,*) shrink
        read(u,*) scale
        read(u,*) naive
        read(u,*) robust
        fit=gee_unstructured_fit(y,x,groups,time,family=trim(families(f)),offset=off, &
            min_eigen=floor,ddof=ddof,relaxation=relax,tol=1.0e-11_dp,max_iter=1000)
        if (fit%status/=0) then
            print *, 'Case',c,fit%status,trim(fit%message)
            error stop 'Unstructured GEE failed'
        end if
        call compare(fit%params,b,'coefficients')
        call compare(fit%fittedvalues,mu,'means')
        call compare(fit%predict(x,off),mu,'predict')
        call compare(reshape(fit%raw_correlation,[q*q]),reshape(raw,[q*q]),'raw correlation')
        call compare(reshape(fit%correlation,[q*q]),reshape(r,[q*q]),'working correlation')
        call compare([fit%pearson_scale,fit%shrinkage],[scale,shrink],'scale and shrinkage')
        call compare(reshape(fit%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
        call compare(reshape(fit%cov_robust,[p*p]),reshape(robust,[p*p]),'robust covariance')
        call compare(fit%bse,sqrt([(robust(i,i),i=1,p)]),'SE')
        if (any(fit%pair_counts/=counts)) error stop 'Pair counts'
        if (fit%projected .neqv. (shrink>1.0e-12_dp)) error stop 'Projection flag'
        if (any(fit%occasions/=[(100001*(i-1)-93000,i=1,q)])) error stop 'Occasion mapping'
        j=0
        do i=2,q
            j=j+count(counts(i,:i-1)<=ddof)
        end do
        if (fit%sparse_pairs/=j) error stop 'Sparse counts'
        if (j>0) sparse=sparse+1
        if (fit%projected) projected=projected+1
        if (.not. ieee_is_nan(fit%dep_params)) error stop 'Scalar dep_params should be undefined'
        checks=checks+q*q+q+3
        if (mod(c,3)==1) then
            order=[(n+1-i,i=1,n)]
            rev=gee_unstructured_fit(y(order),x(order,:),-13-3*groups(order), &
                11+2*time(order),family=trim(families(f)),offset=off(order), &
                min_eigen=floor,ddof=ddof,relaxation=relax,tol=1.0e-11_dp,max_iter=1000)
            if (rev%status/=0) error stop 'Reversed fit failed'
            call compare(rev%params,fit%params,'reordered parameters')
            call compare(reshape(rev%correlation,[q*q]),reshape(fit%correlation,[q*q]),'reordered correlation')
            call compare(reshape(rev%cov_robust,[p*p]),reshape(fit%cov_robust,[p*p]),'reordered covariance')
        end if
        deallocate(x,y,off,groups,time,b,mu,raw,r,counts,naive,robust,order)
    end do
    close(u)
    ! Large number of independent clusters, exact known least squares coefficients.
    n=60000
    allocate(x(n,2),y(n),groups(n),time(n))
    x(:,1)=1.0_dp
    do i=1,n
        groups(i)=(i-1)/3
        time(i)=mod(i-1,3)
        x(i,2)=real(time(i)-1,dp)
        y(i)=2.0_dp+0.25_dp*x(i,2)+0.3_dp*real(2*mod(groups(i),2)-1,dp)
    end do
    fit=gee_unstructured_fit(y,x,groups,time,min_eigen=0.01_dp)
    if (fit%status/=0) then
        print *, fit%status,trim(fit%message)
        error stop 'Large unstructured GEE'
    end if
    call compare(fit%params,[2.0_dp,0.25_dp],'large fit')
    if (any(fit%pair_counts/=20000)) error stop 'Large pair count'
    if (fit%n_groups/=20000) error stop 'Groups'
    if (.not. fit%projected) error stop 'Expected rank-one correlation projection'
    call compare([fit%shrinkage],[0.01_dp],'rank-one shrinkage')
    call compare(reshape(fit%correlation,[9]), &
        [1.0_dp,0.99_dp,0.99_dp,0.99_dp,1.0_dp,0.99_dp,0.99_dp,0.99_dp,1.0_dp],'rank-one correlation')
    checks=checks+11
    fit=gee_unstructured_fit(y,x,groups,time,min_eigen=1.0_dp)
    if (fit%status/=0) error stop 'Forced independence'
    call compare([fit%shrinkage],[1.0_dp],'forced independence shrinkage')
    call compare(reshape(fit%correlation,[9]),[1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp, &
        0.0_dp,0.0_dp,1.0_dp],'forced independence correlation')
    ! Explicit no-overlap occasions and exactly zero occasion variance.
    ! Intercept only, balanced residuals; time 1 has no residual variation.
    do i=1,24
        groups(i)=(i-1)/2
        time(i)=mod(i-1,2)+mod(groups(i),2)
        if (time(i)==1) then
            y(i)=2.0_dp
        else
            y(i)=2.0_dp+0.5_dp*real(2*mod(groups(i)/2,2)-1,dp)
        end if
    end do
    fit=gee_unstructured_fit(y(:24),x(:24,1:1),groups(:24),time(:24))
    if (fit%status/=0) error stop 'Zero variance occasion'
    call compare(fit%params,[2.0_dp],'zero variance coefficient')
    if (fit%pair_counts(1,3)/=0) error stop 'Unobserved pair'
    if (fit%sparse_pairs/=1) error stop 'Sparse pair count'
    if (fit%zero_variance_occasions/=1) error stop 'Zero variance count'
    call compare(reshape(fit%correlation,[9]),[1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp, &
        0.0_dp,0.0_dp,1.0_dp],'zero variance and unobserved pairs')
    checks=checks+3
    ! Exact Gaussian fit, using distinct time and group labels.
    do i=1,60
        groups(i)=(i-1)/3
        time(i)=mod(i-1,3)
        x(i,:)=[1.0_dp,sin(real(i,dp))]
    end do
    y(:60)=0.7_dp+0.3_dp*x(:60,2)
    fit=gee_unstructured_fit(y(:60),x(:60,:),groups(:60),time(:60))
    if (fit%status/=0) error stop 'Exact fit'
    call compare(fit%params,[0.7_dp,0.3_dp],'exact fit')
    call compare(reshape(fit%correlation,[9]),[1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp, &
        0.0_dp,0.0_dp,1.0_dp],'exact fit correlation')
    ! Single independent cluster, model still estimable, robust inference unavailable.
    groups(:6)=0
    time(:6)=[(i,i=1,6)]
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6),min_eigen=0.1_dp)
    if (fit%status/=0) error stop 'Single cluster fit'
    if (fit%robust_inference_available .or. .not. all(ieee_is_nan(fit%bse))) error stop 'Single cluster inference'
    ! Validation.
    time(2)=time(1)
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6))
    if (fit%status/=1) error stop 'Duplicate occasion'
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:5))
    if (fit%status/=1) error stop 'Time length'
    time(:6)=[(i,i=1,6)]
    fit=gee_unstructured_fit(y(:6),x(:6,:),[(i,i=1,6)],time(:6))
    if (fit%status/=1) error stop 'No within-cluster pairs'
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6),family='binomial')
    if (fit%status/=1) error stop 'Invalid Bernoulli'
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6),ddof=-1)
    if (fit%status/=1) error stop 'Invalid ddof'
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6),min_eigen=0.0_dp)
    if (fit%status/=1) error stop 'Invalid eigenvalue floor'
    x(:6,2)=1.0_dp
    fit=gee_unstructured_fit(y(:6),x(:6,:),groups(:6),time(:6))
    if (fit%status/=1) error stop 'Singular design'
    checks=checks+8
    print '(a,i0,a,i0,a,es12.4)', 'PASS unstructured GEE: ',ncase,' cases, ',checks,' checks; max scaled error ',maxerr
    print '(a,i0,a,i0)', 'Projected cases: ',projected,', sparse off-diagonal cases: ',sparse
contains
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'Shape mismatch'
        if (.not. all(ieee_is_finite(a))) error stop 'Nonfinite actual values'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (err>2.0e-7_dp) then
            print *, 'Case',c,label,err
            error stop 'Reference mismatch'
        end if
        checks=checks+size(a)
        maxerr=max(maxerr,err)
    end subroutine compare
end program test_gee_unstructured
