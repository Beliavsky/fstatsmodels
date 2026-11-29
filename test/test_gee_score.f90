! SPDX-License-Identifier: MIT
program test_gee_score
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels, only: gee_fit, gee_ar1_fit, gee_nested_fit, gee_unstructured_fit, &
        gee_stationary_fit, gee_results, gee_nested_results, gee_unstructured_results, gee_stationary_results, &
        gee_compare_score_test, gee_score_test, gee_score_test_result
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=16), parameter :: structures(0:1)=[character(len=16)::'independence','exchangeable']
    class(gee_results), allocatable :: fit
    type(gee_score_test_result) :: a,btest
    real(dp), allocatable :: x(:,:),y(:),off(:),z(:,:),zz(:,:)
    integer, allocatable :: labels(:,:)
    real(dp) :: floor,relax,maxerr,want(2),skip,err
    integer :: u,v,ncase,nref,c,n,p,k,q,flag,f,i,j,kind,checks,ios,nz,nzrow,counts(0:5)
    character(len=512) :: path,refpath
    path='test/fixtures/gee_bias_reduced_reference.dat'
    refpath='test/fixtures/gee_score_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    if (command_argument_count()>1) call get_command_argument(2,refpath)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open GEE null fixtures'
    open(newunit=v,file=trim(refpath),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open GEE score fixtures'
    read(u,*) ncase
    read(v,*) nref
    if (nref/=ncase) error stop 'Fixture count mismatch'
    maxerr=0.0_dp
    checks=0
    counts=0
    do c=1,ncase
        read(u,*) kind,f,n,p,k,q,floor,flag,relax
        counts(kind)=counts(kind)+1
        allocate(x(n,p),y(n),off(n),labels(n,k))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),x(i,:)
        end do
        do j=1,7
            read(u,*) skip
        end do
        read(v,*) nzrow,nz
        if (nzrow/=n) error stop 'Fixture row mismatch'
        allocate(z(n,nz),zz(n,nz+2))
        do i=1,n
            read(v,*) z(i,:)
        end do
        read(v,*) want
        select case(kind)
        case(0,1)
            allocate(fit,source=gee_fit(y,x,labels(:,1),family=trim(families(f)), &
                cov_struct=trim(structures(kind)),offset=off,tol=1.0e-11_dp,max_iter=1000))
        case(2)
            allocate(fit,source=gee_ar1_fit(y,x,labels(:,1),family=trim(families(f)),offset=off, &
                tol=1.0e-11_dp,max_iter=250))
        case(3)
            allocate(fit,source=gee_nested_fit(y,x,labels(:,1),labels(:,2:k),family=trim(families(f)), &
                offset=off,min_residual=floor,tol=1.0e-11_dp,max_iter=500))
        case(4)
            allocate(fit,source=gee_unstructured_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,min_eigen=floor,ddof=flag,relaxation=relax,tol=1.0e-11_dp,max_iter=1000))
        case(5)
            allocate(fit,source=gee_stationary_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,max_lag=q,grid=flag==1,min_eigen=floor,relaxation=relax,tol=1.0e-11_dp,max_iter=1000))
        end select
        if (fit%status/=0) error stop 'Null GEE fit failed'
        a=run_test(z)
        call verify(a,want)
        ! Reorder, rescale, duplicate and include a null predictor: same test.
        zz(:,1)=x(:,1)
        do j=1,nz
            zz(:,j+1)=z(:,nz-j+1)*10.0_dp**(30*(-1)**j)
        end do
        zz(:,nz+2)=z(:,1)
        btest=run_test(zz)
        call verify(btest,want)
        btest=run_test(x)
        if (btest%status/=3.or.btest%df/=0.or..not.ieee_is_nan(btest%pvalue)) error stop 'Redundant alternatives'
        checks=checks+1
        deallocate(fit,x,y,off,labels,z,zz)
    end do
    close(u)
    close(v)
    ! Long-cluster, exact-null analytical test. Independent cluster score
    ! covariance is sum of squares of the per-cluster added-predictor scores.
    n=60000
    allocate(x(n,1),y(n),z(n,1),labels(n,1))
    x=1.0_dp
    do i=1,n
        labels(i,1)=(i-1)/30000+1
        z(i,1)=real(2*mod(i,2)-1,dp)
    end do
    y=2.0_dp+z(:,1)*real(labels(:,1),dp)
    allocate(fit,source=gee_fit(y,x,labels(:,1)))
    a=gee_score_test(fit,y,x,z,labels(:,1))
    if (a%status/=0.or.a%df/=1) error stop 'Large sample score test'
    if (abs(a%statistic-1.8_dp)>1.0e-11_dp) error stop 'Large sample analytical statistic'
    checks=checks+1
    ! Singular score covariance, with exactly zero residuals.
    fit%fittedvalues=y
    btest=gee_score_test(fit,y,x,z,labels(:,1))
    if (btest%status/=4) error stop 'Singular covariance must be flagged'
    checks=checks+1
    deallocate(fit,x,y,z,labels)
    print *, 'PASS GEE score:',ncase,'datasets; structures:',counts
    print *, 'Checks:',checks,'maximum scaled error:',maxerr
contains
    function run_test(znew) result(res)
        real(dp), intent(in) :: znew(:,:)
        type(gee_score_test_result) :: res
        select case(kind)
        case(0,1,2)
            res=gee_score_test(fit,y,x,znew,labels(:,1))
        case(3)
            res=gee_compare_score_test(fit,y,x,znew,labels(:,1),dep_data=labels(:,2:k))
        case(4,5)
            res=gee_score_test(fit,y,x,znew,labels(:,1),time=labels(:,2))
        end select
    end function
    subroutine verify(res,expected)
        type(gee_score_test_result), intent(in) :: res
        real(dp), intent(in) :: expected(2)
        if (res%status/=0.or.res%df/=nz.or.res%rank_null/=p.or.res%rank_full/=p+nz) then
            print *,c,kind,f,res%status,res%df,trim(res%message)
            error stop 'Score test status'
        end if
        err=maxval(abs([res%statistic,res%pvalue]-expected)/max(1.0_dp,abs(expected)))
        if (err>5.0e-7_dp) then
            print *,c,kind,f,res%statistic,res%pvalue,expected,err
            error stop 'Score numerical mismatch'
        end if
        maxerr=max(maxerr,err)
        checks=checks+5
    end subroutine
end program
