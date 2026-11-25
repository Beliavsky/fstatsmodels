program test_gee_ar1
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_ar1_fit, gee_ar1_pearson_correlation, gee_results
    implicit none
    integer, parameter :: dp=real64
    type(gee_results) :: res
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),fitted(:),cov(:,:),naive(:,:)
    integer, allocatable :: group(:)
    integer :: unit,ios,ncases,k,fam,n,p,i,ncomp
    real(dp) :: rho,scale,err,maxerr
    character(len=512) :: fn
    character(len=16) :: family
    call get_command_argument(1,fn)
    if (len_trim(fn)==0) fn='test/fixtures/gee_ar1_reference.dat'
    open(newunit=unit,file=trim(fn),status='old',iostat=ios)
    if (ios/=0) error stop 'Reference fixture was not found'
    read(unit,*) ncases
    maxerr=0.0_dp
    ncomp=0
    do k=1,ncases
        read(unit,*) fam,n,p
        allocate(x(n,p),y(n),off(n),group(n),b(p),fitted(n),cov(p,p),naive(p,p))
        do i=1,n
            read(unit,*) group(i),y(i),off(i),x(i,:)
        end do
        read(unit,*) b(:),rho,scale
        do i=1,p
            read(unit,*) cov(i,:)
        end do
        do i=1,p
            read(unit,*) naive(i,:)
        end do
        do i=1,n
            read(unit,*) fitted(i)
        end do
        select case (fam)
        case (1)
            family='gaussian'
        case (2)
            family='binomial'
        case (3)
            family='poisson'
        case default
            error stop 'Unsupported reference family'
        end select
        res=gee_ar1_fit(y,x,group,family=family,offset=off,max_iter=250,tol=1.0e-11_dp)
        if (res%status/=0) then
            print *, 'Case', k, 'failed: ',trim(res%message), 'iterations',res%iterations
            error stop 'AR1 GEE fit failed'
        end if
        call compare(res%params,b,'regression parameters')
        call compare([res%dep_params,res%scale],[rho,scale],'association and scale')
        call compare(reshape(res%cov_robust,[p*p]),reshape(cov,[p*p]),'robust covariance')
        call compare(reshape(res%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
        call compare(res%fittedvalues,fitted,'fitted mean')
        call compare(res%predict(x,offset=off),fitted,'out-of-sample prediction')
        if (abs(res%dep_params)>0.98_dp) error stop 'AR1 parameter outside admissible range'
        deallocate(x,y,off,group,b,fitted,cov,naive)
    end do
    close(unit)
    res=gee_ar1_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]),[1,2])
    if (res%status==0) error stop 'Invalid group length accepted'
    res=gee_ar1_fit([0.0_dp,1.0_dp,0.0_dp,1.0_dp], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]),[1,1,2,2],family='invalid')
    if (res%status==0) error stop 'Invalid response family accepted'
    err=gee_ar1_pearson_correlation([1.0_dp,-1.0_dp,1.0_dp,-1.0_dp],[1,1,2,2],2)
    if (abs(err+1.0_dp)>1.0e-13_dp) error stop 'AR1 correlation moment mismatch'
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncases, &
        ' GEE AR1 reference models, comparisons=',ncomp,', maximum scaled error=',maxerr
contains
    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual(:)     !! calculated values
        real(dp), intent(in) :: expected(:)   !! Python reference values
        character(len=*), intent(in) :: label !! diagnostic component
        real(dp) :: d
        if (size(actual)/=size(expected)) error stop 'AR1 fixture dimension mismatch'
        d=maxval(abs(actual-expected)/max(1.0_dp,abs(actual),abs(expected)))
        maxerr=max(maxerr,d)
        ncomp=ncomp+size(expected)
        if (d>6.0e-6_dp) then
            print *, 'Case',k,' family',fam,trim(label),' max discrepancy',d
            print *, 'Fortran',actual(1:min(size(actual),8))
            print *, 'Python ',expected(1:min(size(expected),8))
            error stop 'GEE AR1 disagrees with Python'
        end if
    end subroutine compare
end program test_gee_ar1
