! Direct numerical regression against Python statsmodels.tsa.tsatools.
program test_tsatools
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : lagmat, lagmat_result, lagmat_results, lagmat2ds, add_trend, detrend
    implicit none
    integer, parameter :: dp = real64
    real(dp), allocatable :: x(:,:), y(:,:), leads(:,:), expected(:,:), expected_leads(:,:), z(:)
    type(lagmat_results) :: result
    character(len=20) :: trimming, original, trend, policy
    character(len=512) :: path
    integer :: ncase, icase, kind, n, v, k0, kex, drop, prepend, degree, axis, nr, nc, lr, lc, s
    integer :: i, unit, failures, checks
    real(dp) :: tol, err, worst

    if (command_argument_count() > 0) then
        call get_command_argument(1, path)
    else
        path='test/fixtures/tsatools_reference.dat'
    end if
    open(newunit=unit, file=trim(path), status='old', action='read')
    read(unit,*) ncase
    failures=0
    checks=0
    worst=0.0_dp
    tol=1.0e-9_dp
    do icase=1,ncase
        read(unit,*) kind,n,v,k0,kex,drop,trimming,original,trend,prepend,policy,degree,axis,nr,nc,lr,lc
        allocate(x(n,v),expected(nr,nc),expected_leads(lr,lc))
        do i=1,n
            read(unit,*) x(i,:)
        end do
        do i=1,nr
            if (nc > 0) read(unit,*) expected(i,:)
        end do
        do i=1,lr
            if (lc > 0) read(unit,*) expected_leads(i,:)
        end do
        select case(kind)
        case(1)
            if (v == 1) then
                y=lagmat(x(:,1),k0,trim=trimming,original=original,leads=leads,status=s)
                result=lagmat_result(x(:,1),k0,trim=trimming,original=original)
            else
                y=lagmat(x,k0,trim=trimming,original=original,leads=leads,status=s)
                result=lagmat_result(x,k0,trim=trimming,original=original)
            end if
            call test_result(result%lags, expected, 'lagmat_result')
            call test_result(result%leads, expected_leads, 'lagmat_result leads')
            checks=checks+1
            if (result%status /= 0) then
                failures=failures+1
                print *, 'result status failure case',icase
            end if
            call test_result(leads, expected_leads, 'lagmat leads')
        case(2)
            if (v == 1) then
                y=lagmat2ds(x(:,1),k0,maxlagex=kex,dropex=drop,trim=trimming,status=s)
            else
                y=lagmat2ds(x,k0,maxlagex=kex,dropex=drop,trim=trimming,status=s)
            end if
        case(3)
            if (v == 1) then
                y=add_trend(x(:,1),trend=trend,prepend=prepend/=0,has_constant=policy,status=s)
            else
                y=add_trend(x,trend=trend,prepend=prepend/=0,has_constant=policy,status=s)
            end if
        case(4)
            if (v == 1) then
                z=detrend(x(:,1),order=degree,status=s)
                allocate(y(size(z),1))
                y(:,1)=z
            else
                y=detrend(x,order=degree,axis=axis,status=s)
            end if
        end select
        checks=checks+1
        if (s/=0) then
            failures=failures+1
            if (failures<12) print *, 'status failure in case',icase,kind,s
        end if
        call test_result(y,expected,'main')
        deallocate(x,expected,expected_leads,y)
        if (allocated(leads)) deallocate(leads)
        if (allocated(z)) deallocate(z)
    end do
    close(unit)

    allocate(x(4,2))
    x(:,1)=[1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    x(:,2)=[2.0_dp,2.0_dp,2.0_dp,2.0_dp]
    y=lagmat(x,4,status=s)
    call expect_error(s,'invalid lag')
    y=lagmat(x,1,trim='invalid',status=s)
    call expect_error(s,'invalid trim')
    y=lagmat(x,1,original='invalid',status=s)
    call expect_error(s,'invalid original')
    y=lagmat2ds(x,2,dropex=-1,status=s)
    call expect_error(s,'invalid dropex')
    y=add_trend(x,has_constant='raise',status=s)
    call expect_error(s,'existing constant')
    y=detrend(x,order=-1,status=s)
    call expect_error(s,'negative detrend order')
    y=detrend(x,axis=3,status=s)
    call expect_error(s,'invalid detrend axis')
    print '(a,i0,a,i0,a,es12.4)', 'PASS tsatools ',ncase,' datasets, ',checks,' checks, max scaled discrepancy=',worst
    if (failures>0) error stop 'tsatools regression failed'
contains
    subroutine test_result(actual, reference, tag)
        real(dp), intent(in) :: actual(:,:)     !! Observed data
        real(dp), intent(in) :: reference(:,:)  !! Python expected data
        character(len=*), intent(in) :: tag     !! Test identity
        real(dp) :: delta
        integer :: j,k
        checks=checks+2
        if (size(actual,1)/=size(reference,1) .or. size(actual,2)/=size(reference,2)) then
            failures=failures+1
            if (failures < 20) print *, 'Dimension failure ',icase,tag,shape(actual),shape(reference)
            return
        end if
        do j=1,size(reference,2)
            do k=1,size(reference,1)
                delta=abs(actual(k,j)-reference(k,j))/(1.0_dp+abs(reference(k,j)))
                checks=checks+1
                worst=max(worst,delta)
                if (delta>tol) then
                    failures=failures+1
                    if (failures < 20) print *, 'Mismatch',icase,tag,k,j,actual(k,j),reference(k,j),delta
                end if
            end do
        end do
    end subroutine test_result
    subroutine expect_error(st,tag)
        integer, intent(in) :: st                !! Error status
        character(len=*), intent(in) :: tag     !! Test identity
        checks=checks+1
        if (st==0) then
            failures=failures+1
            print *, 'Expected error:',tag
        end if
    end subroutine expect_error
end program test_tsatools
