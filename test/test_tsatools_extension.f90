! Regression tests for add_lag and selected-lag lagmat.
program test_tsatools_extension
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : add_lag, lagmat, lagmat_result, lagmat_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: x(:,:), y(:,:), expected(:,:), leads(:,:), expected_leads(:,:)
    integer, allocatable :: lag_indices(:)
    type(lagmat_results) :: r
    integer :: unit, ncase, icase, kind, n, v, nl, col, drop, insertion_type, insertion, nr, nc, lr, lc
    integer :: dummy, i, s, failures, checks
    real(dp) :: worst, delta
    character(len=20) :: trimming, orig
    character(len=512) :: path

    path='test/fixtures/tsatools_extension_reference.dat'
    if (command_argument_count() >= 1) call get_command_argument(1,path)
    open(newunit=unit, file=trim(path), status='old', action='read')
    read(unit,*) ncase
    failures=0
    checks=0
    worst=0.0_dp
    do icase=1,ncase
        read(unit,*) kind,n,v,nl,col,drop,insertion_type,insertion,trimming,orig,nr,nc,lr,lc
        allocate(x(n,v),lag_indices(nl),expected(nr,nc),expected_leads(lr,lc))
        if (nl > 0) then
            read(unit,*) lag_indices
        else
            read(unit,*) dummy
        end if
        do i=1,n
            read(unit,*) x(i,:)
        end do
        do i=1,nr
            if (nc>0) read(unit,*) expected(i,:)
        end do
        do i=1,lr
            if (lc>0) read(unit,*) expected_leads(i,:)
        end do
        select case(kind)
        case(1)
            if (v == 1) then
                y=add_lag(x(:,1),col=col,lags=nl,drop=drop/=0,insert=insertion/=0,status=s)
            else
                y=add_lag(x,col=col,lags=nl,drop=drop/=0,insert=insertion/=0,status=s)
            end if
        case(2)
            if (v == 1) then
                y=add_lag(x(:,1),col=col,lags=nl,drop=drop/=0,insert=insertion,status=s)
            else
                y=add_lag(x,col=col,lags=nl,drop=drop/=0,insert=insertion,status=s)
            end if
        case(3)
            if (v == 1) then
                y=lagmat(x(:,1),lag_indices,trim=trimming,original=orig,leads=leads,status=s)
                r=lagmat_result(x(:,1),lag_indices,trim=trimming,original=orig)
            else
                y=lagmat(x,lag_indices,trim=trimming,original=orig,leads=leads,status=s)
                r=lagmat_result(x,lag_indices,trim=trimming,original=orig)
            end if
            call check(r%lags,expected,'lagmat_result')
            call check(r%leads,expected_leads,'lagmat_result leads')
            call check(leads,expected_leads,'lagmat leads')
            checks=checks+1
            if (r%status/=0) then
                failures=failures+1
                if (failures<12) print *, 'Result status error ',icase
            end if
        case default
            error stop 'Unknown fixture kind'
        end select
        checks=checks+1
        if (s/=0) then
            failures=failures+1
            if (failures<12) print *, 'Unexpected status',icase,s
        end if
        call check(y,expected,'primary')
        deallocate(x,lag_indices,expected,expected_leads,y)
        if (allocated(leads)) deallocate(leads)
    end do
    close(unit)

    allocate(x(4,2))
    x(:,1) = [1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    x(:,2) = [5.0_dp,6.0_dp,7.0_dp,8.0_dp]
    y=lagmat(x,[1,1],status=s)
    call must_fail(s,'duplicate selected lags')
    y=lagmat(x,[-1,1],status=s)
    call must_fail(s,'negative selected lag')
    y=lagmat(x,[4],status=s)
    call must_fail(s,'excessive selected lag')
    y=lagmat(x,[1],trim='unknown',status=s)
    call must_fail(s,'invalid trim')
    y=lagmat(x,[1],original='unknown',status=s)
    call must_fail(s,'invalid original')
    r=lagmat_result(x,[0,0])
    call must_fail(r%status,'duplicate zero lag')
    y=add_lag(x,col=2,status=s)
    call must_fail(s,'invalid column')
    y=add_lag(x,col=-3,status=s)
    call must_fail(s,'invalid negative column')
    y=add_lag(x,lags=-1,status=s)
    call must_fail(s,'negative lag count')
    y=add_lag(x,lags=4,status=s)
    call must_fail(s,'excessive lag count')
    y=add_lag(x,insert=-4,status=s)
    call must_fail(s,'negative insertion position')
    y=add_lag(x(:0,:),status=s)
    call must_fail(s,'empty sample')
    print '(a,i0,a,i0,a,es12.4)', 'PASS tsatools extension ',ncase,' cases; ',checks, &
        ' numerical and diagnostic checks, maximum scaled discrepancy ',worst
    if (failures/=0) error stop 'tsatools extension regression failed'
contains
    subroutine check(actual, reference, tag)
        real(dp), intent(in) :: actual(:,:)                   !! Fortran result
        real(dp), intent(in) :: reference(:,:)                !! Python/independent result
        character(len=*), intent(in) :: tag                  !! Diagnostic label
        integer :: a,b
        checks=checks+2
        if (any(shape(actual)/=shape(reference))) then
            failures=failures+1
            if (failures<12) print *, 'Shape mismatch',icase,tag,shape(actual),shape(reference)
            return
        end if
        do a=1,size(actual,1)
            do b=1,size(actual,2)
                delta=abs(actual(a,b)-reference(a,b))/(1.0_dp+abs(reference(a,b)))
                worst=max(worst,delta)
                checks=checks+1
                if (delta>1.0e-12_dp) then
                    failures=failures+1
                    if (failures<12) print *, 'Mismatch',icase,tag,a,b,actual(a,b),reference(a,b)
                end if
            end do
        end do
    end subroutine check
    subroutine must_fail(st,tag)
        integer, intent(in) :: st                          !! Status expected to be nonzero
        character(len=*), intent(in) :: tag                !! Test label
        checks=checks+1
        if (st == 0) then
            failures=failures+1
            print *, 'Missing error:',tag
        end if
    end subroutine must_fail
end program test_tsatools_extension
