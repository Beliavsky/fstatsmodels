! SPDX-License-Identifier: MIT
! Direct Python statsmodels reference checks for ARMA theoretical PACF and polynomial expansion.
program test_arma_expansions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_arma_process, only : arma_pacf, arma_pacf_result, &
        arma_impulse_response, arma_impulse_response_result, arma2ma, arma2ar, &
        arma2ma_result, arma2ar_result, arma_theoretical_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,io,ncase,c,j,p,q,np,ni,status,checks,failures
    real(dp) :: err,maxerr
    character(len=512) :: filename
    real(dp), allocatable :: ar(:),ma(:),expected_pacf(:),expected_imp(:),expected_ma(:),expected_ar(:)
    real(dp), allocatable :: x(:),y(:),z(:)
    type(arma_theoretical_results) :: res

    checks=0
    failures=0
    maxerr=0.0_dp
    filename='test/fixtures/arma_expansions_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',iostat=io)
    if (io/=0) error stop 'Could not open ARMA expansions reference fixture'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) p,q,np,ni
        allocate(ar(p),ma(q),expected_pacf(np),expected_imp(ni),expected_ma(ni),expected_ar(ni))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) expected_pacf
        read(unit,*) expected_imp
        read(unit,*) expected_ma
        read(unit,*) expected_ar
        x=arma_pacf(ar,ma,lags=np,status=status)
        call check(status==0 .and. size(x)==np,'pacf status/length',c)
        if (size(x)==np) then
            do j=1,np
                call compare(x(j),expected_pacf(j),'pacf',c)
            end do
        end if
        y=arma_impulse_response(ar,ma,leads=ni,status=status)
        call check(status==0 .and. size(y)==ni,'impulse status/length',c)
        if (size(y)==ni) then
            do j=1,ni
                call compare(y(j),expected_imp(j),'impulse',c)
            end do
        end if
        x=arma2ma(ar,ma,lags=ni,status=status)
        call check(status==0 .and. size(x)==ni,'arma2ma status/length',c)
        if (size(x)==ni) then
            do j=1,ni
                call compare(x(j),expected_ma(j),'arma2ma',c)
                call compare(x(j),y(j),'arma2ma equals impulse',c)
            end do
        end if
        z=arma2ar(ar,ma,lags=ni,status=status)
        call check(status==0 .and. size(z)==ni,'arma2ar status/length',c)
        if (size(z)==ni) then
            do j=1,ni
                call compare(z(j),expected_ar(j),'arma2ar',c)
            end do
        end if
        if (mod(c,11)==0) then
            res=arma_pacf_result(ar,ma,lags=np)
            call check(res%status==0 .and. allocated(res%values),'structured pacf',c)
            if (res%status==0) call check(size(res%values)==np,'structured pacf length',c)
            res=arma_impulse_response_result(ar,ma,leads=ni)
            call check(res%status==0 .and. allocated(res%values),'structured impulse',c)
            call check(res%ar_order==p-1 .and. res%ma_order==q-1,'structured impulse orders',c)
            res=arma2ma_result(ar,ma,lags=ni)
            call check(res%status==0 .and. allocated(res%values),'structured MA',c)
            res=arma2ar_result(ar,ma,lags=ni)
            call check(res%status==0 .and. allocated(res%values),'structured AR',c)
            call check(res%ar_order==p-1 .and. res%ma_order==q-1,'structured AR orders',c)
        end if
        deallocate(ar,ma,expected_pacf,expected_imp,expected_ma,expected_ar)
    end do
    close(unit)

    x=arma_pacf([1.0_dp,-0.8_dp],[1.0_dp],lags=8,status=status)
    call check(status==0 .and. size(x)==8,'analytic AR(1) PACF',0)
    if (size(x)==8) then
        call compare(x(1),1.0_dp,'PACF lag zero',0)
        call compare(x(2),0.8_dp,'PACF AR(1) lag one',0)
        call check(all(abs(x(3:))<1.e-12_dp),'PACF AR(1) higher lags',0)
    end if
    x=arma_impulse_response([1.0_dp,-0.8_dp],[1.0_dp,0.5_dp,0.2_dp],leads=8,status=status)
    call check(status==0 .and. size(x)==8,'analytic ARMA(1,2)',0)
    if (size(x)==8) then
        call compare(x(1),1.0_dp,'impulse lag zero',0)
        call compare(x(2),1.3_dp,'impulse lag one',0)
        call compare(x(3),1.24_dp,'impulse lag two',0)
    end if
    x=arma2ar([1.0_dp,-0.8_dp],[1.0_dp],lags=5,status=status)
    call check(status==0 .and. size(x)==5,'pure AR representation',0)
    if (size(x)==5) then
        call compare(x(1),1.0_dp,'AR zero lag',0)
        call compare(x(2),-0.8_dp,'AR lag one',0)
        call check(all(x(3:)==0.0_dp),'AR truncation',0)
    end if
    x=arma_pacf([1.0_dp],[1.0_dp],lags=0,status=status)
    call check(status==0 .and. size(x)==0,'zero-length PACF',0)
    x=arma2ma([1.0_dp],[1.0_dp],lags=0,status=status)
    call check(status==0 .and. size(x)==0,'zero-length MA',0)
    x=arma_impulse_response([1.0_dp],[1.0_dp],leads=0,status=status)
    call check(status==0 .and. size(x)==0,'zero-length impulse',0)
    x=arma2ar([1.0_dp],[1.0_dp],lags=0,status=status)
    call check(status==0 .and. size(x)==0,'zero-length AR',0)
    x=arma_pacf([1.0_dp, -1.2_dp],[1.0_dp],status=status)
    call check(status==2 .and. size(x)==0,'nonstationary PACF',0)
    x=arma2ma([1.0_dp,-1.2_dp],[1.0_dp],lags=8,status=status)
    call check(status==0 .and. size(x)==8,'unstable AR allowed in formal impulse series',0)
    x=arma_impulse_response([0.0_dp],[1.0_dp],status=status)
    call check(status==1 .and. size(x)==0,'invalid leading AR coefficient',0)
    x=arma2ar([1.0_dp],[0.0_dp],status=status)
    call check(status==1 .and. size(x)==0,'invalid leading MA coefficient for AR expansion',0)
    x=arma2ma([real(dp)::],[1.0_dp],status=status)
    call check(status==1 .and. size(x)==0,'empty AR polynomial',0)
    x=arma2ar([1.0_dp],[real(dp)::],status=status)
    call check(status==1 .and. size(x)==0,'empty MA polynomial',0)
    x=arma_pacf([1.0_dp],[real(dp)::],status=status)
    call check(status==1 .and. size(x)==0,'empty PACF MA polynomial',0)
    x=arma2ma([1.0_dp],[1.0_dp],lags=-1,status=status)
    call check(status==1 .and. size(x)==0,'negative coefficient count',0)
    x=arma_pacf([1.0_dp],[1.0_dp],lags=-1,status=status)
    call check(status==1 .and. size(x)==0,'negative PACF count',0)
    x=arma_impulse_response([1.0_dp],[1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan)],status=status)
    call check(status==1 .and. size(x)==0,'nonfinite MA polynomial',0)
    x=arma2ar([1.0_dp],[1.0_dp,1.2_dp],lags=12,status=status)
    call check(status==0 .and. size(x)==12,'noninvertible MA formal AR expansion',0)
    x=arma_pacf([1.0_dp],[0.0_dp],status=status)
    call check(status==0 .and. size(x)==10,'pure zero-MA special case',0)
    x=arma_pacf([1.0_dp],[1.0_dp],status=status)
    call check(status==0 .and. size(x)==10,'default PACF length',0)
    x=arma_impulse_response([1.0_dp],[1.0_dp],status=status)
    call check(status==0 .and. size(x)==100,'default impulse length',0)
    x=arma2ma([1.0_dp],[1.0_dp],status=status)
    call check(status==0 .and. size(x)==100,'default MA length',0)
    x=arma2ar([1.0_dp],[1.0_dp],status=status)
    call check(status==0 .and. size(x)==100,'default AR length',0)

    print '(a,i0,a,i0,a,es13.5)', 'ARMA expansions cases ',ncase,', checks ',checks, &
        ', maximum scaled error ',maxerr
    if (failures/=0) then
        print *, 'FAILURES: ',failures
        error stop 'ARMA expansions reference suite failed'
    end if
    print *, 'ARMA PACF and polynomial expansion tests passed'
contains
    subroutine check(ok,what,case_number)
        logical, intent(in) :: ok             !! property or comparison passed
        character(len=*), intent(in) :: what  !! descriptive label
        integer, intent(in) :: case_number    !! reference fixture index
        checks=checks+1
        if (.not.ok) then
            if (failures<20) print *, 'FAIL ',what,' case ',case_number
            failures=failures+1
        end if
    end subroutine check

    subroutine compare(actual,expected,what,case_number)
        real(dp), intent(in) :: actual         !! Fortran result
        real(dp), intent(in) :: expected       !! Python statsmodels reference
        character(len=*), intent(in) :: what  !! statistic label
        integer, intent(in) :: case_number    !! reference fixture index
        err=abs(actual-expected)/max(1.0_dp,abs(expected))
        maxerr=max(maxerr,err)
        call check(err<2.0e-9_dp,what,case_number)
    end subroutine compare
end program test_arma_expansions
