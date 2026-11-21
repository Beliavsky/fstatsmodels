! SPDX-License-Identifier: MIT
program test_arma_process
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : arma_acovf, arma_acf, arma_acovf_result, arma_acf_result, arma_theoretical_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: ar(:),ma(:),expected_cov(:),expected_acf(:),cov(:),acf(:)
    type(arma_theoretical_results) :: result
    integer :: unit,ncase,c,p,q,n,k,j,failures,checks,status
    real(dp) :: sigma2,maxerr,err
    character(len=512) :: filename

    failures=0
    checks=0
    maxerr=0.0_dp
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/arma_process_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) p,q,n,sigma2
        allocate(ar(p+1),ma(q+1),expected_cov(n),expected_acf(n))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) expected_cov
        read(unit,*) expected_acf
        cov=arma_acovf(ar,ma,nobs=n,sigma2=sigma2,status=status)
        call check(status==0 .and. size(cov)==n,'cov status/size',c)
        if (status==0 .and. size(cov)==n) then
            do j=1,n
                err=abs(cov(j)-expected_cov(j))/max(1.0_dp,abs(expected_cov(j)))
                maxerr=max(maxerr,err)
                call check(err<2.0e-9_dp,'cov value',c)
            end do
        end if
        acf=arma_acf(ar,ma,lags=n,status=status)
        if (sigma2>0.0_dp) then
            call check(status==0 .and. size(acf)==n,'acf status/size',c)
            if (status==0 .and. size(acf)==n) then
                do j=1,n
                    err=abs(acf(j)-expected_acf(j))/max(1.0_dp,abs(expected_acf(j)))
                    maxerr=max(maxerr,err)
                    call check(err<2.0e-9_dp,'acf value',c)
                end do
            end if
        end if
        if (mod(c,9)==0) then
            result=arma_acovf_result(ar,ma,nobs=n,sigma2=sigma2)
            call check(result%status==0 .and. allocated(result%values),'structured cov',c)
            call check(result%nobs==n .and. result%ar_order==p .and. result%ma_order==q,'metadata',c)
            if (sigma2>0.0_dp) then
                result=arma_acf_result(ar,ma,lags=n)
                call check(result%status==0 .and. abs(result%values(1)-1.0_dp)<1.0e-14_dp, &
                    'structured ACF',c)
            end if
        end if
        deallocate(ar,ma,expected_cov,expected_acf,cov,acf)
    end do
    close(unit)

    cov=arma_acovf([1.0_dp,-0.5_dp],[1.0_dp],20,sigma2=4.0_dp,status=status)
    call check(status==0 .and. abs(cov(1)-16.0_dp/3.0_dp)<1.0e-12_dp,'AR(1) variance',0)
    call check(abs(cov(2)/cov(1)-0.5_dp)<1.0e-12_dp,'AR(1) lag-one ACF',0)
    cov=arma_acovf([1.0_dp],[1.0_dp,0.5_dp],10,sigma2=2.0_dp,status=status)
    call check(status==0 .and. abs(cov(1)-2.5_dp)<1.0e-12_dp,'MA(1) variance',0)
    call check(abs(cov(2)-1.0_dp)<1.0e-12_dp,'MA(1) lag one',0)
    call check(all(abs(cov(3:))<1.0e-12_dp),'MA(1) remaining lags',0)
    cov=arma_acovf([1.0_dp],[1.0_dp],nobs=0,status=status)
    call check(size(cov)==0 .and. status==0,'zero length',0)
    acf=arma_acf([1.0_dp],[1.0_dp],lags=0,status=status)
    call check(size(acf)==0 .and. status==0,'zero length ACF',0)
    cov=arma_acovf([1.0_dp,1.2_dp],[1.0_dp],status=status)
    call check(status==2 .and. size(cov)==0,'unstable AR(1)',0)
    cov=arma_acovf([1.0_dp,-1.0_dp],[1.0_dp],status=status)
    call check(status==2,'unit-root AR',0)
    cov=arma_acovf([1.0_dp,-0.5_dp],[1.0_dp],sigma2=-1.0_dp,status=status)
    call check(status==1,'negative variance',0)
    cov=arma_acovf([real(dp)::],[1.0_dp],status=status)
    call check(status==1,'empty AR polynomial',0)
    cov=arma_acovf([1.0_dp],[real(dp)::],status=status)
    call check(status==1,'empty MA polynomial',0)
    cov=arma_acovf([1.0_dp],[1.0_dp],nobs=-1,status=status)
    call check(status==1,'negative lags',0)
    cov=arma_acovf([1.0_dp],[1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan)],status=status)
    call check(status==1,'nonfinite coefficient',0)
    acf=arma_acf([1.0_dp],[0.0_dp,0.0_dp],status=status)
    call check(status==3 .and. size(acf)==0,'zero theoretical variance ACF',0)
    acf=arma_acf([1.0_dp,-0.75_dp],[1.0_dp,-1.3_dp],40,status=status)
    call check(status==0,'noninvertible MA is permitted',0)

    print '(a,i0,a,i0,a,es13.5)', 'ARMA reference cases ',ncase,', checks ',checks, &
        ', maximum scaled error ',maxerr
    if (failures/=0) then
        print *, 'FAILURES:',failures
        error stop 'ARMA ACOVF/ACF reference suite failed'
    end if
    print *, 'ARMA theoretical ACF and ACOVF tests passed'
contains
    subroutine check(ok,what,case_number)
        logical, intent(in) :: ok                   !! assertion result
        character(len=*), intent(in) :: what        !! description of property
        integer, intent(in) :: case_number          !! fixture ID or zero for analytic tests
        checks=checks+1
        if (.not.ok) then
            if (failures<25) print *, 'FAIL ',what,' case ',case_number
            failures=failures+1
        end if
    end subroutine check
end program test_arma_process
