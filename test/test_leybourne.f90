! SPDX-License-Identifier: MIT
program test_leybourne
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : leybourne, leybourne_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ios,ncases,idx,n,req_lags,regid,varid,p,i,checks
    real(dp) :: expected(8),err,max_error
    real(dp), allocatable :: x(:),expected_ar(:)
    type(leybourne_results) :: fit
    character(len=512) :: fixture
    character(len=2) :: reg
    character(len=5) :: varest
    fixture='test/fixtures/leybourne_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing Leybourne reference fixture'
    read(unit,*,iostat=ios) ncases
    if (ios/=0 .or. ncases<700) error stop 'Incorrect Leybourne reference fixture'
    checks=0
    max_error=0.0_dp
    do idx=1,ncases
        read(unit,*,iostat=ios) n,req_lags,regid,varid,p
        if (ios/=0) error stop 'Malformed Leybourne fixture header'
        allocate(x(n),expected_ar(p))
        read(unit,*,iostat=ios) expected
        if (ios/=0) error stop 'Malformed Leybourne expected results'
        if (p>0) then
            read(unit,*,iostat=ios) expected_ar
            if (ios/=0) error stop 'Malformed Leybourne AR coefficients'
        end if
        read(unit,*,iostat=ios) x
        if (ios/=0) error stop 'Malformed Leybourne observations'
        reg='c'
        if (regid==1) reg='ct'
        varest='var94'
        if (varid==1) varest='var99'
        fit=leybourne(x,req_lags,trim(reg),method='ols',varest=trim(varest))
        if (fit%status/=0) then
            print *, 'Leybourne failure at dataset:', idx, fit%message
            error stop 'reference fit failed'
        end if
        if (fit%arlags/=p .or. fit%nobs/=n) then
            print *, 'Leybourne AR lag mismatch',idx,fit%arlags,p
            error stop 'AR order incorrect'
        end if
        checks=checks+2
        call near('statistic',fit%statistic,expected(1))
        call near('pvalue',fit%pvalue,expected(2))
        call near('theta',fit%theta,expected(3))
        call near('var94',fit%var94,expected(4))
        call near('var99',fit%var99,expected(5))
        do i=1,3
            call near('critical_value',fit%critical_values(i),expected(5+i))
        end do
        if (size(fit%arparams)/=p) error stop 'Wrong AR coefficient vector length'
        do i=1,p
            call near('arparams',fit%arparams(i),expected_ar(i))
        end do
        deallocate(x,expected_ar)
    end do
    close(unit)
    call test_errors()
    print '(a,i0,a,i0,a,es12.4)', 'Leybourne PASS: ',ncases,' datasets, ',checks, &
        ' numerical/metadata checks, maximum scaled discrepancy ',max_error
contains
    subroutine near(label,actual,target)
        character(len=*), intent(in) :: label !! result field being compared
        real(dp), intent(in) :: actual !! computed value
        real(dp), intent(in) :: target !! Python statsmodels reference
        err=abs(actual-target)
        max_error=max(max_error,err/max(1.0_dp,abs(target)))
        if (.not.(err<=2.0e-10_dp .or. err<=5.0e-9_dp*max(1.0_dp,abs(target)))) then
            print *, 'Numerical mismatch at dataset',idx,trim(label),actual,target,err
            error stop 'Leybourne numerical mismatch'
        end if
        checks=checks+1
    end subroutine near

    subroutine test_errors()
        real(dp) :: z(32),nan
        integer :: j
        type(leybourne_results) :: t
        z=[(sin(real(j,dp)*0.91_dp)+0.1_dp*cos(real(j,dp)*0.4_dp),j=1,32)]
        t=leybourne(z(:7))
        if (t%status==0) error stop 'Reject insufficient sample'
        t=leybourne(z,arlags=-2)
        if (t%status==0) error stop 'Reject invalid lag selection'
        t=leybourne(z,arlags=17)
        if (t%status==0) error stop 'Reject excessive lags'
        t=leybourne(z,regression='invalid')
        if (t%status==0) error stop 'Reject invalid deterministic specification'
        t=leybourne(z,method='invalid')
        if (t%status==0) error stop 'Reject invalid estimation method'
        t=leybourne(z,varest='invalid')
        if (t%status==0) error stop 'Reject invalid variance estimation method'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        z(3)=nan
        t=leybourne(z)
        if (t%status==0) error stop 'Reject missing/nonfinite observations'
        z=1.0_dp
        t=leybourne(z,arlags=0)
        if (t%status==0) error stop 'Reject constant series'
        z=[(sin(real(j,dp)*0.91_dp)+0.1_dp*cos(real(j,dp)*0.4_dp),j=1,32)]
        t=leybourne(z)
        if (t%status/=0 .or. t%arlags/=1) error stop 'Default arlags should be 1'
        t=leybourne(z,arlags=-1)
        if (t%status/=0) error stop 'Auto lags should be supported'
        t=leybourne(z,arlags=0,regression='CT',method='OLS',varest='VAR94')
        if (t%status/=0) error stop 'Case-insensitive options should be supported'
        checks=checks+11
    end subroutine test_errors
end program test_leybourne
