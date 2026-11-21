! SPDX-License-Identifier: MIT
program test_vuong
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : compare_vuong, vuong, vuong_results
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: correction_names(0:2)=[character(len=12)::'none','aic','bic']
    character(len=12), parameter :: alternative_names(0:2)=[character(len=12)::'two-sided','larger','smaller']
    integer :: nc,id,n,k1,k2,ci,ai,i,unit,ios,checks
    real(dp) :: expected_stat,expected_p,expected_mean,expected_sd,expected_pen,max_error
    real(dp), allocatable :: a(:),b(:)
    type(vuong_results) :: t,alias_t
    character(len=512) :: filename

    filename='test/fixtures/vuong_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open Vuong reference fixture'
    read(unit,*,iostat=ios) nc
    if (ios/=0 .or. nc<100) error stop 'Invalid Vuong dataset count'
    checks=0
    max_error=0.0_dp
    do id=1,nc
        read(unit,*,iostat=ios) n,k1,k2,ci,ai,expected_stat,expected_p, &
                expected_mean,expected_sd,expected_pen
        if (ios/=0) error stop 'Bad Vuong fixture header'
        allocate(a(n),b(n))
        do i=1,n
            read(unit,*,iostat=ios) a(i),b(i)
            if (ios/=0) error stop 'Bad Vuong fixture data row'
        end do
        t=compare_vuong(a,b,k1,k2,trim(correction_names(ci)),trim(alternative_names(ai)))
        if (t%status/=0) then
            print *, 'Failed dataset',id,' status=',t%status,' msg=',trim(t%message)
            error stop 'Vuong reference calculation failed'
        end if
        call near('statistic',t%statistic,expected_stat)
        call near('pvalue',t%pvalue,expected_p)
        call near('mean log ratio',t%mean_log_ratio,expected_mean)
        call near('sample SD',t%sd_log_ratio,expected_sd)
        call near('AIC/BIC penalty',t%penalty,expected_pen)
        if (t%nobs/=n .or. t%nparams1/=k1 .or. t%nparams2/=k2) &
            error stop 'Incorrect Vuong metadata'
        checks=checks+3
        if (mod(id,13)==0) then
            alias_t=vuong(a,b,k1,k2,trim(correction_names(ci)),trim(alternative_names(ai)))
            if (alias_t%status/=0) error stop 'Vuong alias failed'
            call near('alias statistic',alias_t%statistic,expected_stat)
            call near('alias pvalue',alias_t%pvalue,expected_p)
        end if
        deallocate(a,b)
    end do
    close(unit)
    call invalid_cases()
    print '(a,i0,a,i0,a,es12.4)', 'Vuong PASS: ',nc,' datasets, ',checks, &
        ' numerical/metadata checks, maximum scaled discrepancy ',max_error
contains
    subroutine near(label,value,target)
        character(len=*), intent(in) :: label   !! reported statistic
        real(dp), intent(in) :: value           !! Fortran output
        real(dp), intent(in) :: target          !! independently calculated Python reference
        real(dp) :: scaled
        scaled=abs(value-target)/max(1.0e-10_dp,abs(target))
        max_error=max(max_error,scaled)
        if (.not.(abs(value-target)<=4.0e-11_dp .or. scaled<=1.0e-8_dp)) then
            print *, 'Mismatch at case',id,trim(label),value,target,scaled
            error stop 'Vuong Python reference mismatch'
        end if
        checks=checks+1
    end subroutine near
    subroutine invalid_cases()
        real(dp) :: a(8),b(8),bad
        integer :: j
        type(vuong_results) :: res
        do j=1,8
            a(j)=-real(j,dp)*0.1_dp
            b(j)=-sin(real(j,dp))
        end do
        res=compare_vuong(a(:1),b(:1))
        if (res%status/=1) error stop 'Must reject one observation'
        res=compare_vuong(a(:7),b)
        if (res%status/=1) error stop 'Must reject unequal lengths'
        bad=ieee_value(0.0_dp,ieee_quiet_nan)
        a(2)=bad
        res=compare_vuong(a,b)
        if (res%status/=2) error stop 'Must reject nonfinite likelihoods'
        a(2)=-0.2_dp
        res=compare_vuong(a,b,correction='bad')
        if (res%status/=3) error stop 'Must reject unsupported correction'
        res=compare_vuong(a,b,alternative='right')
        if (res%status/=3) error stop 'Must reject unsupported alternative'
        res=compare_vuong(a,b,correction='aic')
        if (res%status/=3) error stop 'Must require parameter counts for AIC correction'
        res=compare_vuong(a,b,correction='bic',nparams1=2)
        if (res%status/=3) error stop 'Must require both counts for BIC correction'
        res=compare_vuong(a,b,nparams1=-1)
        if (res%status/=3) error stop 'Must reject negative parameter count'
        res=compare_vuong(a,a)
        if (res%status/=4) error stop 'Must reject identical per-observation log likelihoods'
        res=compare_vuong(a,a+1.0_dp)
        if (res%status/=4) error stop 'Must reject constant likelihood contrast'
        res=compare_vuong(a,b)
        if (res%status/=0) error stop 'Default correction/alternative should work'
        if (res%pvalue<0.0_dp .or. res%pvalue>1.0_dp) error stop 'Invalid p-value range'
    end subroutine invalid_cases
end program test_vuong
