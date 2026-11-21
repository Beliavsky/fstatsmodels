! SPDX-License-Identifier: MIT
program test_rates
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_rates
    implicit none
    integer, parameter :: dp=real64
    integer :: io,ios,i,fail,printed,c1,c2,num
    character(len=16) :: family
    character(len=24) :: method,comparison,alternative
    character(len=512) :: header
    real(dp) :: e1,e2,value,alpha,low,upp,expected1,expected2,got1,got2,err,tolerance,maxerr
    type(poisson_rate_test_result) :: tt
    type(poisson_rate_interval_result) :: ci
    num=0; fail=0; printed=0; maxerr=0.0_dp
    open(newunit=io,file='test/fixtures/rates_reference.txt',status='old',action='read')
    read(io,'(a)',iostat=ios) header
    if (ios/=0) error stop 'Missing Poisson rate fixture header'
    do
        read(io,*,iostat=ios) family,c1,e1,c2,e2,value,alpha,low,upp, &
            method,comparison,alternative,expected1,expected2
        if (ios<0) exit
        if (ios/=0) error stop 'Corrupt Poisson rate fixture'
        num=num+1
        got1=0.0_dp; got2=0.0_dp
        select case(trim(family))
        case('CI1')
            ci=confint_poisson(c1,e1,method,alpha)
            if (ci%status==0) then
                got1=ci%lower; got2=ci%upper
            end if
        case('TEST1')
            tt=test_poisson(c1,e1,value,method,alternative)
            if (tt%status==0) then
                got1=tt%statistic; got2=tt%pvalue
            end if
        case('CI2')
            ci=confint_poisson_2indep(c1,e1,c2,e2,method,comparison,alpha)
            if (ci%status==0) then
                got1=ci%lower; got2=ci%upper
            end if
        case('TEST2','ETEST')
            tt=test_poisson_2indep(c1,e1,c2,e2,value,method,comparison,alternative)
            if (tt%status==0) then
                got1=tt%statistic; got2=tt%pvalue
            end if
        case('TOST')
            tt=tost_poisson_2indep(c1,e1,c2,e2,low,upp,method,comparison)
            if (tt%status==0) then
                got1=tt%pvalue; got2=tt%pvalue_lower
            end if
        case default
            error stop 'Unknown rate fixture family'
        end select
        if (family=='CI1' .or. family=='CI2') then
            if (ci%status/=0) then
                fail=fail+1
                if (printed<1000) then
                    print '(a,i0,1x,a,1x,a,1x,a,1x,a)', 'INVALID CI', num,trim(family),trim(method), &
                        trim(comparison),trim(ci%message)
                    printed=printed+1
                end if
                cycle
            end if
        else
            if (tt%status/=0) then
                fail=fail+1
                if (printed<1000) then
                    print '(a,i0,1x,a,1x,a,1x,a,1x,a)', 'INVALID TEST', num,trim(family),trim(method), &
                        trim(comparison),trim(tt%message)
                    printed=printed+1
                end if
                cycle
            end if
        end if
        if (ieee_is_nan(expected1)) then
            if (.not.ieee_is_nan(got1)) then
                fail=fail+1
            end if
            err=abs(got2-expected2)/max(1.0_dp,abs(expected2))
        else
            err=max(abs(got1-expected1)/max(1.0_dp,abs(expected1)), &
                    abs(got2-expected2)/max(1.0_dp,abs(expected2)))
        end if
        maxerr=max(maxerr,err)
        tolerance=1.0e-8_dp
        if (family=='CI2' .and. (method=='score' .or. method=='score-log')) tolerance=2.0e-5_dp
        if (family=='CI1' .and. method=='midp-c') tolerance=2.0e-5_dp
        if (.not.ieee_is_finite(err) .or. err>tolerance) then
            fail=fail+1
            if (printed<1000) then
                print '(a,i0,1x,3a,1x,2i5,1x,2f9.2,1x,4es18.8)', 'MISMATCH ',num, &
                    trim(family),' ',trim(method),c1,c2,e1,e2,expected1,expected2,got1,got2
                printed=printed+1
            end if
        end if
    end do
    close(io)
    ! Invalid-input checks and important boundary cases.
    ci=confint_poisson(-1,1.0_dp,'score')
    if (ci%status==0) fail=fail+1
    ci=confint_poisson(10,0.0_dp,'exact-c')
    if (ci%status==0) fail=fail+1
    ci=confint_poisson(5,1.0_dp,'unknown')
    if (ci%status==0) fail=fail+1
    tt=test_poisson(0,10.0_dp,-1.0_dp,'score')
    if (tt%status==0) fail=fail+1
    tt=test_poisson_2indep(5,2.0_dp,6,0.0_dp)
    if (tt%status==0) fail=fail+1
    tt=test_poisson_2indep(5,2.0_dp,6,3.0_dp,method='unknown')
    if (tt%status==0) fail=fail+1
    tt=test_poisson_2indep(5,2.0_dp,6,3.0_dp,compare='odds')
    if (tt%status==0) fail=fail+1
    tt=tost_poisson_2indep(5,2.0_dp,6,3.0_dp,1.2_dp,0.8_dp)
    if (tt%status==0) fail=fail+1
    ci=confint_poisson(0,10.0_dp,'exact-c')
    if (ci%status/=0 .or. abs(ci%lower)>1.0e-12_dp) fail=fail+1
    print '(a,i0,a,i0,a,es12.4)', 'RATES reference cases=',num,' failed=',fail, ' maximum relative-scaled error=',maxerr
    if (num<1000 .or. fail/=0) error stop 'Poisson rate numerical validation failed'
    print *, 'Poisson rate reference validation PASSED'
end program
