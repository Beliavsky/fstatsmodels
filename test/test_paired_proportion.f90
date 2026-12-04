! SPDX-License-Identifier: MIT
program test_paired_proportion
    use, intrinsic :: iso_fortran_env, only : dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
    use statsmodels, only : confint_proportions_paired, proportion_interval_result
    implicit none
    type(proportion_interval_result) :: ci, rev, alt
    real(dp) :: table(2,2), a,b,c,d,alpha,lo,hi,err,maxerr,rel,maxrel,nan,inf
    integer :: io,ios,cases,checks,fail
    character(len=16) :: method
    cases=0; checks=0; fail=0; maxerr=0.0_dp; maxrel=0.0_dp
    open(newunit=io,file='test/fixtures/paired_proportion_reference.txt',status='old',action='read')
    do
        read(io,*,iostat=ios) method,a,b,c,d,alpha,lo,hi
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid paired interval reference fixture'
        cases=cases+1
        table=reshape([a,c,b,d],[2,2])
        ci=confint_proportions_paired(table,method,alpha)
        call check(ci%status==0,'real status')
        call compare(ci%lower,lo,'lower')
        call compare(ci%upper,hi,'upper')
        call check(ci%lower<=ci%upper,'ordered endpoints')
        if (method=='newcomb') then
            call check(ci%lower>=-1.0_dp .and. ci%upper<=1.0_dp,'Newcombe bounds')
            alt=confint_proportions_paired(table,'newcombe',alpha)
            call check(alt%status==0 .and. alt%lower==ci%lower .and. alt%upper==ci%upper,'alias')
        end if
        rev=confint_proportions_paired(transpose(table),method,alpha)
        call check(rev%status==0,'transpose status')
        call compare(rev%lower,-hi,'transpose lower')
        call compare(rev%upper,-lo,'transpose upper')
        if (all(table==anint(table)) .and. maxval(table)<=real(huge(0),dp)) then
            alt=confint_proportions_paired(int(table),method,alpha)
            call check(alt%status==0,'integer status')
            call compare(alt%lower,lo,'integer lower')
            call compare(alt%upper,hi,'integer upper')
        end if
        if (all(table==anint(table)) .and. maxval(table)<real(huge(0_int64),dp)) then
            alt=confint_proportions_paired(int(table,int64),method,alpha)
            call check(alt%status==0,'int64 status')
            call compare(alt%lower,lo,'int64 lower')
            call compare(alt%upper,hi,'int64 upper')
        end if
    end do
    close(io)
    ci=confint_proportions_paired(reshape([10,2,5,20],[2,2]))
    call check(ci%status==0,'default status')
    call compare(ci%lower,-0.0643926050711_dp,'published lower')
    call compare(ci%upper,0.2211160178958_dp,'published upper')
    ci=confint_proportions_paired(reshape([1,0,0,1],[2,2]),method='wald')
    call check(ci%status==0 .and. ci%lower==0.0_dp .and. ci%upper==0.0_dp,'zero Wald width')
    ci=confint_proportions_paired(reshape([0,1,0,0],[2,2]))
    call check(ci%status==0 .and. ci%upper>ci%lower,'fully discordant Newcombe')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    ci=confint_proportions_paired(reshape([1,2],[1,2])); call check(ci%status/=0,'invalid shape')
    ci=confint_proportions_paired(reshape([0,0,0,0],[2,2])); call check(ci%status/=0,'zero count')
    ci=confint_proportions_paired(reshape([1,-1,2,3],[2,2])); call check(ci%status/=0,'negative count')
    ci=confint_proportions_paired(reshape([nan,1.0_dp,2.0_dp,3.0_dp],[2,2])); call check(ci%status/=0,'NaN count')
    ci=confint_proportions_paired(reshape([inf,1.0_dp,2.0_dp,3.0_dp],[2,2])); call check(ci%status/=0,'infinite count')
    ci=confint_proportions_paired(reshape([1,2,3,4],[2,2]),alpha=nan); call check(ci%status/=0,'NaN alpha')
    ci=confint_proportions_paired(reshape([1,2,3,4],[2,2]),alpha=1.0_dp); call check(ci%status/=0,'invalid alpha')
    ci=confint_proportions_paired(reshape([1,2,3,4],[2,2]),method='other'); call check(ci%status/=0,'invalid method')
    table=huge(1.0_dp)
    ci=confint_proportions_paired(table); call check(ci%status/=0,'unrepresentable total')
    print *, 'Paired CI datasets=',cases,' checks=',checks,' max scaled error=',maxerr,' max relative tiny=',maxrel
    if (fail/=0) then
        print *, 'Failures=',fail
        error stop 'Paired confidence intervals failed'
    end if
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=20) print *, 'FAIL case',cases,trim(label),table,alpha,trim(method)
        end if
    end subroutine check

    subroutine compare(got,ref,label)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        err=abs(got-ref)/(1.0_dp+abs(ref))
        maxerr=max(maxerr,err)
        if (ref/=0.0_dp .and. abs(ref)<1e-10_dp) then
            rel=abs(got/ref-1.0_dp)
            maxrel=max(maxrel,rel)
            call check(ieee_is_finite(got) .and. rel<2e-8_dp,label)
        else
            call check(ieee_is_finite(got) .and. err<2e-12_dp,label)
        end if
        if (fail>0 .and. fail<=20) then
            if (err>=2e-12_dp) print *, ' got/ref=',got,ref
        end if
    end subroutine compare
end program test_paired_proportion
