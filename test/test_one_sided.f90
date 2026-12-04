! SPDX-License-Identifier: MIT
program test_one_sided
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : proportion_confint, confint_poisson, proportion_interval_result, poisson_rate_interval_result
    implicit none
    type(proportion_interval_result) :: pc
    type(poisson_rate_interval_result) :: rc
    integer :: io,ios,k,n,cases,checks,fail
    character(len=16) :: family,alt
    character(len=32) :: method
    real(dp) :: e,alpha,l,u,lo,hi,maxerr,nan
    cases=0; checks=0; fail=0; maxerr=0.0_dp
    open(newunit=io,file='test/fixtures/one_sided_reference.txt',status='old',action='read')
    do
        read(io,*,iostat=ios) family,k,n,e,method,alpha,alt,l,u
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid one-sided fixture'
        cases=cases+1
        if (family=='prop') then
            pc=proportion_confint(k,n,alpha,method,alt)
            call check(pc%status==0,'proportion status')
            lo=pc%lower; hi=pc%upper
            call check(lo>=0.0_dp .and. hi<=1.0_dp,'proportion parameter space')
        else
            rc=confint_poisson(k,e,method,alpha,alt)
            call check(rc%status==0,'rate status')
            lo=rc%lower; hi=rc%upper
            call check(lo>=0.0_dp,'rate parameter space')
        end if
        call compare_bound(lo,l,'lower bound')
        call compare_bound(hi,u,'upper bound')
        if (alt=='larger') call check(lo==0.0_dp,'exact zero lower limit')
        if (alt=='smaller' .and. family=='prop') call check(hi==1.0_dp,'exact unit upper limit')
        if (alt=='smaller' .and. family=='rate') call check(.not.ieee_is_finite(hi).and.hi>0.0_dp,'infinite limit')
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    pc=proportion_confint(1,10,alternative='invalid'); call check(pc%status/=0,'invalid alternative')
    pc=proportion_confint(1,10,alpha=nan,alternative='larger'); call check(pc%status/=0,'invalid alpha')
    pc=proportion_confint(1,0,alternative='smaller'); call check(pc%status/=0,'invalid denominator')
    pc=proportion_confint(1,10,method='binom_test'); call check(pc%status==0,'implemented exact inversion')
    rc=confint_poisson(1,1.0_dp,alternative='invalid'); call check(rc%status/=0,'invalid rate alternative')
    rc=confint_poisson(1,0.0_dp,alternative='larger'); call check(rc%status/=0,'invalid exposure')
    rc=confint_poisson(1,1.0_dp,alpha=1.0_dp,alternative='smaller'); call check(rc%status/=0,'invalid alpha')
    rc=confint_poisson(0,1.0_dp,'midp-c',0.8_dp,'larger'); call check(rc%upper==0.0_dp,'midp boundary')
    ! For extremely small alpha, verify the absolute tail rather than only a scaled bound difference.
    pc=proportion_confint(1,100,alpha=1e-20_dp,method='beta',alternative='smaller')
    call check(abs(pc%lower/1e-22_dp-1.0_dp)<1e-10_dp,'tiny beta lower tail')
    rc=confint_poisson(0,1.0_dp,'exact-c',1e-20_dp,'larger')
    call check(abs(rc%upper+log(1e-20_dp))<1e-10_dp,'tiny exact upper tail')
    print *, 'One-sided reference cases:',cases,' checks:',checks,' failures:',fail,' max scaled error:',maxerr
    if (fail/=0) error stop 'One-sided interval verification failed'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=20) print *, 'FAIL',cases,trim(family),k,n,e,trim(method),alpha,trim(alt),trim(label)
        end if
    end subroutine
    subroutine compare_bound(got,want,label)
        real(dp), intent(in) :: got,want
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (.not.ieee_is_finite(want)) then
            call check(.not.ieee_is_finite(got).and..not.ieee_is_nan(got).and.got>0.0_dp,label)
        else
            err=abs(got-want)/max(1.0_dp,abs(want))
            maxerr=max(maxerr,err)
            call check(ieee_is_finite(got).and.err<2e-8_dp,label)
            if (err>=2e-8_dp .and. fail<=20) print *, 'got/want:',got,want
        end if
    end subroutine
end program test_one_sided
