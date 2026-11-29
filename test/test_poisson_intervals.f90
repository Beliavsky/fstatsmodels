! SPDX-License-Identifier: MIT
program test_poisson_intervals
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : poisson_rate_interval_result, confint_quantile_poisson, tolerance_int_poisson
    implicit none
    type(poisson_rate_interval_result) :: ci, other
    character(len=256) :: path, header
    character(len=32) :: family, method, alternative
    integer :: io, ios, count, lo, hi, cases, checks, failures
    real(dp) :: exposure, exposure_new, alpha, prob, ml, mu, nan
    cases=0; checks=0; failures=0
    path='test/fixtures/poisson_intervals_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,'(a)') header
    do
        read(io,*,iostat=ios) family,count,exposure,exposure_new,method,alpha,prob,alternative,lo,hi,ml,mu
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid Poisson interval reference fixture'
        cases=cases+1
        select case(family)
        case('quantile')
            ci=confint_quantile_poisson(count,exposure,prob,exposure_new,method,alpha,alternative)
        case('tolerance')
            ci=tolerance_int_poisson(count,exposure,prob,exposure_new,method,alpha,alternative)
        case default
            error stop 'Invalid interval family'
        end select
        call check(ci%status==0,'reference status')
        if (ci%status/=0) then
            print *, cases, trim(ci%message)
            cycle
        end if
        call check(abs(ci%lower-real(lo,dp))<0.1_dp,'lower integer endpoint')
        if (hi<0) then
            call check(.not.ieee_is_finite(ci%upper) .and. .not.ieee_is_nan(ci%upper) &
                .and. ci%upper>0.0_dp,'positive infinite upper endpoint')
        else
            call check(abs(ci%upper-real(hi,dp))<0.1_dp,'upper integer endpoint')
        end if
        if (abs(ci%lower-real(lo,dp))>=0.1_dp .or. &
            (hi>=0 .and. abs(ci%upper-real(hi,dp))>=0.1_dp)) then
            print *, cases, trim(family),' ',trim(method),' ',trim(alternative),count
            print *, 'expected:',lo,hi,' obtained:',ci%lower,ci%upper,' means:',ml,mu,' probability:',prob
        end if
        call check(ci%lower>=0.0_dp .and. ci%upper>=ci%lower,'ordered count limits')
    end do
    close(io)
    ! Defaults, exact analytic zero-count limits, content and exposure monotonicity.
    ci=tolerance_int_poisson(0,1.0_dp)
    call check(ci%status==0 .and. abs(ci%lower)<0.1_dp .and. abs(ci%upper-8.0_dp)<0.1_dp, &
        'exact default zero-count tolerance interval')
    other=tolerance_int_poisson(0,1.0_dp,0.95_dp,1.0_dp,'exact-c',0.05_dp,'two-sided')
    call check(other%status==0 .and. abs(ci%upper-other%upper)<0.1_dp,'explicit defaults')
    ci=confint_quantile_poisson(0,1.0_dp,0.95_dp,alternative='larger')
    call check(ci%status==0 .and. abs(ci%lower)<0.1_dp .and. abs(ci%upper-6.0_dp)<0.1_dp, &
        'exact upper one-sided zero-count quantile')
    ci=tolerance_int_poisson(90,10.0_dp,0.9_dp)
    other=tolerance_int_poisson(90,10.0_dp,0.99_dp)
    call check(ci%status==0 .and. other%status==0 .and. other%lower<=ci%lower &
        .and. other%upper>=ci%upper,'content monotonicity')
    other=tolerance_int_poisson(90,10.0_dp,0.9_dp,exposure_new=4.0_dp)
    call check(other%status==0 .and. other%lower>=ci%lower .and. other%upper>=ci%upper,'new exposure monotonicity')
    other=tolerance_int_poisson(90,1.0e-299_dp,0.9_dp,exposure_new=1.0e-300_dp)
    call check(other%status==0 .and. abs(other%lower-ci%lower)<0.1_dp &
        .and. abs(other%upper-ci%upper)<0.1_dp,'exposure units invariance')
    other=tolerance_int_poisson(90,10.0_dp,0.9_dp,alpha=0.01_dp)
    call check(other%status==0 .and. other%lower<=ci%lower .and. other%upper>=ci%upper,'confidence monotonicity')
    ci=confint_quantile_poisson(12,1.0_dp,0.99_dp,exposure_new=0.0_dp)
    call check(ci%status==0 .and. abs(ci%lower)<0.1_dp .and. abs(ci%upper)<0.1_dp,'zero future exposure')
    ! Reject unsupported range and invalid input, with no floating-point exception.
    ci=tolerance_int_poisson(-1,1.0_dp)
    call check(ci%status/=0,'negative count')
    ci=tolerance_int_poisson(1,0.0_dp)
    call check(ci%status/=0,'zero observed exposure')
    ci=tolerance_int_poisson(1,1.0_dp,exposure_new=-1.0_dp)
    call check(ci%status/=0,'negative future exposure')
    ci=tolerance_int_poisson(1,1.0_dp,prob=0.0_dp)
    call check(ci%status/=0,'zero probability')
    ci=confint_quantile_poisson(1,1.0_dp,prob=1.0_dp)
    call check(ci%status/=0,'unit probability')
    ci=tolerance_int_poisson(1,1.0_dp,alpha=0.0_dp)
    call check(ci%status/=0,'zero alpha')
    ci=tolerance_int_poisson(1,1.0_dp,alpha=0.5_dp,alternative='larger')
    call check(ci%status/=0,'unsupported one-sided alpha')
    ci=tolerance_int_poisson(1,1.0_dp,method='bad')
    call check(ci%status/=0,'unknown method')
    ci=tolerance_int_poisson(1,1.0_dp,alternative='bad')
    call check(ci%status/=0,'unknown alternative')
    ci=tolerance_int_poisson(100000001,1.0_dp)
    call check(ci%status/=0,'observed count range')
    ci=tolerance_int_poisson(12,1.0e-300_dp,exposure_new=1.0e300_dp)
    call check(ci%status/=0,'predicted mean range')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    ci=tolerance_int_poisson(1,nan)
    call check(ci%status/=0,'nonfinite exposure')
    ci=tolerance_int_poisson(1,1.0_dp,prob=nan)
    call check(ci%status/=0,'nonfinite probability')
    ci=tolerance_int_poisson(1,1.0_dp,alpha=nan)
    call check(ci%status/=0,'nonfinite alpha')
    ci=tolerance_int_poisson(1,1.0_dp,exposure_new=nan)
    call check(ci%status/=0,'nonfinite future exposure')
    print '(a,i0,a,i0,a,i0)', 'Poisson intervals: ',cases,' cases, ',checks,' checks, failures=',failures
    if (failures>0) error stop 'Poisson intervals verification failed'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            failures=failures+1
            print *, 'FAIL: ',label,' case=',cases
        end if
    end subroutine
end program
